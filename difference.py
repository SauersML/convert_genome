"""What differs between two VCF or BCF files, seen in their unpacked records."""
import gzip
import itertools
import re
from collections import Counter


def parts(data):
    """The header's lines, and each record as its contig's name and the rest."""
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    if data[:3] != b"BCF":
        lines = data.split(b"\n")
        header = [line for line in lines if line[:1] == b"#"]
        return header, [tuple(line.split(b"\t", 1)) for line in lines if line and line[:1] != b"#"]
    size = int.from_bytes(data[5:9], "little")
    header, at = data[9:9 + size].rstrip(b"\0\n").split(b"\n"), 9 + size
    names = {}
    for line in header:
        if line.startswith(b"##contig="):
            index = re.search(rb"IDX=(\d+)", line)
            names[int(index[1]) if index else len(names)] = re.search(rb"ID=([^,>]+)", line)[1]
    records = []
    while at < len(data):
        shared, own = (int.from_bytes(data[at + i:at + i + 4], "little") for i in (0, 4))
        body = data[at + 8:at + 8 + shared + own]
        assert len(body) == shared + own, "a record is cut off"
        # The position goes first after the name, and both lengths stay part of the record.
        records.append((names[int.from_bytes(body[:4], "little")], body[4:8] + data[at:at + 8] + body[8:]))
        at += 8 + shared + own
    return header, records


def kind(old, new):
    """A name for the difference, and examples of it."""
    if not (isinstance(old, bytes) and isinstance(new, bytes)):
        return "file missing", [(old and old[:200], new and new[:200])]
    if not all(data[:2] == b"\x1f\x8b" or data[:12] == b"##fileformat" for data in (old, new)):
        return "content", pairs(old.split(b"\n"), new.split(b"\n"))
    (head, records), (new_head, new_records) = parts(old), parts(new)
    if records == new_records:
        if head == new_head:
            return "packing only", []
        contigs = sorted(head) == sorted(new_head) and [l for l in head if l[:9] != b"##contig="] == [l for l in new_head if l[:9] != b"##contig="]
        return "order of contig lines" if contigs else "header", pairs(head, new_head)
    if Counter(records) != Counter(new_records):
        return "records", list(itertools.zip_longest(*(list((Counter(a) - Counter(b)).elements())[:4] for a, b in ((records, new_records), (new_records, records)))))
    by_contig = [{name: [rest for other, rest in side if other == name] for name in {name for name, _ in side}} for side in (records, new_records)]
    return "order of contigs" if by_contig[0] == by_contig[1] else "order within a contig", pairs(records, new_records)


def pairs(old, new):
    return [pair for pair in itertools.zip_longest(old, new) if pair[0] != pair[1]][:4]


def tell(old, new):
    name, examples = kind(old, new)
    return name, "\n".join(f"   old {str(a)[:400]}\n   new {str(b)[:400]}" for a, b in examples)


if __name__ == "__main__":
    head = b"##fileformat=VCFv4.3\n##contig=<ID=1>\n##contig=<ID=2>\n#CHROM\tPOS\n"
    swapped = b"##fileformat=VCFv4.3\n##contig=<ID=2>\n##contig=<ID=1>\n#CHROM\tPOS\n"
    a, b, c = b"1\t5\tx\n", b"1\t5\ty\n", b"2\t3\tz\n"

    def bcf(header, records):
        text = header + b"\0"
        out = b"BCF\2\2" + len(text).to_bytes(4, "little") + text
        for contig, position, rest in records:
            shared = contig.to_bytes(4, "little") + position.to_bytes(4, "little") + rest
            out += len(shared).to_bytes(4, "little") + (2).to_bytes(4, "little") + shared + b"gg"
        return gzip.compress(out)

    for want, x, y in [
        ("records", head + a + c, head + b + c),
        ("order within a contig", head + a + b + c, head + b + a + c),
        ("order of contigs", head + a + b + c, head + c + a + b),
        ("order of contig lines", head + a, swapped + a),
        ("header", head + a, head.replace(b"v4.3", b"v4.2") + a),
        ("packing only", gzip.compress(head + a, 1), gzip.compress(head, 1) + gzip.compress(a, 1)),
        ("content", b"abc\nx", b"abc\ny"),
        ("file missing", None, b"abc"),
        ("order of contig lines", bcf(head, [(0, 5, b"x"), (1, 3, b"z")]), bcf(swapped, [(1, 5, b"x"), (0, 3, b"z")])),
        ("records", bcf(head, [(0, 5, b"x")]), bcf(head, [(0, 5, b"y")])),
        ("records", bcf(head, [(0, 5, b"x")]), bcf(swapped, [(0, 5, b"x")])),
    ]:
        got, text = tell(x, y)
        assert got == want, (want, got, text)
    print("all kinds told apart")
