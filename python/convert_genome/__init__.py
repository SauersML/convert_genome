"""Convert consumer genotype files, VCF and BCF to VCF, BCF or PLINK 1.9.

The functions run the Rust code inside the Python process. README.md describes them.
"""

from ._convert_genome import __version__, convert, detect_build, infer_sex

__all__ = ["__version__", "convert", "detect_build", "infer_sex"]
