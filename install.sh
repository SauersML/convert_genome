#!/bin/bash
# Installs the latest release of convert_genome for the current user.
set -euo pipefail

bin="$HOME/.local/bin"
case "$(uname -s) $(uname -m)" in
    "Linux x86_64")  asset=linux-x64 ;;
    "Linux aarch64") asset=linux-arm64 ;;
    "Darwin x86_64") asset=macos-intel ;;
    "Darwin arm64")  asset=macos-arm64 ;;
    MINGW*|MSYS*|CYGWIN*)
        bin="$HOME/bin"
        # Git Bash is often an x64 program that Windows emulates on an ARM machine.
        case "${PROCESSOR_ARCHITECTURE:-} ${PROCESSOR_ARCHITEW6432:-} $(uname -s -m)" in
            *ARM64*|*arm64*|*aarch64*) asset=windows-arm64 ;;
            *) asset=windows-x64 ;;
        esac ;;
    *) echo "There is no release for $(uname -s -m)." >&2; exit 1 ;;
esac

asset="convert_genome-$asset"
releases=https://github.com/SauersML/convert_genome/releases/latest/download
folder="$(mktemp -d)"
echo "Installing $asset to $bin"
if [[ $asset == *windows* ]]; then
    program=convert_genome.exe
    curl -fL --retry 5 --progress-bar -o "$folder/release.zip" "$releases/$asset.zip"
    # Git Bash can come without unzip. The tar that is part of Windows reads ZIP files.
    "$SYSTEMROOT/System32/tar.exe" -xf "$folder/release.zip" -C "$folder"
    asset="$asset.exe"
else
    program=convert_genome
    curl -fL --retry 5 --progress-bar "$releases/$asset.tar.gz" | tar -xzf - -C "$folder"
fi
mkdir -p "$bin"
chmod +x "$folder/$asset"
mv -f "$folder/$asset" "$bin/$program"
"$bin/$program" --version

if [[ ":$PATH:" != *":$bin:"* ]]; then
    case "${SHELL:-}" in
        *zsh*) profile="$HOME/.zshrc" ;;
        *) profile="$HOME/.bashrc" ;;
    esac
    line="export PATH=\"$bin:\$PATH\""
    grep -qsF "$line" "$profile" || printf '\n# Added by the convert_genome installer\n%s\n' "$line" >> "$profile"
    echo "Restart your terminal or run: source $profile"
fi
