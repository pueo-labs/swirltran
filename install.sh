#!/bin/sh
# User-local installer for the published Linux and macOS bundles.
set -eu
die() { printf 'swirltran: %s\n' "$*" >&2; exit 1; }

case "$(uname -s)-$(uname -m)" in
  Linux-x86_64) platform=linux-x86_64 ;;
  Linux-aarch64) platform=linux-arm64 ;;
  Darwin-arm64) platform=macos-arm64 ;;
  *) die 'Prebuilt bundles support Linux x86_64 and arm64, and macOS arm64. See the source build in README.md.' ;;
esac

base=https://github.com/pueo-labs/swirltran/releases
bin=${HOME:?}/.local/bin
share=$HOME/.local/share
versions=$share/swirltran-versions
link=$share/swirltran
cmd=$bin/swirltran
offline=
if [ "$#" != 0 ]; then
  [ "$#" = 2 ] && [ "$1" = --from-dir ] && [ -d "$2" ] || die 'Usage: install.sh [--from-dir DIR]'
  offline=$2
fi
if [ -e "$cmd" ] || [ -L "$cmd" ]; then
  [ -L "$cmd" ] && [ "$(readlink "$cmd")" = "$link/bin/swirltran" ] || die "Refusing to replace $cmd"
fi
if [ -e "$link" ] || [ -L "$link" ]; then
  [ -L "$link" ] || die "Refusing to replace $link"
  case "$(readlink "$link")" in
    "$versions"/swirltran-*) ;;
    *) die "Unmanaged link at $link" ;;
  esac
fi
[ ! -L "$versions" ] || die "Refusing a symlink at $versions"
mkdir -p "$versions" "$bin"
tmp=$(mktemp -d "$versions/.stage.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
trap 'exit 1' HUP INT TERM

fetch() {
  if [ -n "$offline" ]; then
    cp "$offline/$1" "$tmp/$1"
  else
    curl --proto '=https' --proto-redir '=https' -fsSL --retry 3 "$base/$2/$1" -o "$tmp/$1"
  fi
}
fetch SHA256SUMS.txt latest/download
# The versioned URL avoids a race if a new release lands during installation.
entry=$(awk -v platform="$platform" '
  NF==2 && length($1)==64 && $1 ~ /^[0-9a-f]+$/ &&
  $2 ~ ("^swirltran-v[0-9]+[.][0-9]+[.][0-9]+-" platform "[.]tar[.]gz$") {
    print $1, $2
    n++
  }
  END { if (n != 1) exit 1 }
' "$tmp/SHA256SUMS.txt") || die 'Missing or duplicate checksum'
expected=${entry%% *}
archive=${entry#* }
name=${archive%.tar.gz}
tag=${name#swirltran-}
tag=${tag%-"$platform"}
fetch "$archive" "download/$tag"
if command -v sha256sum >/dev/null 2>&1; then
  actual=$(sha256sum < "$tmp/$archive")
else
  actual=$(shasum -a 256 < "$tmp/$archive")
fi
[ "${actual%% *}" = "$expected" ] || die 'SHA-256 mismatch'
if [ -z "$offline" ]; then
  if command -v gh >/dev/null 2>&1; then
    if [ -n "${GH_TOKEN:-}" ] || [ -n "${GITHUB_TOKEN:-}" ] || gh auth status >/dev/null 2>&1; then
      if [ -z "${GH_TOKEN:-}" ] && [ -n "${GITHUB_TOKEN:-}" ]; then
        GH_TOKEN="$GITHUB_TOKEN" gh attestation verify "$tmp/$archive" --repo pueo-labs/swirltran --signer-workflow "pueo-labs/swirltran/.github/workflows/release.yml" >/dev/null || die 'GitHub build provenance attestation failed'
      else
        gh attestation verify "$tmp/$archive" --repo pueo-labs/swirltran --signer-workflow "pueo-labs/swirltran/.github/workflows/release.yml" >/dev/null || die 'GitHub build provenance attestation failed'
      fi
    else
      printf '%s\n' 'Note: gh CLI is not authenticated (set GH_TOKEN or run gh auth login); verified SHA-256 checksum only (GitHub build provenance attestation was not checked).'
    fi
  else
    printf '%s\n' 'Note: gh CLI not found; verified SHA-256 checksum only (GitHub build provenance attestation was not checked).'
  fi
fi
tar -xzf "$tmp/$archive" -C "$tmp"
bundle=$tmp/$name
[ -x "$bundle/bin/swirltran" ] && [ -f "$bundle/scenarios/jupiter.nml" ] || die 'Incomplete archive'
version=$("$bundle/bin/swirltran" --version)
case "$version" in
  "swirltran ${tag#v} "*) ;;
  *) die 'Packaged executable failed its version check' ;;
esac
target=$versions/$name
if [ -e "$target" ] || [ -L "$target" ]; then
  [ ! -L "$target" ] && diff -qr "$bundle" "$target" >/dev/null || die "Existing bundle differs at $target"
else
  mv "$bundle" "$target"
fi
ln -sfn "$target" "$link"
if [ ! -L "$cmd" ]; then ln -s "$link/bin/swirltran" "$cmd"; fi
printf 'Installed %s at %s\n' "$tag" "$cmd"
case ":${PATH-}:" in
  *":$bin:"*) ;;
  *) printf '%s\n' 'For future sessions, add this to your shell profile: export PATH="$HOME/.local/bin:$PATH"' ;;
esac
printf '%s\n' 'Try: swirltran earth --frames 120'
