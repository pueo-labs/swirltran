# Packaging and Distribution Guide

`swirltran` builds from source with zero external dependencies using any
Fortran 2018 compiler (`gfortran >= 15`) and `fpm >= 0.13`:

```sh
fpm build --profile release
fpm test
fpm install --profile release --prefix /usr/local
```

## Prebuilt GitHub Releases

Every `v*` git tag triggers [.github/workflows/release.yml](../.github/workflows/release.yml)
to build, test, and publish self-contained archives plus `SHA256SUMS.txt` for:
- **Linux x86_64** (`swirltran-vX.Y.Z-linux-x86_64.tar.gz`)
- **macOS arm64** (`swirltran-vX.Y.Z-macos-arm64.tar.gz`)
- **Windows x86_64** (`swirltran-vX.Y.Z-windows-x86_64.zip`)

## Homebrew Tap Template (for `pueo-labs/homebrew-swirltran` at `v1.0.0`, Issue #41)

Homebrew formulas live in a separate tap repository (`Formula/swirltran.rb`),
keeping this repository 100% Fortran:

```ruby
class Swirltran < Formula
  desc "Terminal fluid and weather simulation and numerical benchmark in 100% Fortran 2018"
  homepage "https://github.com/pueo-labs/swirltran"
  url "https://github.com/pueo-labs/swirltran/archive/refs/tags/v1.0.0.tar.gz"
  sha256 "REPLACE_WITH_TAG_TARBALL_SHA256"
  license "Apache-2.0"

  depends_on "fpm" => :build
  depends_on "gcc"

  def install
    gfortran = Formula["gcc"].opt_bin.glob("gfortran-*").first || "gfortran"
    system "fpm", "install", "--compiler", gfortran.to_s, "--profile", "release", "--prefix", prefix
    pkgshare.install "scenarios"
  end

  test do
    output = shell_output("#{bin}/swirltran --version")
    assert_match "swirltran", output
    system "#{bin}/swirltran", "--demo", "smoke", "--headless", "--size", "32x24", "--frames", "5"
  end
end
```

## Fortran Ecosystem Registries (Tracked in Issue #41)

- `fpm.toml` carries full package metadata (`version`, `license`, `author`, `homepage`, `categories`, `keywords`).
- Planned `v1.0.0` submissions: `fortran-lang/packages`, `fpm-registry`, `pueo-labs/homebrew-swirltran`, and `conda-forge`.
