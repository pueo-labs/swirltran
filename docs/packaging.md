# Packaging and Distribution Guide

`swirltran` builds from source with zero external dependencies using any
Fortran 2018 compiler (`gfortran >= 15` or `LLVM Flang >= 21`) and `fpm >= 0.13`:

```sh
fpm build --profile release
fpm test
fpm install --profile release --prefix /usr/local
```

## Prebuilt GitHub Releases

Every `v*` git tag triggers [.github/workflows/release.yml](../.github/workflows/release.yml)
to build, test, run separate clean-host offline portability checks (zero repo checkout,
zero Fortran toolchain installed), verify combined `SHA256SUMS.txt` plus 1-byte tamper
rejection, and publish self-contained archives (bundling `LICENSE`, `README.md`,
`CHANGELOG.md`, and `scenarios/`) for:
- **Linux x86_64** (`swirltran-vX.Y.Z-linux-x86_64.tar.gz`, statically linked with `-static`, verified on clean `ubuntu-latest`)
- **macOS arm64** (`swirltran-vX.Y.Z-macos-arm64.tar.gz`, bundled `@executable_path/../lib` runtime dylibs, verified on clean `macos-15` without Homebrew GCC)
- **Windows x86_64** (`swirltran-vX.Y.Z-windows-x86_64.zip`, statically linked with `-static`, verified on clean `windows-latest` with MSYS2 removed from `PATH`)

## Fortran Ecosystem Registries (Tracked in Issue #41)

`fpm.toml` already carries full package metadata (`version`, `license = "Apache-2.0"`,
`author`, `homepage`, `categories`, `keywords`). The 1.0 milestone shipped. The current source version is `1.3.0`. Track independent publication status in [#41](https://github.com/pueo-labs/swirltran/issues/41).

### 1. `fortran-lang.org/packages` (`fortran-lang/webpage`)

Review the [listing criteria](https://fortran-lang.org/community/packages/),
including the five-star maturity guideline. Use the package index request
template to propose this entry in `data/package_index.yml` when eligible.

```yaml
- name: swirltran
  description: Terminal fluid and weather simulation and numerical benchmark in 100% standard Fortran 2018.
  github: pueo-labs/swirltran
  license: Apache-2.0
  categories: scientific graphics
  tags: cfd weather terminal fortran2018 fpm
```

### 2. `fpm-registry`

Check the version separately from [registry publication](https://fpm.fortran-lang.org/registry/publish.html).
The maintainer must configure the namespace and token before a permanent upload.
Keep credentials outside the checkout and issue tracker.

```sh
fpm publish --show-package-version
fpm build --dump fpm_model.json
fpm publish --dry-run --token offline-placeholder
```

Use a clean checkout of the intended tag. The [custom module prefix](https://fpm.fortran-lang.org/registry/naming.html)
`swirltran` preserves existing single-underscore imports and is subject to
registry availability. The model dump must be present when the installed
fpm invokes `git archive --add-file`. Use a Git version supporting this
option. Inspect the staged archive, then the maintainer can use
`fpm publish --token "$FPM_REGISTRY_TOKEN"` from the same checkout.
Keep the dump out of source control.

## Source checksum

After the annotated tag is published, download the exact source tarball
named by both recipes. Compute its SHA-256 independently of the binary
checksums. Compare it with the digest recorded for the tag on issue #41
before replacing the placeholders. These templates are for submissions.
They do not imply an existing listing.

```sh
curl -fL https://github.com/pueo-labs/swirltran/archive/refs/tags/v1.3.0.tar.gz -o swirltran-source.tar.gz
swirltran --sha256 swirltran-source.tar.gz
```

## Homebrew tap template for `pueo-labs/homebrew-swirltran`

Homebrew formulas live in a separate tap repository (`Formula/swirltran.rb`),
keeping this repository 100% Fortran:

```ruby
class Swirltran < Formula
  desc "Terminal fluid and weather simulation and numerical benchmark in 100% Fortran 2018"
  homepage "https://github.com/pueo-labs/swirltran"
  url "https://github.com/pueo-labs/swirltran/archive/refs/tags/v1.3.0.tar.gz"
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

## conda-forge Recipe Template (`staged-recipes`, v1 `recipe.yaml` format)

The optional conda-forge submission needs an accepting feedstock maintainer.

```yaml
schema_version: 1

context:
  version: "1.3.0"

package:
  name: swirltran
  version: ${{ version }}

source:
  url: https://github.com/pueo-labs/swirltran/archive/refs/tags/v${{ version }}.tar.gz
  sha256: REPLACE_WITH_TAG_TARBALL_SHA256

build:
  number: 0
  script:
    - fpm install --profile release --prefix "${PREFIX}"

requirements:
  build:
    - ${{ compiler('fortran') }}
    - fpm >=0.13

tests:
  - script:
      - swirltran --version
      - swirltran --demo smoke --headless --size 32x24 --frames 5

about:
  homepage: https://github.com/pueo-labs/swirltran
  license: Apache-2.0
  license_file: LICENSE
  summary: Terminal fluid and weather simulation and numerical benchmark in 100% standard Fortran 2018.
  repository: https://github.com/pueo-labs/swirltran
```
