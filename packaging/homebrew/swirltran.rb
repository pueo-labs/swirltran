# Homebrew formula template for swirltran (Issue #13).
# Copy into a dedicated homebrew-swirltran tap repository as Formula/swirltran.rb
# and update `url` and `sha256` after tagging a GitHub release (e.g. v0.7.0).
class Swirltran < Formula
  desc "Terminal fluid and weather simulation and numerical benchmark in 100% Fortran 2018"
  homepage "https://github.com/pueo-labs/swirltran"
  url "https://github.com/pueo-labs/swirltran/archive/refs/tags/v0.7.0.tar.gz"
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
