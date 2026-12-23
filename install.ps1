# Windows PowerShell 5.1 and PowerShell 7. User install, no elevation.
[CmdletBinding()]
param(
    [string]$FromDirectory,
    [switch]$NoPath
)
$ErrorActionPreference = 'Stop'
$arch = if ($env:PROCESSOR_ARCHITEW6432) { $env:PROCESSOR_ARCHITEW6432 } else { $env:PROCESSOR_ARCHITECTURE }
if ($env:OS -ne 'Windows_NT' -or $arch -ne 'AMD64') {
    throw 'This installer supports Windows x86_64. See README.md for other platforms.'
}
$base = 'https://github.com/pueo-labs/swirltran/releases'
$root = Join-Path $env:LOCALAPPDATA 'Programs\Swirltran'
$stage = Join-Path $root ('.stage-' + [guid]::NewGuid().ToString('N'))

function Save-SwirltranAsset([string]$Name, [string]$Route) {
    $out = Join-Path $stage $Name
    if ($FromDirectory) {
        Copy-Item -LiteralPath (Join-Path $FromDirectory $Name) -Destination $out
    } else {
        Invoke-WebRequest -UseBasicParsing -Uri "$base/$Route/$Name" -OutFile $out
    }
}

function Update-SwirltranPath([string]$Current, [string]$Bin) {
    $pattern = '^' + [regex]::Escape($root) + '\\v[0-9]+\.[0-9]+\.[0-9]+\\bin\\?$'
    $other = @($Current -split ';' | Where-Object { $_ -and $_ -notmatch $pattern })
    return (@($Bin) + $other) -join ';'
}

[void][IO.Directory]::CreateDirectory($stage)
try {
    Save-SwirltranAsset 'SHA256SUMS.txt' 'latest/download'
    $pattern = '^([a-f0-9]{64})  (swirltran-(v[0-9]+\.[0-9]+\.[0-9]+)-windows-x86_64\.zip)$'
    $lines = @(Get-Content -LiteralPath (Join-Path $stage 'SHA256SUMS.txt') | Where-Object { $_ -cmatch $pattern })
    if ($lines.Count -ne 1 -or $lines[0] -cnotmatch $pattern) { throw 'Missing or duplicate Windows checksum' }
    $expected, $name, $tag = $Matches[1], $Matches[2], $Matches[3]
    Save-SwirltranAsset $name "download/$tag"
    $zip = Join-Path $stage $name
    if ((Get-FileHash -LiteralPath $zip -Algorithm SHA256).Hash -ne $expected) { throw 'SHA-256 mismatch' }
    if (-not $FromDirectory) {
        $ghCmd = Get-Command gh -ErrorAction SilentlyContinue
        if ($ghCmd) {
            $hasGhAuth = [bool]($env:GH_TOKEN -or $env:GITHUB_TOKEN)
            if (-not $hasGhAuth) {
                & $ghCmd.Source auth status *> $null
                if ($LASTEXITCODE -eq 0) { $hasGhAuth = $true }
            }
            if ($hasGhAuth) {
                $prevToken = $env:GH_TOKEN
                if (-not $env:GH_TOKEN -and $env:GITHUB_TOKEN) { $env:GH_TOKEN = $env:GITHUB_TOKEN }
                try {
                    & $ghCmd.Source attestation verify $zip --repo pueo-labs/swirltran --signer-workflow 'pueo-labs/swirltran/.github/workflows/release.yml' *> $null
                    if ($LASTEXITCODE -ne 0) { throw "GitHub build provenance attestation failed (exit $LASTEXITCODE)." }
                } finally {
                    $env:GH_TOKEN = $prevToken
                }
            } else {
                Write-Output 'Note: gh CLI is not authenticated (set GH_TOKEN or run gh auth login); verified SHA-256 checksum only (GitHub build provenance attestation was not checked).'
            }
        } else {
            Write-Output 'Note: gh CLI not found; verified SHA-256 checksum only (GitHub build provenance attestation was not checked).'
        }
    }
    Expand-Archive -LiteralPath $zip -DestinationPath $stage
    $bundle = Join-Path $stage ([IO.Path]::GetFileNameWithoutExtension($name))
    $exe = Join-Path $bundle 'bin\swirltran.exe'
    if (-not (Test-Path -LiteralPath (Join-Path $bundle 'scenarios\jupiter.nml') -PathType Leaf)) {
        throw 'Missing scenarios'
    }
    $version = & $exe --version
    if ($LASTEXITCODE -ne 0 -or -not ($version -like "swirltran $($tag.Substring(1)) *")) {
        throw 'Packaged executable failed its version check'
    }
    $target = Join-Path $root $tag
    if (Test-Path -LiteralPath $target) {
        foreach ($file in Get-ChildItem -LiteralPath $bundle -File -Recurse) {
            $existing = Join-Path $target $file.FullName.Substring($bundle.Length + 1)
            if ((Get-FileHash -LiteralPath $existing).Hash -ne (Get-FileHash -LiteralPath $file.FullName).Hash) {
                throw "Existing files differ at $target"
            }
        }
    } else {
        [IO.Directory]::Move($bundle, $target)
    }
    $bin = Join-Path $target 'bin'
    if (-not $NoPath) {
        $userPath = [Environment]::GetEnvironmentVariable('Path', 'User')
        $updated = Update-SwirltranPath $userPath $bin
        if ($updated -cne $userPath) { [Environment]::SetEnvironmentVariable('Path', $updated, 'User') }
    }
    $env:Path = Update-SwirltranPath $env:Path $bin
    Write-Output "Installed swirltran $tag in $bin"
    Write-Output 'Try: swirltran earth --frames 120'
} finally {
    if ((Split-Path -Parent $stage) -eq $root -and (Split-Path -Leaf $stage) -match '^\.stage-[0-9a-f]{32}$') {
        Remove-Item -LiteralPath $stage -Recurse
    }
}
