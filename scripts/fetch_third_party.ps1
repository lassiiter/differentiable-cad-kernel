# Ensure sibling lassiiter/vcad fork (../vcad) and pinned third_party/tang are present.
$ErrorActionPreference = "Stop"

$Root = Split-Path -Parent $PSScriptRoot
$GitHubDir = Split-Path -Parent $Root
$ThirdParty = Join-Path $Root "third_party"
New-Item -ItemType Directory -Force -Path $ThirdParty | Out-Null

# 1. Sibling vcad fork (../vcad)
$VcadDest = Join-Path $GitHubDir "vcad"
if (-not (Test-Path $VcadDest)) {
    Write-Host "Cloning lassiiter/vcad fork to $VcadDest..."
    git clone https://github.com/lassiiter/vcad.git $VcadDest
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    git -C $VcadDest remote add upstream https://github.com/muni-works/vcad.git
    git -C $VcadDest remote set-url --push upstream no_push
} else {
    Write-Host "vcad fork already present at $VcadDest"
}
Write-Host "Verified vcad @ $((git -C $VcadDest rev-parse HEAD).Trim())"

# 2. Pinned tang checkout in third_party/tang
$TangDest = Join-Path $ThirdParty "tang"
$TangSha = "6256a7efad7c783e801cf973031173aac8dd6280"
if (-not (Test-Path $TangDest)) {
    Write-Host "Cloning muni-works/tang ($TangSha)..."
    git clone --depth 1 https://github.com/muni-works/tang.git $TangDest
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
} else {
    Write-Host "tang already present at $TangDest"
}
$CurrentTang = (git -C $TangDest rev-parse HEAD).Trim()
if ($CurrentTang -ne $TangSha) {
    git -C $TangDest fetch --depth 1 origin $TangSha
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    git -C $TangDest checkout $TangSha
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
Write-Host "Verified tang @ $((git -C $TangDest rev-parse HEAD).Trim())"
