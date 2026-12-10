# Fetch pinned upstream vcad and tang checkouts into third_party/
$ErrorActionPreference = "Stop"

$Root = Split-Path -Parent $PSScriptRoot
$ThirdParty = Join-Path $Root "third_party"
New-Item -ItemType Directory -Force -Path $ThirdParty | Out-Null

$Repos = @(
    @{
        Name = "vcad"
        Url  = "https://github.com/muni-works/vcad.git"
        Sha  = "c0bf32b52400932038beb8ef7fca764925d167b3"
    },
    @{
        Name = "tang"
        Url  = "https://github.com/muni-works/tang.git"
        Sha  = "6256a7efad7c783e801cf973031173aac8dd6280"
    }
)

foreach ($Repo in $Repos) {
    $Dest = Join-Path $ThirdParty $Repo.Name
    if (-not (Test-Path $Dest)) {
        Write-Host "Cloning $($Repo.Name) ($($Repo.Sha))..."
        git clone --depth 1 $Repo.Url $Dest
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    } else {
        Write-Host "$($Repo.Name) already present at $Dest"
    }
    $Current = git -C $Dest rev-parse HEAD
    if ($Current.Trim() -ne $Repo.Sha) {
        Write-Host "Fetching pinned SHA $($Repo.Sha) for $($Repo.Name)..."
        git -C $Dest fetch --depth 1 origin $Repo.Sha
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
        git -C $Dest checkout $Repo.Sha
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    }
    Write-Host "Verified $($Repo.Name) @ $((git -C $Dest rev-parse HEAD).Trim())"
}
