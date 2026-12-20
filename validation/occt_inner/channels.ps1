param([Parameter(Mandatory=$true)][string]$Round, [ValidateRange(24,4096)][int]$TubeSegments=360)
$ErrorActionPreference = 'Stop'
if ($Round -notmatch '^[a-zA-Z0-9_-]+$') { throw "Invalid round" }
$dir = "target/occt_inner/channels"
$out = "$dir/$Round"
New-Item -ItemType Directory -Force -Path $out | Out-Null
@'
[workspace]
[package]
name = "occt-channels"
version = "0.0.0"
edition = "2021"
[[bin]]
name = "occt-channels"
path = "replay.rs"
[dependencies]
solidgrad-booleans = { path = "../../../crates/solidgrad-booleans" }
solidgrad-tessellate = { path = "../../../crates/solidgrad-tessellate" }
'@ | Set-Content -Encoding ASCII "$dir/Cargo.toml"
Copy-Item Cargo.lock "$dir/Cargo.lock"
# Append a main function to a scratch copy so the private test builders
# are the single source of truth for the original actuator dimensions.
$src = "crates/solidgrad-booleans/tests/rana_60c_shell.rs"
$fixture = Get-Content -Encoding UTF8 -Raw $src
$original = 'const TUBE_SEGMENTS: usize = 360;'
if (!$fixture.Contains($original)) { throw "Tube resolution definition changed" }
$fixture = $fixture.Replace($original, "const TUBE_SEGMENTS: usize = $TubeSegments;")
@($fixture, (Get-Content -Encoding UTF8 -Raw validation/occt_inner/channels.rs)) |
    Set-Content -Encoding UTF8 "$dir/replay.rs"
cargo run --offline --release --manifest-path "$dir/Cargo.toml" -- $out
if ($LASTEXITCODE -ne 0) { throw "Channel replay failed" }
