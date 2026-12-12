param([Parameter(Mandatory=$true)][string]$Round)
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
vcad-kernel-booleans = { path = "../../../crates/vcad-kernel-booleans" }
vcad-kernel-tessellate = { path = "../../../crates/vcad-kernel-tessellate" }
'@ | Set-Content -Encoding ASCII "$dir/Cargo.toml"
Copy-Item Cargo.lock "$dir/Cargo.lock"
# Append a main function to a scratch copy so the private test builders
# are the single source of truth for the original actuator dimensions.
$src = "crates/vcad-kernel-booleans/tests/rana_60c_shell.rs"
Get-Content -Encoding UTF8 -Raw $src,validation/occt_inner/channels.rs | Set-Content -Encoding UTF8 "$dir/replay.rs"
cargo run --offline --release --manifest-path "$dir/Cargo.toml" -- $out
if ($LASTEXITCODE -ne 0) { throw "Channel replay failed" }
