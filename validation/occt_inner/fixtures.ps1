param([Parameter(Mandatory=$true)][string]$Round)
$ErrorActionPreference = 'Stop'
if ($Round -notmatch '^[a-zA-Z0-9_-]+$') { throw "Invalid round" }
$dir = "target/occt_inner/fixtures"
$out = "$dir/$Round"
New-Item -ItemType Directory -Force -Path $out | Out-Null
@'
[workspace]
[package]
name = "occt-fixtures"
version = "0.0.0"
edition = "2021"
[[bin]]
name = "occt-fixtures"
path = "../../../validation/occt_inner/fixtures.rs"
[dependencies]
vcad-kernel = { path = "../../../crates/vcad-kernel" }
'@ | Set-Content -Encoding ASCII "$dir/Cargo.toml"
Copy-Item Cargo.lock "$dir/Cargo.lock"
cargo run --offline --release --manifest-path "$dir/Cargo.toml" -- $out
if ($LASTEXITCODE -ne 0) { throw "Fixture build or run failed" }
