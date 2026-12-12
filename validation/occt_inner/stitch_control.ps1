# Scratch-only parameter sweep. Run after channels.ps1 has written its manifest.
param([switch]$InspectCut)
$ErrorActionPreference = 'Stop'
$dir='target/occt_inner/channels'
$src=Get-Content -Raw -Encoding UTF8 crates/vcad-kernel-booleans/tests/rana_60c_shell.rs
$src=$src.Replace('use vcad_kernel_booleans::mesh::csg::mesh_csg;', 'mod tight; use tight::{mesh_csg,manifold_csg};').Replace('use vcad_kernel_booleans::{manifold_csg, BooleanOp};','use vcad_kernel_booleans::BooleanOp;')
$fn=Get-Content -Raw validation/occt_inner/channels.rs
@($src,$fn) | Set-Content -Encoding UTF8 "$dir/replay.rs"
$code=(git show 418b2195:crates/vcad-kernel-booleans/src/mesh/csg.rs | Out-String).Replace('crate::api::BooleanOp','vcad_kernel_booleans::BooleanOp').Replace('crate::mesh::MeshRayIndex','vcad_kernel_tessellate::mesh_ray::MeshRayIndex').Replace('super::remove_interior_membranes','vcad_kernel_tessellate::mesh_ray::remove_interior_membranes').Replace('TJUNCTION_EPS * TJUNCTION_EPS','std::env::var("STITCH").unwrap().parse::<f64>().unwrap().powi(2)')
$code | Set-Content -Encoding UTF8 "$dir/tight.rs"
if (!(Select-String -Quiet -Pattern 'vcad-kernel-math' "$dir/Cargo.toml")) { Add-Content -Encoding ASCII -Path "$dir/Cargo.toml" -Value 'vcad-kernel-math = { path = "../../../crates/vcad-kernel-math" }' }
if (!(Select-String -Quiet -Pattern 'rayon' "$dir/Cargo.toml")) { Add-Content -Encoding ASCII -Path "$dir/Cargo.toml" -Value 'rayon = "1.10"' }
if ($InspectCut) {
    Copy-Item validation/occt_inner/channel_cut.rs "$dir/replay.rs"
    cargo run --offline --release --manifest-path "$dir/Cargo.toml" *> "$dir/diag400.log"
    if ($LASTEXITCODE -ne 0) { throw "Cut replay failed" }
    Get-Content "$dir/diag400.log" -Tail 13
    exit 0
}
$env:CHANNELS_LOCAL_ONLY='1'

cargo build --offline --release --manifest-path "$dir/Cargo.toml" *> target/occt_inner/stitchbuild.log
if ($LASTEXITCODE -ne 0) {Get-Content target/occt_inner/stitchbuild.log -Tail 15; exit 1}
foreach ($eps in '0.0001','0.00005','0.00002','0.0002','0.0005') {
$env:STITCH=$eps
New-Item -ItemType Directory -Force "$dir/s$eps" | Out-Null
& target/occt_inner/cargo/release/occt-channels.exe "$dir/s$eps" *> "$dir/s$eps/log.txt"
    $eps
(Get-Content "$dir/s$eps/log.txt" | Where-Object { $_ -notmatch 'boundary=0 non_manifold=0 inconsistent=0 degenerate=0 duplicate=0 components=1' } | Measure-Object).Count
Get-Content "$dir/s$eps/log.txt" -Tail 1
}
$logs = foreach ($eps in '0.0001','0.00005','0.00002','0.0002','0.0005') {
    [PSCustomObject]@{stitch_mm=$eps; log=(Get-Content -Raw "target/occt_inner/channels/s$eps/log.txt")}
}
$logs | ConvertTo-Json -Depth 4 | Set-Content -Encoding utf8 docs/results/occt_inner/channels/stitch.json
