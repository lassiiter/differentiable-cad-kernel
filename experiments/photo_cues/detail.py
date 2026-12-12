"""Re-extract the identical calibrated frame at native resolution, then zoom."""
import json
from pathlib import Path
import sys
from time import perf_counter

import h5py
import numpy as np
from PIL import Image
import torch
from torchvision.transforms.functional import normalize, to_tensor
from transformers import AutoImageProcessor, AutoModelForDepthEstimation

from prepare import ROOT, dsine, sha


def extract(root, folder, packet):
    doc = json.loads((root/"evidence"/folder.name/"multiview_evidence.json").read_text())
    view = doc["views"][0]
    assert view["index"] == 0 and view["turntable_angle_deg"] == 0
    cam = view["camera"]
    raw = root/"raw_cache"/doc["ycb_id"]
    src = raw/f"{cam}_0.jpg"
    im = Image.open(src).convert("RGB")
    size = view["crop_size_px"]
    with h5py.File(raw/"calibration.h5") as cal, h5py.File(raw/"poses/NP5_0_pose.h5") as pose:
        k = np.array(cal[f"{cam}_rgb_K"])
        e = np.array(cal[f"H_{cam}_from_NP5"]) @ np.linalg.inv(pose["H_table_from_reference_camera"])
    point = k @ e[:3] @ [0, 0, .06, 1]
    x, y = (round(np.clip(p/point[2]-size/2, 0, dim-size))
            for p, dim in zip(point[:2], im.size))
    native = im.crop((x, y, x+size, y+size))
    assert native.resize((320, 320), Image.Resampling.BILINEAR).tobytes() == Image.open(folder/"rgb.png").tobytes()
    l, t, r, b = packet["prompt"]["box"]
    span = int(np.ceil(1.4*max(r-l, b-t)))
    u, v = (np.clip(round((a+c-span)/2), 0, 320-span) for a, c in ((l, r), (t, b)))
    box = tuple(np.array([u, v, u+span, v+span])*size/320)
    return native.resize((512, 512), Image.Resampling.BILINEAR, box=box), int(u), int(v), span, size, sha(src)


@torch.inference_mode()
def main():
    torch.set_num_threads(3)
    dep_id = "depth-anything/Depth-Anything-V2-Small-hf"
    dp = AutoImageProcessor.from_pretrained(dep_id, local_files_only=True)
    depth = AutoModelForDepthEstimation.from_pretrained(dep_id, local_files_only=True).eval()
    model = dsine()
    for folder in sorted(ROOT.iterdir()):
        packet = json.loads((folder/"input.json").read_text())
        im, u, v, span, size, source = extract(Path(sys.argv[1]), folder, packet)
        im.save(folder/"zoom.png")
        t0 = perf_counter()
        disp = depth(**dp(images=im, return_tensors="pt")).predicted_depth
        t1 = perf_counter()
        p = np.asarray(packet["camera"]["proj"])
        s = 512/span
        k = torch.tensor([[160*s*p[0, 0], 0, s*(160-160*p[0, 2]-u)-.5],
                          [0, -160*s*p[1, 1], s*(160-160*p[1, 2]-v)-.5],
                          [0, 0, 1]], dtype=torch.float32)
        image = normalize(to_tensor(im), [.485, .456, .406], [.229, .224, .225])
        normal = model(image[None], intrins=k[None], mode="test")[-1]
        t2 = perf_counter()

        def align(a):
            crop = torch.nn.functional.interpolate(a, (span, span), mode="bilinear", align_corners=False)
            return torch.nn.functional.pad(crop, (u, 320-u-span, v, 320-v-span), mode="replicate")[0]

        np.savez(folder/"zoom.npz", disp=align(disp[:, None])[0].numpy(),
                 normal=torch.nn.functional.normalize(align(normal), dim=0).permute(1, 2, 0).numpy())
        info = dict(native=size, rect=[u, v, span], source_sha=source, depth_s=t1-t0,
                    normal_s=t2-t1, obs_sha=sha(folder/"zoom.npz"))
        (folder/"zoom.json").write_text(json.dumps(info, indent=2))
        print(folder.name, info, flush=True)


if __name__ == "__main__":
    main()
