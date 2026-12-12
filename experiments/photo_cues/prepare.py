"""Single RGB packets, CPU foreground masks, relative disparity and camera normals."""
import json
import os
from pathlib import Path
import sys
from time import perf_counter
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from PIL import Image
import torch
from torchvision.transforms.functional import normalize, to_tensor
from transformers import AutoImageProcessor, AutoModelForDepthEstimation, SamModel, SamProcessor

from benchmarks.photo_input import PROMPTS, isolate, sha
from idr.datasets.berkeley_ycb import _run_sam_on_box

EXTRA = dict(
    plate=dict(box=[72, 115, 266, 277], rim=[169, 196, 189], base=[168, 205, 116]),
    bleach_cleanser=dict(box=[124, 41, 211, 198], rim=[178, 50, 24], base=[159, 175, 65]),
    potted_meat_can=dict(box=[125, 126, 207, 198],
                        corners=[[131, 194], [193, 193], [128, 161],
                                 [128, 130], [203, 160], [200, 130]]),
)
ROOT = Path("scratch/packets")
HOME = Path(os.environ["DSINE_HOME"])


def dsine():
    import models.dsine.v02 as net

    args = SimpleNamespace(NNET_encoder_B=5, NNET_decoder_NF=2048, NNET_decoder_BN=False,
                           NNET_decoder_down=8, NNET_learned_upsampling=True,
                           NRN_prop_ps=5, NRN_num_iter_train=5, NRN_num_iter_test=5,
                           NRN_ray_relu=True, NNET_output_dim=3, NNET_feature_dim=64,
                           NNET_hidden_dim=64)
    # Upstream hardcodes GPU 0 for a coordinate grid and requests a redundant
    # pretrained backbone. The full checkpoint below includes that backbone.
    encoder = net.Encoder
    original_to = torch.Tensor.to
    def cpu_to(t, *a, **kw):
        return t if a == (0,) else original_to(t, *a, **kw)
    with patch.object(net, "Encoder", lambda B, pretrained: encoder(B, pretrained=False)), \
         patch.object(torch.Tensor, "to", cpu_to):
        model = net.DSINE_v02(args)
    state = torch.load(HOME / "dsine.pt", map_location="cpu", weights_only=True)
    model.load_state_dict(state["model"], strict=True)
    return model.eval()


@torch.inference_mode()
def prepare():
    torch.set_num_threads(4)
    if len(sys.argv) == 2:
        PROMPTS.update(EXTRA)
        isolate(Path(sys.argv[1]), ROOT)
    start = perf_counter()
    sam_id = "facebook/sam-vit-base"
    sam = SamModel.from_pretrained(sam_id, local_files_only=True).eval()
    sp = SamProcessor.from_pretrained(sam_id, local_files_only=True)
    dep_id = "depth-anything/Depth-Anything-V2-Small-hf"
    dp = AutoImageProcessor.from_pretrained(dep_id, local_files_only=True)
    depth = AutoModelForDepthEstimation.from_pretrained(dep_id, local_files_only=True).eval()
    model = dsine()
    from huggingface_hub import hf_hub_download
    def revision(name):
        return Path(hf_hub_download(name, "model.safetensors", local_files_only=True)).parent.name
    meta = dict(dsine_sha=sha(HOME / "dsine.pt"), sam=revision(sam_id),
                depth=revision(dep_id), load_s=perf_counter()-start)
    print(meta, flush=True)
    for folder in sorted(ROOT.iterdir()):
        packet = json.loads((folder / "input.json").read_text())
        rgb = folder / "rgb.png"
        assert sha(rgb) == packet["rgb_sha256"]
        im = Image.open(rgb).convert("RGB")
        t0 = perf_counter()
        mask, score = _run_sam_on_box(im, packet["prompt"]["box"], sp, sam, "cpu")
        t1 = perf_counter()
        disp = depth(**dp(images=im, return_tensors="pt")).predicted_depth
        disp = torch.nn.functional.interpolate(disp[:, None], (320, 320), mode="bicubic",
                                                align_corners=False)[0, 0].numpy()
        t2 = perf_counter()
        p = np.asarray(packet["camera"]["proj"])
        k = torch.tensor([[160*p[0, 0], 0, 159.5-160*p[0, 2]],
                          [0, -160*p[1, 1], 159.5-160*p[1, 2]],
                          [0, 0, 1]], dtype=torch.float32)
        image = normalize(to_tensor(im), [.485, .456, .406], [.229, .224, .225])
        normal = model(image[None], intrins=k[None], mode="test")[-1][0].permute(1, 2, 0).numpy()
        t3 = perf_counter()
        np.savez(folder / "obs.npz", mask=mask, normal=normal, disp=disp)
        info = dict(meta, score=score, sam_s=t1-t0, depth_s=t2-t1, normal_s=t3-t2,
                    obs_sha=sha(folder / "obs.npz"))
        (folder / "meta.json").write_text(json.dumps(info, indent=2))
        print(folder.name, mask.sum(), normal[mask].mean(0), info, flush=True)


if __name__ == "__main__":
    prepare()
