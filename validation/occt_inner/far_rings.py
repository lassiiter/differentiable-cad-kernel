"""Winding, oriented incidence, samples and volume rates for translated round cutouts."""
import json
import sys

from far_profiles import Counter, OUT, PARAMS, solidgrad, environment, np, program, torch


def trial(model, t, angle, radius, n):
    w, h, _ = PARAMS
    a = model.capture([w, h, radius], circle_segments=n, height_segments=2)
    v = np.frombuffer(a.vertices_f64_bytes(), np.float64).reshape(-1, 3)-[t, -2*t, 3*t]
    f = np.frombuffer(a.triangles_u32_bytes(), np.uint32).reshape(-1, 3).astype(int)
    edges = Counter((i, j) for tri in f for i, j in zip(tri, np.roll(tri, -1)))
    bad = sum(i == j or count != 1 or edges[j, i] != 1 for (i, j), count in edges.items())
    # Inverse rotation restores the original sketch frame.
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    u = v[:, :2] @ [[c, -s], [s, c]] - [3., 6.5]
    dist = np.linalg.norm(u, axis=1)
    rim = np.abs(dist-radius) < 1e-5
    wall = f[rim[f].all(axis=1) & (np.ptp(v[f, 2], axis=1) > 1e-6)]
    p, q, r = v[wall].transpose(1, 0, 2)
    normal = np.cross(q-p, r-p)
    radial = u[wall].mean(axis=1) @ [[c, s], [-s, c]]
    dots = np.sum(normal[:, :2]*radial, axis=1)
    rings = []
    for z in [0., h]:
        xy = u[rim & (v[:, 2] == z)]
        phi = np.sort(np.arctan2(xy[:, 1], xy[:, 0]))
        gaps = np.diff(phi, append=phi[0]+2*np.pi)
        rings.append(dict(n=len(phi), max_angle_error=float(max(abs(gaps-2*np.pi/len(phi))))))
    m = rings[0]["n"]
    # Use the actual number of samples for a regular inscribed m-gon.
    k = .5*m*np.sin(2*np.pi/m)
    area = 5*w+42-k*radius**2
    exact = [5*h, area, -2*k*radius*h]
    pos = torch.tensor(v, requires_grad=True)
    y = solidgrad.mass_properties(pos, torch.tensor(f))["volume"]
    dv = torch.autograd.grad(y, pos)[0].numpy()
    grad = a.backward_bytes(dv.tobytes())[0]
    return dict(vertices=len(v), triangles=len(f), bad_edges=bad, wall=len(wall),
                wrong_normals=int((dots >= 0).sum()), rings=rings, radial_error=float(max(abs(dist[rim]-radius))),
                volume=a.volume, polygon_error=a.volume-area*h, gradient=grad,
                gradient_error=(np.array(grad)-exact).tolist())


def main(version):
    cases = []
    for angle in (0., 31., 90., 177.):
        for t in (0., 1e5, 1e7, 1e9):
            model = program("round", t, angle=angle)
            for radius in (.625, 1.25, 2.3):
                for n in (48, 96, 192):
                    row = dict(angle=angle, t=t, radius=radius, requested=n)
                    try:
                        row.update(trial(model, t, angle, radius, n))
                    except Exception as e:
                        row["exception"] = repr(e)
                    cases.append(row)
    (OUT/f"far_rings{version}.json").write_text(json.dumps(
        dict(environment=environment(), cases=cases), indent=2, allow_nan=False)+"\n")
    print(Counter((q["requested"], q.get("vertices"), q.get("bad_edges")) for q in cases))


if __name__ == "__main__":
    main(int(sys.argv[1]))
