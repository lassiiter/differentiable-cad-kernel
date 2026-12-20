"""Differentiate cup mass and export the part under out/cup."""
import torch
import solidgrad as sg

m = sg.Model()
r_bot, r_top, h = m.param("r_bot", 30.0), m.param("r_top", 38.0), m.param("height", 90.0)
cup = m.compile(m.revolve([(0, 0), (r_bot, 0), (r_top, h), (r_top - 4, h), (r_bot - 4, 6), (0, 6)]))

theta = cup.initial_theta(dtype=torch.float64)
verts, faces, meta = cup(theta)                 # exact B-rep -> mesh, differentiable in theta
mp = sg.mass_properties(verts * 1e-3, faces, density=1100.0)
mp["mass"].backward()                           # d(mass)/d(r_bot, r_top, height) through the B-rep

print("Mass (kg)", mp["mass"].item(), "gradient (kg/mm)", theta.grad.tolist())
sg.export_part(cup, "out/cup", name="cup", density=1100.0)   # cup.usda, cup.xml, cup.urdf, step/
