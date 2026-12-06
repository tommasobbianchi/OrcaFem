"""Pipeline check: uniaxial tension of a homogeneous orthotropic bar has the closed form F = E*A*d/L."""
import numpy as np, sys
sys.path.insert(0, ".")
import ccx
L, W, H, E, d = 40.0, 10.0, 10.0, 2000.0, 0.04
nodes, el = ccx.box(4, 4, 8, W, H, L)           # z is the load axis (print Z)
bottom = np.where(nodes[:, 2] < 1e-9)[0]; top = np.where(nodes[:, 2] > L - 1e-9)[0]
inp = ["*NODE"] + [f"{i+1}, {x:.6f}, {y:.6f}, {z:.6f}" for i, (x, y, z) in enumerate(nodes)]
inp += ["*ELEMENT, TYPE=C3D8, ELSET=ALL"] + [f"{i+1}, " + ", ".join(str(n+1) for n in e) for i, e in enumerate(el)]
inp += ["*MATERIAL, NAME=M", "*ELASTIC, TYPE=ENGINEERING CONSTANTS", f"{E}, {E}, {E}, 0.35, 0.35, 0.35, {E/2.7:.3f}, {E/2.7:.3f}",
        f"{E/2.7:.3f}", "*SOLID SECTION, ELSET=ALL, MATERIAL=M",
        "*NSET, NSET=BOT", ccx.ids(bottom), "*NSET, NSET=TOP", ccx.ids(top),
        "*BOUNDARY", "BOT, 3, 3", f"TOP, 3, 3, {d}", "*BOUNDARY", "1, 1, 2",   # pin one node against rigid drift
        "*STEP", "*STATIC", "*NODE PRINT, NSET=BOT", "RF", "*END STEP"]
dat = ccx.run("\n".join(inp) + "\n", "tension", "/tmp/claude-1000/s/719452057895/scratchpad/ccx")
r = ccx.parse_dat(dat)
rf = next(v for (k, t), v in r.items() if k == "RF")
F = abs(sum(v[2] for v in rf.values()))
exp = E * W * H * d / L
assert abs(F - exp) / exp < 0.02, f"tension reaction {F:.2f} N vs closed form {exp:.2f} N"
print(f"ok tension: ccx {F:.2f} N, closed form {exp:.2f} N")
