"""Service-load references in CalculiX on the shell + infill-core beam of bending_ref.py (core modulus = core_ratio * E, same alpha).
held_end_force: both end faces fixed axially, uniform temperature rise dT -> reaction force.
thermal_bow: cantilever, linear temperature gradient across the depth (hot face - cold face = grad) -> tip deflection."""
import numpy as np, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ccx

WORK = "/tmp/claude-1000/s/719452057895/scratchpad/ccx"


def _model(side, t, length, E, nu, alpha, core_ratio, ne):
    nz = int(round(length / (side / ne)))
    nodes, el = ccx.box(ne, ne, nz, side, side, length)
    ij = [(e % ne, (e // ne) % ne) for e in range(len(el))]
    nt = int(round(t / (side / ne)))
    shell = [i for i, (a, b) in enumerate(ij) if a < nt or a >= ne - nt or b < nt or b >= ne - nt]
    core = sorted(set(range(len(el))) - set(shell))
    inp = ["*NODE"] + [f"{i+1}, {x:.6f}, {y:.6f}, {z:.6f}" for i, (x, y, z) in enumerate(nodes)]
    inp += ["*ELEMENT, TYPE=C3D8I, ELSET=ALL"] + [f"{i+1}, " + ", ".join(str(n+1) for n in e) for i, e in enumerate(el)]
    inp += ["*ELSET, ELSET=SHELL", ccx.ids(shell), "*ELSET, ELSET=CORE", ccx.ids(core)]
    for nm, Em in (("MS", E), ("MC", E * core_ratio)):
        inp += [f"*MATERIAL, NAME={nm}", "*ELASTIC", f"{Em}, {nu}", "*EXPANSION, ZERO=0", f"{alpha}"]
    inp += ["*SOLID SECTION, ELSET=SHELL, MATERIAL=MS", "*SOLID SECTION, ELSET=CORE, MATERIAL=MC",
            "*NSET, NSET=NALL, GENERATE", f"1, {len(nodes)}", "*INITIAL CONDITIONS, TYPE=TEMPERATURE", "NALL, 0"]
    return nodes, inp


def held_end_force(side=20.0, t=2.0, length=100.0, E=2000.0, nu=0.35, alpha=60e-6, core_ratio=0.2, dT=40.0, ne=10, name="held"):
    nodes, inp = _model(side, t, length, E, nu, alpha, core_ratio, ne)
    lo = np.where(nodes[:, 2] < 1e-9)[0]; hi = np.where(nodes[:, 2] > length - 1e-9)[0]
    # lateral rigid-body pins only (one node fixed in x, y; one more in y), ends fixed axially
    a = int(np.argmin(nodes[:, 0] + nodes[:, 1] + nodes[:, 2])); b = int(np.argmin(np.abs(nodes[:, 0] - side) + nodes[:, 1] + nodes[:, 2]))
    inp += [f"*NSET, NSET=LO\n{ccx.ids(lo)}", f"*NSET, NSET=HI\n{ccx.ids(hi)}",
            "*BOUNDARY", "LO, 3, 3", "HI, 3, 3", f"{a+1}, 1, 2", f"{b+1}, 2, 2",
            "*STEP", "*STATIC", "*TEMPERATURE", f"NALL, {dT}", "*NODE PRINT, NSET=LO", "RF", "*END STEP"]
    r = ccx.parse_dat(ccx.run("\n".join(inp) + "\n", name, WORK))
    rf = next(v for (k, tm), v in r.items() if k == "RF")
    return abs(sum(v[2] for v in rf.values()))


def thermal_bow(side=20.0, t=2.0, length=200.0, E=2000.0, nu=0.35, alpha=60e-6, core_ratio=1.0, grad=20.0, ne=10, name="bow"):
    nodes, inp = _model(side, t, length, E, nu, alpha, core_ratio, ne)
    root = np.where(nodes[:, 2] < 1e-9)[0]; tip = np.where(nodes[:, 2] > length - 1e-9)[0]
    inp += [f"*NSET, NSET=ROOT\n{ccx.ids(root)}", f"*NSET, NSET=TIP\n{ccx.ids(tip)}", "*BOUNDARY", "ROOT, 1, 3",
            "*STEP", "*STATIC", "*TEMPERATURE"]
    inp += [f"{i+1}, {grad * (nodes[i, 0] / side - 0.5):.6f}" for i in range(len(nodes))]   # gradient along x, mean 0
    inp += ["*NODE PRINT, NSET=TIP", "U", "*END STEP"]
    d = ccx.parse_dat(ccx.run("\n".join(inp) + "\n", name, WORK))
    u = next(v for (k, tm), v in d.items() if k == "U")
    return float(np.mean([v[0] for v in u.values()]))   # hot face is +x: it expands more, tip bends toward -x


if __name__ == "__main__":
    for cr in (1.0, 0.2):
        print(f"core {cr}: held force {held_end_force(core_ratio=cr, name=f'h{cr}'):.1f} N   bow {thermal_bow(core_ratio=cr, name=f'b{cr}'):.4f} mm")
