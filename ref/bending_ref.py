"""Cantilever with shell + infill-core section (core modulus = rho^n * E): tip deflection under tip load P, CalculiX vs Euler-Bernoulli+shear."""
import numpy as np, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ccx

def tip_deflection(side=20.0, t=2.0, length=200.0, E=2000.0, nu=0.35, core_ratio=0.2, P=10.0, ne=10, name="bend",
                   workdir="/tmp/claude-1000/s/719452057895/scratchpad/ccx"):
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
        inp += [f"*MATERIAL, NAME={nm}", "*ELASTIC", f"{Em}, {nu}"]
    inp += ["*SOLID SECTION, ELSET=SHELL, MATERIAL=MS", "*SOLID SECTION, ELSET=CORE, MATERIAL=MC"]
    root = np.where(nodes[:, 2] < 1e-9)[0]; tip = np.where(nodes[:, 2] > length - 1e-9)[0]
    inp += [f"*NSET, NSET=ROOT\n{ccx.ids(root)}", f"*NSET, NSET=TIP\n{ccx.ids(tip)}",
            "*BOUNDARY", "ROOT, 1, 3", "*STEP", "*STATIC", "*CLOAD"]
    inp += [f"{n+1}, 1, {P/len(tip):.8f}" for n in tip]
    inp += ["*NODE PRINT, NSET=TIP", "U", "*END STEP"]
    d = ccx.parse_dat(ccx.run("\n".join(inp) + "\n", name, workdir))
    u = next(v for (k, tm), v in d.items() if k == "U")
    return float(np.mean([v[0] for v in u.values()]))

def analytic(side=20.0, t=2.0, length=200.0, E=2000.0, nu=0.35, core_ratio=0.2, P=10.0):
    inner = side - 2 * t
    EI = E * (side ** 4 / 12 - (1 - core_ratio) * inner ** 4 / 12)
    GA = E / (2 * (1 + nu)) * (side ** 2 - (1 - core_ratio) * inner ** 2) * 5 / 6   # crude shear area
    return P * length ** 3 / (3 * EI) + P * length / GA

if __name__ == "__main__":
    for cr in (1.0, 0.2, 0.0):
        c, a = tip_deflection(core_ratio=max(cr, 1e-4), name=f"bend{cr}"), analytic(core_ratio=cr)
        print(f"core_ratio {cr}: ccx {c:.4f}  analytic {a:.4f}  ratio {c/a:.3f}")
