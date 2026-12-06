"""Estimator vs CalculiX alignment. Tolerances are the claim being made; tighten them as the model improves."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent)); sys.path.insert(0, str(pathlib.Path(__file__).parent.parent))
import bending_ref as br
from model import beam_response
for cr, tol in ((1.0, 0.03), (0.2, 0.03), (0.0, 0.20)):
    c = br.tip_deflection(core_ratio=max(cr, 1e-4), name=f"al{cr}")
    m = beam_response(20, 20, 200, 2, cr * 100, 2000, 40)
    d = 10.0 / m["stiffness_n_per_mm"]
    assert abs(d / c - 1) < tol, f"cantilever tip deflection core {cr}: model {d:.4f} vs ccx {c:.4f} (tol {tol})"
    print(f"ok bending core {cr}: model {d:.4f} ccx {c:.4f} ({d/c-1:+.1%})")

# warp: model law vs the CalculiX sweep (free bed, layer activation). Tolerance 6 %: the fit residual over all converged rows.
import json, math
from model import warp_lift_mm
rows = [json.loads(l) for l in open(pathlib.Path(__file__).with_name("sweep_warp.jsonl"))]
free = [r for r in rows if not r["bonded"] and r["dT"] == 80]
assert len(free) >= 12, f"need the free-bed sweep, got {len(free)} rows"
worst = max(abs(warp_lift_mm(r["alpha"] * r["dT"], r["L"], r["L"], r["h"]) / r["lift"] - 1) for r in free)
assert worst < 0.06, f"warp law vs CalculiX worst deviation {worst:.1%} over {len(free)} cases"
print(f"ok warp law: {len(free)} CalculiX cases, worst deviation {worst:.1%}")

# debond: out-of-sample CalculiX run at L/h=15 (table spans L/h 5, 6, 10, 20); energy release G/G0 within 0.10 absolute, lift fraction within 0.04
import sys, math
sys.path.insert(0, str(pathlib.Path(__file__).parent)); sys.path.insert(0, str(pathlib.Path(__file__).parent.parent))
import sweep_debond, model
rows = sweep_debond.run(150, 10, n=12)
g0 = sweep_debond.E * 10 * (sweep_debond.ALPHA * (sweep_debond.TB - sweep_debond.TE)) ** 2
t = (math.log(15) - math.log(10)) / (math.log(20) - math.log(10)); l0 = rows[-1]["lift"]
gm = [x + t * (y - x) for x, y in zip(model._DB[10][0], model._DB[20][0])]
pm = [0] + [x + t * (y - x) for x, y in zip(model._DB[10][1], model._DB[20][1])]
for a_, b_ in list(zip(rows, rows[1:]))[1:-1]:   # skip the mesh-singular corner interval and the fully free end
    g = -(b_["U"] - a_["U"]) / (b_["A"] - a_["A"]) / g0; f = (a_["A"] + b_["A"]) / 2 / 150 ** 2
    assert abs(g - model._interp(f, model._DB_FMID, gm)) < 0.10, f"G/G0 at f={f:.3f}: ccx {g:.3f} vs table {model._interp(f, model._DB_FMID, gm):.3f}"
    fe = b_["A"] / 150 ** 2
    assert abs(b_["lift"] / l0 - model._interp(fe, [0] + model._DB_FEND, pm)) < 0.04, f"lift fraction at f={fe:.3f}"
print("ok debond table: out-of-sample L/h=15 CalculiX run")

# service: held-end thermal force and thermal bow of the shell+core beam vs CalculiX
import service_ref
from model import _section_fraction
for cr in (1.0, 0.2):
    f = service_ref.held_end_force(core_ratio=cr, name=f"sh{cr}")
    m = 2000 * 60e-6 * 40 * 400 * _section_fraction(20, 20, 2, 2, cr, 1.0)
    assert abs(m / f - 1) < 0.02, f"held-end force core {cr}: model {m:.1f} vs ccx {f:.1f}"
    bw = abs(service_ref.thermal_bow(core_ratio=cr, name=f"sb{cr}")); mb = 60e-6 * 20 / 20 * 200 ** 2 / 2
    assert abs(mb / bw - 1) < 0.03, f"thermal bow core {cr}: model {mb:.4f} vs ccx {bw:.4f}"
    print(f"ok service core {cr}: force {m/f-1:+.1%}, bow {mb/bw-1:+.1%}")
