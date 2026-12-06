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
