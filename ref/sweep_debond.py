"""Partial-debond sweep: bonded build, then release bed nodes with i+j>=m (corner-first diamond) and record
bottom-corner lift and total elastic energy U. G(A) = -dU/dA gives the energy release rate along the debond path."""
import json, pathlib, sys, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ccx, warp_ref
E, ALPHA, TB, TE, NU = 2000.0, 90e-6, 105.0, 25.0, 0.35
out = pathlib.Path(__file__).with_name("sweep_debond.jsonl")


def run(L, h, n=12, dz=2.0, work="/tmp/claude-1000/s/719452057895/scratchpad/ccx"):
    nl = max(1, round(h / dz)); half = L / 2; d = half / n
    nodes, _ = ccx.box(n, n, nl, half, half, h)
    i = np.rint(nodes[:, 0] / d).astype(int); j = np.rint(nodes[:, 1] / d).astype(int)
    on_bed = nodes[:, 2] < 1e-9
    w = d * d * np.where((i == 0) | (i == n), .5, 1) * np.where((j == 0) | (j == n), .5, 1)   # tributary area of a quarter-model bed node
    rows = []
    for m in range(2 * n, -1, -2):
        rel = np.where(np.logical_and(on_bed, i + j >= m))[0]
        lift, U = warp_ref.warp(L, h, nl, E, ALPHA, TB, TE, nxy=n, released=rel, name=f"d{int(L)}_{int(h)}_{m}", workdir=work)
        rows.append(dict(L=L, h=h, n=n, nl=nl, m=m, A=4 * float(w[rel].sum()), U=U, lift=lift))
        print(rows[-1], flush=True)
    return rows


if __name__ == "__main__":
    with out.open("a") as f:
        for L, h in [(100, 10), (100, 20), (200, 10), (60, 10)]:
            for r in run(L, h):
                f.write(json.dumps(r) + "\n"); f.flush()
