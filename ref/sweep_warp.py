"""Warp sweep: plate L x L x h, ABS-like E/alpha, free-curl lift after bed release (bed bonded during build). Appends JSON lines."""
import json, sys, pathlib, itertools
import warp_ref
out = pathlib.Path(__file__).with_name("sweep_warp.jsonl")
done = {(r["L"], r["h"], r["dT"], r["bonded"]) for r in map(json.loads, out.read_text().splitlines())} if out.exists() else set()
E, a, Tb = 2000.0, 90e-6, 105.0
for L, h, dT, bonded in itertools.product((150, 200), (5, 10, 20, 40), (80,), (False,)):
    if (L, h, dT, bonded) in done: continue
    try:
        z, _ = warp_ref.warp(L, h, 10, E, a, Tb, Tb - dT, bonded=bonded, nxy=16, name=f"sw_{L}_{h}_{dT}_{int(bonded)}")
    except Exception as e:   # non-convergence in the snap-through regime is data too
        print(L, h, dT, bonded, "FAILED", str(e)[-80:].replace("\n", " "), flush=True); continue
    with out.open("a") as f: f.write(json.dumps({"L": L, "h": h, "dT": dT, "bonded": bonded, "E": E, "alpha": a, "lift": z}) + "\n")
    print(L, h, dT, bonded, round(z, 4), flush=True)
