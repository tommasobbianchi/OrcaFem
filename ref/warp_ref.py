"""Layer-by-layer warping reference in CalculiX (quarter plate, symmetry planes x=0,y=0).
Each layer group is ADDed stress-free at T_b (thermal zero), then cooled to T_eff while earlier layers are already at T_eff.
Bed phase: bottom nodes bonded (ux,uy,uz=0). Final step: bed released, only symmetry + one z node held. Returns corner lift (mm)."""
import numpy as np, sys, re, pathlib
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import ccx

def warp(L, h, nl, E, alpha, Tb, Teff, nu=0.35, nxy=16, bonded=True, released=None, etype="C3D8I", workdir="/tmp/claude-1000/s/719452057895/scratchpad/ccx", name="warp"):
    half = L / 2
    nodes, el = ccx.box(nxy, nxy, nl, half, half, h)
    nid_layer = lambda k: np.unique(el[k * nxy * nxy:(k + 1) * nxy * nxy].ravel())
    inp = ["*NODE"] + [f"{i+1}, {x:.6f}, {y:.6f}, {z:.6f}" for i, (x, y, z) in enumerate(nodes)]
    inp += [f"*ELEMENT, TYPE={etype}, ELSET=ALL"] + [f"{i+1}, " + ", ".join(str(n+1) for n in e) for i, e in enumerate(el)]
    for k in range(nl):
        inp += [f"*ELSET, ELSET=L{k+1}", ccx.ids(range(k * nxy * nxy, (k + 1) * nxy * nxy))]   # GENERATE crashes ccx 2.21 with MODEL CHANGE
    inp += [f"*NSET, NSET=N{k+1}\n{ccx.ids(nid_layer(k))}" for k in range(nl)]
    dz = h / nl
    inp += [f"*NSET, NSET=F{k}\n{ccx.ids(np.where(np.abs(nodes[:, 2] - k * dz) < 1e-9)[0])}" for k in range(1, nl)]   # interface planes
    inp += ["*NSET, NSET=NALL, GENERATE", f"1, {len(nodes)}"]
    inp += ["*MATERIAL, NAME=M", "*ELASTIC", f"{E}, {nu}", f"*EXPANSION, ZERO={Tb}", f"{alpha}",
            "*SOLID SECTION, ELSET=ALL, MATERIAL=M"]
    bot = np.where(nodes[:, 2] < 1e-9)[0]; xs = np.where(nodes[:, 0] < 1e-9)[0]; ys = np.where(nodes[:, 1] < 1e-9)[0]
    corner = int(np.argmin(np.abs(nodes[:, 0] - half) + np.abs(nodes[:, 1] - half) + np.abs(nodes[:, 2] - h)))   # top far corner
    inp += [f"*NSET, NSET=BOT\n{ccx.ids(bot)}", f"*NSET, NSET=XS\n{ccx.ids(xs)}", f"*NSET, NSET=YS\n{ccx.ids(ys)}",
            f"*NSET, NSET=PIN\n{bot[0]+1}", f"*NSET, NSET=CORNER\n{corner+1}",
            "*INITIAL CONDITIONS, TYPE=TEMPERATURE", f"NALL, {Tb}"]
    sym = ["XS, 1, 1", "YS, 2, 2"]
    if released is not None:   # partial debond: BOT nodes in `released` carry no bed constraint at all, the rest stay bonded
        keep = np.setdiff1d(bot, np.asarray(released, dtype=int))
        inp += ([f"*NSET, NSET=BONDED\n{ccx.ids(keep)}"] if len(keep) else []) + [ f"*NSET, NSET=CORNERB\n{int(np.argmin(np.abs(nodes[:, 0] - half) + np.abs(nodes[:, 1] - half) + nodes[:, 2])) + 1}"]
    bed = ["BOT, 1, 3"] if bonded else ["BOT, 3, 3"]
    if released is not None:   # released nodes slide in xy but stay supported in z during the build, bonded nodes hold all three; the final step frees released z
        bed = (["BONDED, 1, 3"] if len(keep) else []) + [f"RELN, 3, 3"]
        inp += [f"*NSET, NSET=RELN\n{ccx.ids(np.asarray(released, dtype=int))}"]
    for k in range(nl):
        inp += ["*STEP, NLGEOM", "*STATIC"]
        if k == 0:
            inp += ["*BOUNDARY"] + sym + bed
            if released is not None: inp += ["*EL PRINT, ELSET=ALL, TOTALS=ONLY", "ENER"]   # ccx wants energy requests in step 1; printed every increment, last one is read
            # remove not-yet-active layers in first step
            inp += ["*MODEL CHANGE, TYPE=ELEMENT, REMOVE"] + [f"L{j+1}" for j in range(1, nl)]
        else:
            inp += ["*MODEL CHANGE, TYPE=ELEMENT, ADD", f"L{k+1}"]
        inp += ["*TEMPERATURE", f"NALL, {Tb}"] + [f"N{j+1}, {Teff}" for j in range(k)] + ([f"F{k}, {Tb}"] if k else []) + ["*END STEP"]   # deposit: new layer hot incl. its contact face
        inp += ["*STEP, NLGEOM", "*STATIC", "*TEMPERATURE", f"NALL, {Tb}"] + [f"N{j+1}, {Teff}" for j in range(k + 1)]
        if k == nl - 1 and released is None: inp += ["*NODE PRINT, NSET=BOT", "RF"]   # bed reactions just before release
        inp += ["*END STEP"]  # cool
    inp += ["*STEP, NLGEOM", "*STATIC", "*BOUNDARY, OP=NEW"] + sym + (["BONDED, 1, 3"] if released is not None and len(keep) else []) + ["PIN, 3, 3", "*NODE PRINT, NSET=" + ("CORNERB" if released is not None else "CORNER"), "U", "*END STEP"]
    dat = ccx.run("\n".join(inp) + "\n", name, workdir)
    if released is not None:   # partial-debond result: bottom-corner lift and total elastic energy of the final state
        r = ccx.parse_dat(dat); cb = [n for n in (int(np.argmin(np.abs(nodes[:, 0] - half) + np.abs(nodes[:, 1] - half) + nodes[:, 2])) + 1,)][0]
        u = [v for (k, t), v in r.items() if k == "U"][-1][cb][2]
        blk = pathlib.Path(dat).read_text().split("internal energy density")[-1].split("displacements")[0].splitlines()[1:]
        dens = [float(l.split()[2]) for l in blk if len(l.split()) == 3]
        vol = 4 * (half / nxy) ** 2 * (h / nl) / 8   # quarter model x4; 8 integration points per element, uniform mesh
        return u, vol * sum(dens)
    r = ccx.parse_dat(dat)
    u = next(v for (k, t), v in r.items() if k == "U")
    rf = next((v for (k, t), v in r.items() if k == "RF"), None)
    peel = None
    if rf:   # bed holds the part DOWN where it wants to lift (RF_z<0): resultant force and the area it acts on (quarter model x4)
        a2 = (half / nxy) ** 2
        def w(n):
            x, y = nodes[n, 0], nodes[n, 1]
            return a2 * (0.5 if x > 1e-9 and x < half - 1e-9 else 0.25 if False else 1) * ((0.5 if (x > half - 1e-9) else 1) * (0.5 if (y > half - 1e-9) else 1))
        tens = [(n - 1, -v[2]) for n, v in rf.items() if v[2] < 0]
        peel = {"force_n": 4 * sum(f for _, f in tens), "area_mm2": 4 * sum(w(n) for n, _ in tens)}
    warp.last_peel_mpa = peel
    return u[corner + 1][2], u[corner + 1]

if __name__ == "__main__":
    # bimorph check: two equal layers, free bed (bonded=False means only z-held), misfit eps = alpha*(Tb-Teff)
    L, t, E, a, Tb, Te = 60.0, 1.0, 2000.0, 90e-6, 105.0, 25.0
    z, u = warp(L, 2 * t, 2, E, a, Tb, Te, bonded=False, nxy=12, name="bimorph")
    eps = a * (Tb - Te); kappa = 0.75 * eps / t
    print("corner u (x,y,z):", [round(c, 4) for c in u], " analytic dish lift (kappa*(L/2)^2*2 /2):", round(kappa * (L / 2) ** 2, 4))
