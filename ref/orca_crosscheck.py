"""Cross-check of OrcaFem against OrcaSlicer's own heuristics (MaterialType.cpp thermal_length, Brim.cpp auto-brim width).
Orca values are heuristics, not measurements: this tests agreement in ORDER and TREND only. Orca source: libslic3r/MaterialType.cpp, Brim.cpp:298."""
import math, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).parent.parent))
import model

# Orca MaterialType table: (adhesion_coefficient, thermal_length mm). PA-CF/PA6 rows are 1/100.
ORCA = {"PLA": (1, 200), "PETG": (2, 100), "ABS": (1, 100), "PC": (1, 40), "PA6": (1, 100), "PA-CF": (1, 100), "TPU": (0.5, 1000)}
T_ENV = 40.0   # same effective-environment assumption for every material


def eps(k): m = model.POLYMER_DB[k]; return m["alpha"] * max(0.0, m["tb"] - T_ENV)


def orca_brim(L, h, k):
    """Brim.cpp:298 for a square first layer of side L: the second-moment term is ~1e-6*speed for L>=40, dropped."""
    adh, lth = ORCA[k]; d = L * math.sqrt(2)
    w = adh * min(min(d * 8 / lth * min(h, 30) / 30, 18), 1.5 * d)
    return 0.0 if (w < 5 and w < 1.5 * d) else w


def spearman(a, b):
    def r(v):   # average ranks for ties
        return [sum(i for i, y in enumerate(sorted(v)) if y == x) / sorted(v).count(x) for x in v]
    ra, rb = r(a), r(b); ma, mb = sum(ra) / len(ra), sum(rb) / len(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    return num / math.sqrt(sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb))


def run(gc_jm2=1.0, h=10.0):
    ks = [k for k in ORCA if k in model.POLYMER_DB]
    # 1) thermal_length vs warp propensity: L_th should fall as eps rises (L_crit ~ 1/sqrt(eps))
    g0 = lambda k: model.POLYMER_DB[k]["e_xy"] * h * eps(k) ** 2   # debond drive E*h*eps^2 (N/mm)
    rho_e = spearman([-ORCA[k][1] for k in ks], [eps(k) for k in ks])
    rho = spearman([-ORCA[k][1] for k in ks], [g0(k) for k in ks])
    print(f"-thermal_length vs strain eps : rank corr {rho_e:+.2f}\n-thermal_length vs G0=E*h*eps^2: rank corr {rho:+.2f}  ({len(ks)} materials)")
    print("  ", {k: (ORCA[k][1], round(eps(k) * 1e3, 2), round(g0(k) * 1e3, 2)) for k in ks}, "(L_th, eps e-3, G0 J/m2)")
    # 2) brim width vs our lift / debond at the same size
    rows = []
    for k in ks:
        m = model.POLYMER_DB[k]
        for L in (60, 100, 150, 200):
            g = g0(k)
            f, phi = model.debond_fraction(gc_jm2 / 1000 / g if g > 0 else 0.0, L / h)
            lift = phi * model.warp_lift_mm(eps(k), L, L, h)
            rows.append((k, L, orca_brim(L, h, k), f, lift))
            print(f"{k:6} L={L:3d} orca_brim={rows[-1][2]:5.1f} mm   debonded={f:.2f} lift={lift:5.2f} mm")
    rb = spearman([r[2] for r in rows], [r[4] for r in rows])
    print(f"brim width vs our lift rank correlation: {rb:+.2f}  (gc={gc_jm2} J/m2 is an unmeasured placeholder)")
    return rho, rb


if __name__ == "__main__":
    rho, rb = run()
    assert rho > 0.5, f"thermal_length does not fall with strain: rho={rho:.2f}"
