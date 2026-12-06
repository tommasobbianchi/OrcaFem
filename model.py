"""OrcaFEM Lite estimator: stdlib-only, pure functions, single source of truth (inlined into each plugin by build.py).

Basis (all constants DEDOTTO until calibrated against coupons, see CALIBRATION in README.md):
- Z bond: lumped-capacity cooling of one strand, time above the bonding temperature -> healing law eta = (t/t_ref)^0.25.
- Strength: anisotropic (XY raster vs Z interface), section fraction from walls/skins + infill density^n (Gibson-Ashby).
- Warp: thermal strain alpha*(T_bond - T_env_eff); free-curl corner lift 0.67*eps*L^2/h fitted to CalculiX layer-by-layer
  sweeps (ref/), thick-plate and large-deflection corrections included. Upper bound: assumes the part is not held by the bed.
"""
import math
import re

# tw = weld threshold C (healing time explodes below it: ~Tg+25 K amorphous, crystallisation onset for semicrystalline)
# sig_xy MPa printed along raster, e_xy MPa, tb = bonding/solidification temp C, hdt = low-load heat deflection C,
# alpha = effective shrink strain per K (incl. crystallisation for semicrystalline), z_cap = max Z/XY ratio (fibre-filled < 1)
POLYMER_DB = {
    "PLA":   {"tw": 85, "sig_xy": 55, "e_xy": 3000, "tg": 60,  "tb": 60,  "hdt": 55,  "alpha": 70e-6,  "z_cap": 1.0, "ideal_nozzle": 210},
    "PETG":  {"tw": 105, "sig_xy": 42, "e_xy": 2000, "tg": 80,  "tb": 80,  "hdt": 70,  "alpha": 60e-6,  "z_cap": 1.0, "ideal_nozzle": 245},
    "ABS":   {"tw": 130, "sig_xy": 36, "e_xy": 2000, "tg": 105, "tb": 105, "hdt": 90,  "alpha": 90e-6,  "z_cap": 1.0, "ideal_nozzle": 255},
    "ASA":   {"tw": 130, "sig_xy": 36, "e_xy": 1900, "tg": 105, "tb": 105, "hdt": 92,  "alpha": 90e-6,  "z_cap": 1.0, "ideal_nozzle": 260},
    "PC":    {"tw": 175, "sig_xy": 55, "e_xy": 2200, "tg": 145, "tb": 145, "hdt": 125, "alpha": 65e-6,  "z_cap": 1.0, "ideal_nozzle": 280},
    "PA6":   {"tw": 175, "sig_xy": 45, "e_xy": 1500, "tg": 60,  "tb": 175, "hdt": 70,  "alpha": 180e-6, "z_cap": 1.0, "ideal_nozzle": 270},
    "PA-CF": {"tw": 175, "sig_xy": 70, "e_xy": 6000, "tg": 60,  "tb": 175, "hdt": 150, "alpha": 55e-6,  "z_cap": 0.4, "ideal_nozzle": 290},
    "TPU":   {"tw": 100, "sig_xy": 25, "e_xy": 90,   "tg": 45,  "tb": 80,  "hdt": 60,  "alpha": 100e-6, "z_cap": 1.0, "ideal_nozzle": 225},
}
# ordered: first match wins (CF-nylon before PA6, PCTG before PC)
ALIASES = [
    (r"PA.*CF|CF.*PA|PAHT.*CF|NYLON.*CF", "PA-CF"), (r"PCTG|PETG|PET-G|PET\b", "PETG"), (r"PA ?6|PA12|PA\b|NYLON|PAHT", "PA6"),
    (r"PLA", "PLA"), (r"ABS", "ABS"), (r"ASA", "ASA"), (r"PC", "PC"), (r"TPU|TPE|FLEX", "TPU"),
]
RHO_C = 2.25e6      # J/m3K, volumetric heat capacity of a polymer melt
Z_VOID = 0.9        # inter-strand voids cap Z strength below bulk even for a perfect weld
T_REF = 12.0        # s above T_bond for a full-strength weld (calibration knob)
H_BASE, H_FAN = 12.0, 0.45   # W/m2K natural convection, + per % fan
T_AMBIENT = 25.0


def match_profile(filament_type):
    s = (filament_type or "").upper()
    for pat, key in ALIASES:
        if re.search(pat, s):
            return key
    return None


def warp_lift_mm(eps, dim_x, dim_y, dim_z):
    """Corner lift of an unadhered, layer-built plate (mm). Fitted to ref/sweep_warp.jsonl (CalculiX, layer activation, C3D8I):
    linear law 0.67*eps*L^2/h within 1 % for h/L<=0.2, +0.45*(h/L)^3 thick correction, 1/(1+0.0533*(lin/h)^1.7) large-deflection stiffening.
    L is the equivalent side sqrt((Lx^2+Ly^2)/2): exact for squares, an assumption for rectangles."""
    le2 = (dim_x ** 2 + dim_y ** 2) / 2
    lin = 0.67 * eps * le2 / dim_z * (1 + 0.45 * (dim_z / math.sqrt(le2)) ** 3)
    return lin / (1 + 0.0533 * (lin / dim_z) ** 1.7)

# Bed debond (CalculiX, ref/sweep_debond.jsonl, n=12 hex mesh; an n=16 run agrees on the plateau within 3 pct): bonded centre, corner-first diamond debond, fixed eigenstrain.
# G/G0 = energy release rate -dU/dA over G0 = E*h*eps^2, at area fraction _DB_FMID; phi = corner lift / unadhered lift at _DB_FEND. Keys: L/h.
# The corner value (first entry) is a mesh-dependent singularity; the 0.1-0.8 plateau (~1.1-1.4) is what sets the arrest.
_DB_FMID = [0.012, 0.047, 0.109, 0.2, 0.318, 0.462, 0.613, 0.745, 0.849, 0.925, 0.974, 0.996]
_DB_FEND = [0.023, 0.071, 0.148, 0.252, 0.384, 0.54, 0.686, 0.804, 0.894, 0.957, 0.991, 1.0]
_DB = {5: ([3.27, 1.93, 1.56, 1.34, 1.16, 1.16, 0.94, 0.74, 0.56, 0.32, 0.1, 0.01], [0.194, 0.264, 0.344, 0.433, 0.524, 0.615, 0.717, 0.827, 0.922, 0.982, 1.0, 1.0]), 6: ([2.56, 1.63, 1.38, 1.22, 1.08, 1.07, 0.97, 0.84, 0.65, 0.38, 0.11, 0.0], [0.146, 0.212, 0.293, 0.385, 0.483, 0.578, 0.684, 0.802, 0.909, 0.978, 1.0, 1.0]), 10: ([2.11, 1.5, 1.32, 1.23, 1.14, 1.1, 1.13, 1.2, 1.06, 0.72, 0.27, 0.0], [0.082, 0.138, 0.21, 0.297, 0.396, 0.496, 0.602, 0.734, 0.865, 0.96, 0.998, 1.0]), 20: ([1.78, 1.37, 1.25, 1.19, 1.15, 1.09, 1.25, 1.45, 1.33, 0.96, 0.45, 0.0], [0.051, 0.102, 0.171, 0.258, 0.362, 0.475, 0.594, 0.74, 0.871, 0.957, 0.997, 1.0])}


def _interp(x, xs, ys):
    if x <= xs[0]: return ys[0]
    for i in range(1, len(xs)):
        if x <= xs[i]: return ys[i - 1] + (ys[i] - ys[i - 1]) * (x - xs[i - 1]) / (xs[i] - xs[i - 1])
    return ys[-1]


def debond_fraction(gc_over_g0, l_over_h):
    """(debonded area fraction, corner-lift fraction of the unadhered value) at which the debond front arrests, i.e. where the CalculiX
    energy release rate first falls to Gc. L/h outside 5..20 is clamped (extrapolation untested). Gc above the corner peak -> (0, 0)."""
    r = min(max(l_over_h, 5.0), 20.0)
    ks = sorted(_DB); lo = max(k for k in ks if k <= r); hi = min(k for k in ks if k >= r)
    t = 0.0 if hi == lo else (math.log(r) - math.log(lo)) / (math.log(hi) - math.log(lo))
    g = [a + t * (b - a) for a, b in zip(_DB[lo][0], _DB[hi][0])]
    ph = [0.0] + [a + t * (b - a) for a, b in zip(_DB[lo][1], _DB[hi][1])]
    fe = [0.0] + _DB_FEND
    if gc_over_g0 >= g[0]: return 0.0, 0.0
    for i in range(1, len(g)):
        if g[i] <= gc_over_g0:   # crossing between mid-points i-1 and i: arrest area interpolated, lift read from the end-of-interval table
            f = _DB_FMID[i - 1] + (_DB_FMID[i] - _DB_FMID[i - 1]) * (g[i - 1] - gc_over_g0) / (g[i - 1] - g[i])
            return f, _interp(f, fe, ph)
    return 1.0, 1.0


def _section_fraction(a, b, t_a, t_b, rho_core, n):
    """Solid fraction of an a x b section: shell thickness t_a/t_b on the sides, infill rho^n inside."""
    inner = max(0.0, 1 - 2 * t_a / a) * max(0.0, 1 - 2 * t_b / b)
    return (1 - inner) + inner * (rho_core ** n)


def compute_thermo_structural_metrics(
    filament_type, nozzle_temp, bed_temp, chamber_temp, layer_height, infill_pct, wall_loops,
    dim_x, dim_y, dim_z, *, line_width=0.45, top_layers=4, fan_pct=50.0,
    part_volume_mm3=None, calibration=None, infill_exp=1.0,
):
    cal = {"k_strength": 1.0, "k_z_bond": 1.0, "k_warp": 1.0, "gc_bed_jm2": None, **(calibration or {})}
    key = match_profile(filament_type)
    dims = {"X": round(dim_x, 2), "Y": round(dim_y, 2), "Z": round(dim_z, 2)}
    if key is None:
        return {"matched": False, "matched_profile": None, "polymer": filament_type, "dimensions_mm": dims,
                "risk": f"UNKNOWN MATERIAL (no profile for '{filament_type}')", "calibrated": False}
    m = POLYMER_DB[key]
    t_env = chamber_temp if chamber_temp and chamber_temp > 0 else T_AMBIENT

    # --- interlayer weld (healing) ---
    v_over_a = line_width * layer_height / (2 * (line_width + layer_height)) * 1e-3   # m
    tau = RHO_C * v_over_a / (H_BASE + H_FAN * max(0.0, min(100.0, fan_pct)))
    t_weld = tau * math.log((nozzle_temp - t_env) / (m["tw"] - t_env)) if nozzle_temp > m["tw"] > t_env else 0.0
    eta = min(Z_VOID, cal["k_z_bond"] * Z_VOID * (t_weld / T_REF) ** 0.25) if t_weld > 0 else 0.0

    # --- strength / stiffness ---
    sig_xy = m["sig_xy"] * cal["k_strength"]
    sig_z = sig_xy * min(eta, m["z_cap"])
    e_z = m["e_xy"] * min(m["z_cap"], 0.8 + 0.2 * eta)
    rho = max(0.0, min(100.0, infill_pct)) / 100.0
    t_w, t_s = max(1, wall_loops) * line_width, top_layers * layer_height
    area = part_volume_mm3 / dim_z if part_volume_mm3 else dim_x * dim_y
    sx = math.sqrt(area * dim_x / dim_y)
    sy = area / sx
    f_z = _section_fraction(sx, sy, t_w, t_w, rho, infill_exp)
    f_xy = _section_fraction(sy, dim_z, t_w, t_s, rho, infill_exp)
    yield_z, yield_xy = sig_z * f_z, sig_xy * f_xy
    force_z, force_xy = yield_z * area, yield_xy * sy * dim_z

    # --- warping ---
    t_eff = t_env + 0.3 * (bed_temp - t_env)
    eps = m["alpha"] * max(0.0, m["tb"] - t_eff)
    warp = cal["k_warp"] * warp_lift_mm(eps, dim_x, dim_y, dim_z)
    basis, debond = "unadhered upper bound (CalculiX-aligned)", None
    if cal["gc_bed_jm2"] is not None:   # bed adhesion energy (coupon-measured, J/m^2 = 1e-3 N/mm) limits the debond
        g0 = m["e_xy"] * dim_z * eps ** 2   # MPa*mm = N/mm
        f, phi = debond_fraction(cal["gc_bed_jm2"] / 1000.0 / g0 if g0 > 0 else 0.0, math.sqrt((dim_x ** 2 + dim_y ** 2) / 2) / dim_z)
        warp *= phi; debond = round(f, 3)
        basis = "bed-adhesion limited (CalculiX energy release, corner-first debond)"

    risk = "LOW (Optimal)"
    if warp > 1.2 or eta < 0.55:
        risk = "HIGH"
    elif warp > 0.5 or eta < 0.68:
        risk = "MODERATE"
    return {
        "matched": True, "matched_profile": key, "polymer": key, "tg_c": m["tg"], "bond_temp_c": m["tw"],
        "weld_time_s": round(t_weld, 2), "z_bond_pct": round(eta * 100, 1),
        "yield_xy_mpa": round(yield_xy, 1), "yield_z_mpa": round(yield_z, 1),
        "eff_yield_mpa": round(min(yield_xy, yield_z), 1),
        "load_capacity_z_n": round(force_z), "load_capacity_xy_n": round(force_xy),
        "eff_modulus_mpa": round(e_z * f_z, 1),
        "warping_curl_mm": round(warp, 2), "warp_basis": basis, "debonded_fraction": debond, "max_service_temp_c": m["hdt"],
        "risk": risk, "dimensions_mm": dims,
        "uncertainty": {"strength_x": 1.0 if cal["k_strength"] != 1.0 else 1.6, "warp_x": 1.3 if cal["k_warp"] != 1.0 else 1.5},
        "calibrated": cal != {"k_strength": 1.0, "k_z_bond": 1.0, "k_warp": 1.0, "gc_bed_jm2": None},
    }


def beam_response(width, depth, length, wall_t, infill_pct, e_mpa, sigma_y, *, load="cantilever", nu=0.35, infill_exp=1.0):
    """Printed rectangular beam (shell wall_t, infill core at rho^n of the shell modulus), bending in the `depth` direction.
    load: 'cantilever' (tip force) or 'ss3pt' (simply supported, centre force). First yield = outer shell fibre at sigma_y.
    Aligned against CalculiX in ref/test_align.py (EI to ~1 %, hollow sections ~15 % off)."""
    rho = (max(0.0, min(100.0, infill_pct)) / 100.0) ** infill_exp
    ib, idp = max(0.0, width - 2 * wall_t), max(0.0, depth - 2 * wall_t)
    ei = e_mpa * (width * depth ** 3 / 12 - (1 - rho) * ib * idp ** 3 / 12)
    ga = e_mpa / (2 * (1 + nu)) * (width * depth - (1 - rho) * ib * idp) * 5 / 6
    m_y = sigma_y * ei / (e_mpa * depth / 2)
    k, p_y = (3 * ei / length ** 3, m_y / length) if load == "cantilever" else (48 * ei / length ** 3, 4 * m_y / length)
    shear = length if load == "cantilever" else length / 4
    stiff = 1.0 / (1.0 / k + shear / ga)
    return {"EI_nmm2": ei, "yield_force_n": p_y, "stiffness_n_per_mm": stiff, "deflection_at_yield_mm": p_y / stiff}

# Service-temperature behaviour: (modulus floor above Tg as a fraction of E at 23 C, Tg transition half-width K, creep exponent at 23 C).
# DEDOTTO material inputs: CalculiX cannot check them, coupons at temperature must (README, calibration).
SERVICE_DB = {
    "PLA": (0.03, 4.0, 0.04), "PETG": (0.03, 4.0, 0.04), "ABS": (0.02, 4.0, 0.04), "ASA": (0.02, 4.0, 0.04),
    "PC": (0.02, 5.0, 0.03), "PA6": (0.12, 10.0, 0.05), "PA-CF": (0.35, 12.0, 0.03), "TPU": (0.30, 15.0, 0.10),
}


def modulus_ratio(key, temp_c):
    """E(T)/E(23 C): logistic drop centred on Tg (floor = rubbery/crystalline plateau)."""
    floor, w, _ = SERVICE_DB[key]; tg = POLYMER_DB[key]["tg"]
    f = lambda t: floor + (1 - floor) / (1 + math.exp((t - tg) / w))
    return f(temp_c) / f(23.0)


def service_response(filament_type, temp_c, *, width, depth, length, wall_t, infill_pct, load_n=0.0, load="cantilever",
                     hours=0.0, grad_k=0.0, dt_from_c=23.0, calibration=None, infill_exp=1.0, alpha=None):
    """Finished beam at service temperature: deflection under load_n (elastic E(T), then creep E(t)=E(T)*(t/1h)^-n), utilisation vs sigma_y(T),
    thermal bow for a linear through-depth gradient grad_k (K, hot face minus cold face), and the force/stress if both ends are held
    while heating from dt_from_c. Beam mechanics aligned with CalculiX (ref/test_align.py); E(T), sigma_y(T) and creep are material inputs."""
    key = match_profile(filament_type)
    if key is None: return {"matched": False, "risk": "UNKNOWN MATERIAL"}
    cal = {"k_creep": 1.0, **(calibration or {})}
    m = POLYMER_DB[key]; r = modulus_ratio(key, temp_c)
    e_t, sig_t = m["e_xy"] * r, m["sig_xy"] * r ** 0.7
    n_c = SERVICE_DB[key][2] * cal["k_creep"] * (1 + 2 * max(0.0, min(1.0, (temp_c - 23) / max(1.0, m["tg"] - 23))))
    creep = max(hours, 1.0) ** n_c if hours > 0 else 1.0
    b = beam_response(width, depth, length, wall_t, infill_pct, e_t, sig_t, load=load, infill_exp=infill_exp)
    defl = load_n / b["stiffness_n_per_mm"] * creep
    a = alpha if alpha is not None else m["alpha"]
    kap = a * grad_k / depth
    bow = kap * length ** 2 / (2 if load == "cantilever" else 8)
    rho = (max(0.0, min(100.0, infill_pct)) / 100.0) ** infill_exp
    area = width * depth * _section_fraction(width, depth, wall_t, wall_t, rho, 1.0)
    sig_th = e_t * a * (temp_c - dt_from_c)   # held-end thermal stress, secant modulus at service temperature
    util = (load_n / b["yield_force_n"]) if b["yield_force_n"] > 0 else float("inf")
    return {"matched": True, "polymer": key, "e_service_mpa": round(e_t, 1), "yield_service_mpa": round(sig_t, 1),
            "modulus_ratio": round(r, 3), "stiffness_n_per_mm": round(b["stiffness_n_per_mm"], 2),
            "deflection_mm": round(defl, 3), "creep_factor": round(creep, 3), "load_utilisation": round(util, 3),
            "thermal_bow_mm": round(bow, 3), "held_end_stress_mpa": round(sig_th, 2), "held_end_force_n": round(sig_th * area, 1),
            "risk": "HIGH" if util > 1 or abs(sig_th) > sig_t else "MODERATE" if util > 0.5 or abs(sig_th) > 0.5 * sig_t else "LOW",
            "uncertainty": {"deflection_x": 1.3 if hours <= 0 and temp_c < m["tg"] - 15 else 2.0}}
