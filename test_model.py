from model import compute_thermo_structural_metrics as f, match_profile

def run(mat="PLA", nz=210, bed=60, ch=0, lh=0.2, inf=20, w=3, x=100, y=100, z=50, **k):
    return f(mat, nz, bed, ch, lh, inf, w, x, y, z, **k)

def test():
    for s, want in [("PA6-CF","PA-CF"),("PCTG","PETG"),("PLA+","PLA"),("Generic PETG","PETG"),("Bambu ASA","ASA"),("PC","PC"),("TPU 95A","TPU")]:
        assert match_profile(s) == want, f"{s!r} -> {match_profile(s)!r}, want {want!r}"
    u = run("XYZ-Filament")
    assert u["matched"] is False and "UNKNOWN" in u["risk"], f"unknown must not map silently, got {u}"
    # weld physics
    a, b = run(nz=210)["z_bond_pct"], run(nz=230)["z_bond_pct"]; assert b > a, f"hotter nozzle must bond better {a} {b}"
    a, b = run(fan_pct=100)["z_bond_pct"], run(fan_pct=0)["z_bond_pct"]; assert a < b, f"more fan must bond worse {a} {b}"
    a, b = run("PC",280,110,0)["z_bond_pct"], run("PC",280,110,70)["z_bond_pct"]; assert b > a, f"hot chamber must help PC {a} {b}"
    assert 55 <= run()["z_bond_pct"] <= 90, f"PLA bond plausibility, got {run()['z_bond_pct']}"
    assert 55 <= run("PETG",245,80)["z_bond_pct"] <= 90, "PETG bond plausibility"
    assert run("ABS",255,100,0,fan_pct=0)["z_bond_pct"] > run("PLA")["z_bond_pct"] - 10, "ABS no-fan bonds well"
    # strength
    r = run(inf=100, w=20)
    assert r["yield_z_mpa"] <= r["yield_xy_mpa"] + 0.05, f"Z never stronger than XY, got {r}"
    lo, hi = run(inf=0), run(inf=100)
    assert lo["load_capacity_z_n"] < run(inf=20)["load_capacity_z_n"] < hi["load_capacity_z_n"], "infill monotonic"
    assert run(w=2)["load_capacity_z_n"] < run(w=5)["load_capacity_z_n"], "walls monotonic"
    assert 0 < lo["load_capacity_z_n"], f"0% infill still has walls, got {lo['load_capacity_z_n']}"
    cf = run("PA-CF",290,80,0,inf=100,w=20)
    assert cf["yield_z_mpa"] <= 0.4*70 + 0.1, f"CF Z cap, got {cf['yield_z_mpa']}"
    assert run(part_volume_mm3=100*100*50*0.3)["load_capacity_z_n"] < run()["load_capacity_z_n"], "smaller solid -> smaller capacity"
    # warping
    a, b = run("ABS",255,100,0,fan_pct=0)["warping_curl_mm"], run("ABS",255,100,90,fan_pct=0)["warping_curl_mm"]
    assert b < 0.3*a, f"enclosure must cut ABS warp, {a} -> {b}"
    assert run("PLA")["warping_curl_mm"] < run("ABS",255,100,0)["warping_curl_mm"], "PLA warps less than ABS"
    assert run("ABS",255,100,0,x=200,y=200)["warping_curl_mm"] > a, "bigger part warps more"
    assert run("ABS",255,110,0)["warping_curl_mm"] < run("ABS",255,60,0)["warping_curl_mm"], "hotter bed reduces warp"
    assert run("PA6",270,80,0)["warping_curl_mm"] > run("PETG",245,80,0)["warping_curl_mm"], "nylon warps more than PETG"
    # calibration knob
    assert run(calibration={"k_warp":2})["warping_curl_mm"] > run()["warping_curl_mm"], "k_warp scales"
    free = run()["warping_curl_mm"]
    lo, mid, hi = (run(calibration={"gc_bed_jm2": g}) for g in (1, 800, 1e6))
    assert lo["warping_curl_mm"] == free and lo["debonded_fraction"] == 1.0, f"negligible adhesion must equal unadhered, got {lo}"
    assert hi["warping_curl_mm"] == 0 and hi["debonded_fraction"] == 0, f"huge adhesion must hold the part, got {hi}"
    assert 0 < mid["warping_curl_mm"] < free, f"mid adhesion must reduce but not remove warp: {mid['warping_curl_mm']} vs {free}"
    gcs = [run(calibration={"gc_bed_jm2": g})["warping_curl_mm"] for g in (100, 300, 600, 900, 1200, 2000)]
    assert gcs == sorted(gcs, reverse=True), f"more adhesion must not warp more: {gcs}"
    assert run()["debonded_fraction"] is None and "unadhered" in run()["warp_basis"], "default basis is the unadhered bound"
    assert run(calibration={"k_strength":1.2})["calibrated"] is True and run()["calibrated"] is False

if __name__ == "__main__":
    test(); print("ok")

def test_beam():
    from model import beam_response as b
    solid = b(20, 20, 200, 2, 100, 2000, 40)
    assert abs(solid["EI_nmm2"] - 2000 * 20 ** 4 / 12) < 1, f"solid EI, got {solid['EI_nmm2']}"
    assert abs(solid["yield_force_n"] - 40 * (20 ** 3 / 6) / 200) < 1e-6, f"solid yield tip force, got {solid['yield_force_n']}"
    lo, hi = b(20, 20, 200, 2, 0, 2000, 40), b(20, 20, 200, 2, 50, 2000, 40)
    assert lo["EI_nmm2"] < hi["EI_nmm2"] < solid["EI_nmm2"], "EI monotonic in infill"
    assert b(20, 20, 200, 2, 20, 2000, 40, load="ss3pt")["yield_force_n"] > b(20, 20, 200, 2, 20, 2000, 40)["yield_force_n"], "ss3pt carries more than cantilever of same span"

def test_service():
    from model import service_response as sv, modulus_ratio
    kw = dict(width=20, depth=20, length=200, wall_t=2, infill_pct=20, load_n=10)
    cold, warm, hot = (sv("PLA", T, **kw) for T in (23, 50, 75))
    assert cold["deflection_mm"] < warm["deflection_mm"] < hot["deflection_mm"], f"hotter must deflect more: {cold['deflection_mm']}, {warm['deflection_mm']}, {hot['deflection_mm']}"
    assert abs(modulus_ratio("PLA", 23) - 1) < 1e-9 and hot["modulus_ratio"] < 0.1, f"PLA far above Tg must lose most stiffness, got {hot['modulus_ratio']}"
    assert sv("PLA", 40, hours=1000, **kw)["deflection_mm"] > sv("PLA", 40, hours=1, **kw)["deflection_mm"], "creep must add deflection"
    assert sv("PLA", 40, **kw)["creep_factor"] == 1.0, "no hours, no creep"
    assert sv("XYZ", 40, **kw)["matched"] is False, "unknown material must refuse"
    assert sv("PETG", 23, grad_k=0, **kw)["held_end_stress_mpa"] == 0 and sv("PETG", 63, **kw)["held_end_stress_mpa"] > 0, "held-end stress needs a temperature rise"
    b = sv("PETG", 23, grad_k=20, **kw)["thermal_bow_mm"]
    assert abs(b - 60e-6 * 20 / 20 * 200 ** 2 / 2) < 0.01, f"thermal bow should be alpha*grad*L^2/(2d), got {b}"

if __name__ == "__main__":
    test_service(); print("ok service")
    test_beam(); print("ok beam")
