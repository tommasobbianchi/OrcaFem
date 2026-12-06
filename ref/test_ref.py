"""Reference-oracle checks: run before trusting any sweep. python3 test_ref.py"""
import subprocess, sys
import warp_ref
subprocess.run([sys.executable, "tension_check.py"], check=True)
E, a, Tb, Te, L, t = 2000.0, 90e-6, 105.0, 25.0, 20.0, 1.0
z, _ = warp_ref.warp(L, 2 * t, 2, E, a, Tb, Te, bonded=False, nxy=12, name="bm")
ana = 0.75 * a * (Tb - Te) / t * (L / 2) ** 2
assert 0.95 <= z / ana <= 1.03, f"bimorph corner lift ccx {z:.4f} vs Timoshenko {ana:.4f} (ratio {z/ana:.3f}); activation semantics broken"
print(f"ok: bimorph ccx {z:.4f} vs analytic {ana:.4f}")
