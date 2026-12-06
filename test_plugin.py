"""Builds the plugins into a temp dir, loads each against a stubbed `orca`, exercises inspect/stamp. python3 test_plugin.py"""
import importlib.util, json, pathlib, subprocess, sys, tempfile, types

here = pathlib.Path(__file__).parent
tmp = pathlib.Path(tempfile.mkdtemp())
subprocess.run([sys.executable, str(here / "build.py"), str(tmp)], check=True, capture_output=True)

class B: pass
class Res:
    @staticmethod
    def success(m="", d=""): return ("success", m)
    @staticmethod
    def skipped(m=""): return ("skipped", m)
    @staticmethod
    def failure(k, m=""): return ("failure", m)

def cube(n, size):  # axis-aligned cube [0,size]^3, outward triangles
    v = [(x, y, z) for z in (0, size) for y in (0, size) for x in (0, size)]
    t = [(0,2,1),(1,2,3),(4,5,6),(5,7,6),(0,1,4),(1,5,4),(2,6,3),(3,6,7),(0,4,2),(2,4,6),(1,3,5),(3,7,5)]
    return types.SimpleNamespace(vertices=lambda: v, triangles=lambda: t)

class Cfg:
    def __init__(s, d): s.d = d
    def has(s, k): return k in s.d
    def option(s, k): return s.d[k]

def load(arch, objects, fil, proc, stub_presets=True):
    o = types.ModuleType("orca"); o.plugin = lambda c: c; o.base = B; o.register_capability = lambda c: None
    o.ExecutionResult = Res; o.PluginResult = types.SimpleNamespace(RecoverableError="rec")
    for n in ("pages", "script", "slicing"):
        setattr(o, n, types.SimpleNamespace(PagesPluginCapabilityBase=B, ScriptPluginCapabilityBase=B, SlicingPipelineCapabilityBase=B, Step=types.SimpleNamespace(psGCodePostProcess=1)))
    ident = [[1,0,0,0],[0,1,0,0],[0,0,1,0]]
    mk = lambda name, mesh: types.SimpleNamespace(name=lambda: name, instance_count=lambda: 1, instance=lambda i: types.SimpleNamespace(matrix=lambda: ident), volumes=lambda: [types.SimpleNamespace(mesh=lambda: mesh)])
    bundle = types.SimpleNamespace(prints=lambda: types.SimpleNamespace(get_edited_preset=lambda: types.SimpleNamespace(config=lambda: Cfg(proc))),
                                   filaments=lambda: types.SimpleNamespace(get_edited_preset=lambda: types.SimpleNamespace(config=lambda: Cfg(fil))))
    o.host = types.SimpleNamespace(model=lambda: types.SimpleNamespace(objects=lambda: [mk(n, m) for n, m in objects]) if objects is not None else None,
                                   preset_bundle=lambda: bundle if stub_presets else None)
    sys.modules["orca"] = o
    sp = importlib.util.spec_from_file_location("p_" + arch, tmp / "plugins" / f"orcafem_plugin_{arch}.py")
    p = importlib.util.module_from_spec(sp); sp.loader.exec_module(p); return p

FIL = {"filament_type": ["PETG"], "nozzle_temperature": [245], "hot_plate_temp": [80], "chamber_temperature": [0], "fan_min_speed": [50]}
PROC = {"layer_height": 0.2, "sparse_infill_density": "20%", "wall_loops": 3}
GC = """; filament_type = ABS
; nozzle_temperature = 255,255
; hot_plate_temp = 100
; layer_height = 0.2
; sparse_infill_density = 15%
; wall_loops = 3
M83
G1 X0 Y0 Z5 F9000
G1 X200 Y0 E0 F9000
G1 X10 Y10 Z0.2
G1 X60 Y10 E2.5
G1 X60 Y40 E1.5
G1 X10 Y40 E1.5
G1 Z30
G1 X10 Y10 E1.0
G1 X250 Y250 F9000
"""

for arch in ["linux_arm64", "linux_x86_64", "macosx_arm64", "macosx_x86_64", "win_arm64", "win_x86_64"]:
    p = load(arch, [("cube", cube(0, 20))], FIL, PROC)
    r = p.inspect_active_plate()
    assert r["matched"] and r["target_arch"] == arch, f"{arch}: {r}"
    assert r["volume_basis"] == "mesh volume", f"mesh volume expected, got {r['volume_basis']} for {arch}"
    assert r["dimensions_mm"]["X"] == 20, f"bbox, got {r['dimensions_mm']}"

p = load("linux_x86_64", [("cube", cube(0, 20))], FIL, PROC)
assert abs(p._mesh_volume(cube(0, 20), None) - 8000) < 1e-6, f"cube volume, got {p._mesh_volume(cube(0, 20), None)}"
assert p.inspect_active_plate({"k_warp": 2})["warping_curl_mm"] > p.inspect_active_plate()["warping_curl_mm"], "k_warp config reaches the model"
two = load("linux_x86_64", [("small", cube(0, 10)), ("big", cube(0, 80))], FIL, PROC).inspect_active_plate()
assert two["name"] == "big" and len(two["objects"]) == 2, f"worst object must be reported, got {two.get('name')}"
assert load("linux_x86_64", [], FIL, PROC).inspect_active_plate()["risk"] == "NO OBJECTS ON PLATE", "empty plate"
assert load("linux_x86_64", None, FIL, PROC).inspect_active_plate()["risk"] == "NO OBJECTS ON PLATE", "no model"
u = load("linux_x86_64", [("c", cube(0, 20))], {**FIL, "filament_type": ["Unobtainium"]}, PROC).inspect_active_plate()
assert u["matched"] is False and "UNKNOWN" in u["risk"], f"unknown material must not be guessed, got {u['risk']}"
u = load("linux_x86_64", [("c", cube(0, 20))], {}, PROC).inspect_active_plate()
assert u["risk"] == "FILAMENT SETTINGS MISSING", f"missing settings must not default to PETG, got {u['risk']}"

# G-code: travels (X200, X250) and the Z5 approach must not inflate the box
cap = p.OrcaFEMSlicingPipelineCapability
d = cap._measure_gcode_bounds(GC)
assert d == (50.0, 30.0, 30.0), f"extruding-only bbox expected (50,30,30), got {d}"
assert cap._measure_gcode_bounds("G1 X1 Y1\nG1 X9 Y9\n") is None, "no extrusion -> None"
f = pathlib.Path(tmp) / "a.gcode"; f.write_text(GC)
res = cap().execute(types.SimpleNamespace(step=1, gcode_path=str(f)))
assert res[0] == "success" and f.read_text().startswith("; ====") and "Polymer: ABS" in f.read_text(), f"stamp, got {res}"
assert cap().execute(types.SimpleNamespace(step=1, gcode_path=str(f)))[1] == "Already stamped", "idempotent"
f.write_text(GC.replace("ABS", "Unobtainium")); res = cap().execute(types.SimpleNamespace(step=1, gcode_path=str(f)))
assert res[0] == "skipped" and not f.read_text().startswith("; ===="), f"unknown material must skip, got {res}"
print("ok: 6 plugins build, load, inspect, stamp")
