# /// script
# requires-python = ">=3.12"
# dependencies = []
#
# [tool.orcaslicer.plugin]
# name = "OrcaFEM Lite"
# description = "Physics-based Z-weld, anisotropic strength and warping estimator (uncalibrated, see README) for OrcaSlicer"
# author = "OrcaFEM"
# version = "1.1.0"
# platforms = ["@@ARCH@@"]
# ///

"""
OrcaFEM Lite — Native OrcaSlicer Python Plugin (@@ARCH@@)
Default OrcaSlicer plugin directory: ~/.config/OrcaSlicer/orca_plugins/orcafem_plugin/orcafem_plugin_@@ARCH@@.py
"""

import json
import math
import platform
import re
import orca

TARGET_ARCH = "@@ARCH@@"
CONFIG_KEYS = ("k_strength", "k_z_bond", "k_warp", "gc_bed_jm2")   # gc_bed_jm2 <= 0: bed adhesion not modelled (unadhered upper bound)

# @@MODEL@@


def _opt(cfg, key, default=None):
    """First element of a (possibly vector) preset option, or default when missing."""
    if cfg is None or not cfg.has(key):
        return default
    v = cfg.option(key)
    return v[0] if isinstance(v, (list, tuple)) and v else v


def _mesh_volume(mesh, mat):
    """Signed-volume sum over transformed triangles (mm3). None when the mesh API does not give index triples."""
    try:
        verts = [tuple(float(c) for c in v[:3]) for v in mesh.vertices()]
        if mat is not None:
            verts = [tuple(sum(mat[r][c] * v[c] for c in range(3)) + mat[r][3] for r in range(3)) for v in verts]
        vol = 0.0
        for t in mesh.triangles():
            a, b, c = (verts[int(i)] for i in t[:3])
            vol += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0
        return abs(vol)
    except Exception:
        return None


def _object_geometry(obj):
    """(dim_x, dim_y, dim_z, volume_mm3 or None, triangle_count) of one object, instance 0 transform applied."""
    mat = obj.instance(0).matrix() if obj.instance_count() > 0 else None
    lo, hi, vol, tris, vol_ok = [math.inf] * 3, [-math.inf] * 3, 0.0, 0, True
    for v in obj.volumes():
        mesh = v.mesh()
        tris += len(mesh.triangles())
        for p in mesh.vertices():
            q = [float(p[i]) for i in range(3)]
            if mat is not None:
                q = [sum(mat[r][c] * q[c] for c in range(3)) + mat[r][3] for r in range(3)]
            lo, hi = [min(a, b) for a, b in zip(lo, q)], [max(a, b) for a, b in zip(hi, q)]
        mv = _mesh_volume(mesh, mat)
        vol_ok, vol = vol_ok and mv is not None, vol + (mv or 0.0)
    if not math.isfinite(lo[0]):
        return None
    d = [max(1.0, h - l) for l, h in zip(lo, hi)]
    return d[0], d[1], d[2], (vol if vol_ok and vol > 0 else None), tris


def _plate_settings():
    """Read the edited presets. Missing values stay None: the caller refuses to guess a material."""
    s = {"filament_type": None, "nozzle_temp": None, "bed_temp": 60.0, "chamber_temp": 0.0, "layer_height": 0.2,
         "infill_pct": 20.0, "wall_loops": 3, "line_width": 0.45, "top_layers": 4, "fan_pct": 50.0}
    bundle = orca.host.preset_bundle()
    if bundle is None:
        return s
    proc, fil = bundle.prints().get_edited_preset().config(), bundle.filaments().get_edited_preset().config()
    for name, cfg, key, cast in (
        ("filament_type", fil, "filament_type", str), ("nozzle_temp", fil, "nozzle_temperature", float),
        ("bed_temp", fil, "hot_plate_temp", float), ("chamber_temp", fil, "chamber_temperature", float),
        ("fan_pct", fil, "fan_min_speed", float), ("layer_height", proc, "layer_height", float),
        ("infill_pct", proc, "sparse_infill_density", lambda x: float(str(x).rstrip("%"))),
        ("wall_loops", proc, "wall_loops", int), ("line_width", proc, "line_width", float),
        ("top_layers", proc, "top_shell_layers", int)):
        v = _opt(cfg, key)
        if v is not None:
            s[name] = cast(v)
    return s


def inspect_active_plate(cfg=None) -> dict:
    """One estimate per object (each has its own bbox/volume); the worst-warping object is reported, all are listed."""
    cfg = cfg or {}
    model = orca.host.model()
    objects = list(model.objects()) if model else []
    if not objects:
        return {"matched": False, "polymer": "", "risk": "NO OBJECTS ON PLATE", "target_arch": TARGET_ARCH}
    try:
        s = _plate_settings()
    except Exception as exc:
        return {"matched": False, "polymer": "", "risk": f"PRESETS UNREADABLE: {exc}", "target_arch": TARGET_ARCH}
    if not s["filament_type"] or s["nozzle_temp"] is None:
        return {"matched": False, "polymer": s["filament_type"] or "", "risk": "FILAMENT SETTINGS MISSING", "target_arch": TARGET_ARCH}
    cal = {k: float(cfg[k]) for k in CONFIG_KEYS if k in cfg}
    if cal.get("gc_bed_jm2", 0) <= 0: cal.pop("gc_bed_jm2", None)
    results, tris = [], 0
    for obj in objects:
        g = _object_geometry(obj)
        if g is None:
            continue
        dx, dy, dz, vol, n = g
        tris += n
        r = compute_thermo_structural_metrics(
            s["filament_type"], s["nozzle_temp"], s["bed_temp"], s["chamber_temp"], s["layer_height"], s["infill_pct"],
            s["wall_loops"], dx, dy, dz, line_width=s["line_width"], top_layers=s["top_layers"], fan_pct=s["fan_pct"],
            part_volume_mm3=vol, calibration=cal)
        r["name"] = obj.name() if hasattr(obj, "name") else "Part"
        r["volume_basis"] = "mesh volume" if vol else "bounding box (upper bound)"
        results.append(r)
    if not results:
        return {"matched": False, "polymer": s["filament_type"], "risk": "NO MESH DATA", "target_arch": TARGET_ARCH}
    worst = max(results, key=lambda r: (r.get("warping_curl_mm") or 0.0))
    worst.update(target_arch=TARGET_ARCH, host_machine=platform.machine(), object_count=len(objects), triangle_count=tris,
                 objects=[{"name": r["name"], "warping_curl_mm": r.get("warping_curl_mm"), "risk": r["risk"]} for r in results])
    return worst


ORCAFEM_PAGE_HTML = """<!DOCTYPE html>
<html lang="en">
<head><meta charset="UTF-8" />
<style>
  body { margin: 0; padding: 20px; background: #0f172a; color: #f1f5f9; font-family: system-ui, sans-serif; }
  .header { display: flex; align-items: center; justify-content: space-between; margin-bottom: 18px; }
  .badge { background: rgba(20,184,166,0.2); color: #2dd4bf; padding: 4px 10px; border-radius: 999px; font-size: 12px; font-weight: 600; }
  .grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr)); gap: 14px; }
  .card { background: #1e293b; border: 1px solid #334155; border-radius: 12px; padding: 14px; }
  .label { font-size: 11px; text-transform: uppercase; letter-spacing: 0.06em; color: #94a3b8; margin-bottom: 6px; }
  .val { font-size: 22px; font-weight: 700; color: #f8fafc; font-family: monospace; }
  .sub { font-size: 12px; color: #cbd5e1; margin-top: 4px; }
  button { background: #14b8a6; color: #042f2e; border: none; border-radius: 8px; padding: 8px 16px; font-weight: 700; cursor: pointer; font-size: 13px; }
</style></head>
<body>
  <div class="header">
    <div><h2 style="margin:0 0 4px 0;">OrcaFEM Advisor — @@ARCH@@</h2>
    <div style="font-size:12px;color:#94a3b8;">Per-object estimate: Z-weld healing, anisotropic strength, warping. Uncalibrated: use for ranking, not certification</div></div>
    <div style="display:flex;gap:10px;align-items:center;">
      <span id="part-info" class="badge">Waiting for plate...</span>
      <button onclick="refreshPlate()">Analyze Active Plate</button>
    </div>
  </div>
  <div class="grid">
    <div class="card"><div class="label">Detected Polymer</div><div id="m-poly" class="val">—</div><div id="m-tg" class="sub">Tg: —</div></div>
    <div class="card"><div class="label">Z-Layer Adhesion</div><div id="m-zbond" class="val" style="color:#38bdf8;">—</div><div id="m-yield" class="sub">Effective Yield: —</div></div>
    <div class="card"><div class="label">Predicted Warping Curl</div><div id="m-warp" class="val" style="color:#fb923c;">—</div><div id="m-temp" class="sub">Max Service Temp: —</div></div>
    <div class="card"><div class="label">Overall Risk</div><div id="m-risk" class="val" style="font-size:16px;color:#34d399;">—</div><div id="m-dims" class="sub">Size: —</div></div>
  </div>
  <script>
    function renderMetrics(d) {
      if (!d) return;
      document.getElementById('part-info').textContent = `${d.object_count || 0} object(s) · ${d.triangle_count || 0} tris`;
      document.getElementById('m-poly').textContent = d.polymer || '—';
      document.getElementById('m-tg').textContent = d.matched === false ? 'No material profile' : `Tg ${d.tg_c} °C · weld ${d.weld_time_s} s above ${d.bond_temp_c} °C`;
      document.getElementById('m-zbond').textContent = d.matched === false ? 'n/a' : `${d.z_bond_pct}% of bulk`;
      document.getElementById('m-yield').textContent = d.matched === false ? '' : `Z ${d.yield_z_mpa} / XY ${d.yield_xy_mpa} MPa · F_z ${d.load_capacity_z_n} N · F_xy ${d.load_capacity_xy_n} N (est. ×/÷${d.uncertainty.strength_x})`;
      document.getElementById('m-warp').textContent = d.matched === false ? 'n/a' : `~${d.warping_curl_mm} mm (×/÷${d.uncertainty.warp_x})`;
      document.getElementById('m-temp').textContent = d.matched === false ? '' : `Max Service Temp: ${d.max_service_temp_c} °C`;
      document.getElementById('m-risk').textContent = d.risk || 'LOW';
      if (d.dimensions_mm && d.matched !== false) document.getElementById('m-dims').textContent = `Size: ${d.dimensions_mm.X} × ${d.dimensions_mm.Y} × ${d.dimensions_mm.Z} mm`;
    }
    function refreshPlate() { if (window.orca && window.orca.postMessage) window.orca.postMessage({ type: 'analyze_plate' }); }
    if (window.orca && window.orca.onMessage) window.orca.onMessage(m => { if (m && m.type === 'metrics') renderMetrics(m.payload); });
    window.addEventListener('load', refreshPlate);
  </script>
</body></html>"""




def _fmt(v, unit=""):
    return "n/a" if v is None else f"{v}{unit}"


class OrcaFEMPageCapability(orca.pages.PagesPluginCapabilityBase):
    def get_name(self) -> str: return "OrcaFEM"
    def get_ui(self) -> str: return ORCAFEM_PAGE_HTML
    def on_message(self, data) -> None:
        if isinstance(data, dict) and data.get("type") == "analyze_plate":
            self.post_message({"type": "metrics", "payload": inspect_active_plate()})


class OrcaFEMQuickAnalysisCapability(orca.script.ScriptPluginCapabilityBase):
    def get_name(self) -> str: return "Analyze Build Plate Strength and Warping"
    def get_default_config(self) -> dict:
        return {"warn_warping_threshold_mm": 1.0, "min_z_bond_pct": 60.0, "k_strength": 1.0, "k_z_bond": 1.0, "k_warp": 1.0, "gc_bed_jm2": 0.0}
    def execute(self):
        try: cfg = {**self.get_default_config(), **json.loads(self.get_config() or "{}")}
        except Exception: cfg = self.get_default_config()
        m = inspect_active_plate(cfg)
        if not m.get("matched"):
            orca.host.ui.message(m["risk"], title="OrcaFEM Plate Report (@@ARCH@@)", buttons="ok", icon="warning")
            return orca.ExecutionResult.success("No estimate", json.dumps(m))
        summary = (
            f"Object: {m['name']} ({m['volume_basis']})\n"
            f"Polymer: {m['polymer']} (Tg {m['tg_c']} °C)\n"
            f"Size: {m['dimensions_mm']['X']} x {m['dimensions_mm']['Y']} x {m['dimensions_mm']['Z']} mm\n"
            f"Z weld: {m['z_bond_pct']}% of bulk ({m['weld_time_s']} s above {m['bond_temp_c']} °C)\n"
            f"Strength Z / XY: {m['yield_z_mpa']} / {m['yield_xy_mpa']} MPa  (F_z {m['load_capacity_z_n']} N, F_xy {m['load_capacity_xy_n']} N)\n"
            f"Warping lift (part NOT held by bed, upper bound): ~{m['warping_curl_mm']} mm (x/÷{m['uncertainty']['warp_x']})\n"
            f"Max service temp: {m['max_service_temp_c']} °C\n"
            f"Assessment: {m['risk']}\n"
            f"{'CALIBRATED' if m['calibrated'] else 'UNCALIBRATED estimate: rank options, do not certify'}"
        )
        bad = m["warping_curl_mm"] > float(cfg["warn_warping_threshold_mm"]) or m["z_bond_pct"] < float(cfg["min_z_bond_pct"])
        orca.host.ui.message(summary, title="OrcaFEM Plate Report (@@ARCH@@)", buttons="ok", icon="warning" if bad else "info")
        return orca.ExecutionResult.success("Plate analysis complete", json.dumps(m))


class OrcaFEMSlicingPipelineCapability(orca.slicing.SlicingPipelineCapabilityBase):
    def get_name(self) -> str: return "OrcaFEM G-Code Structural Stamp"
    def execute(self, ctx):
        if ctx.step != orca.slicing.Step.psGCodePostProcess:
            return orca.ExecutionResult.success()
        gcode_path = getattr(ctx, "gcode_path", None)
        if not gcode_path:
            return orca.ExecutionResult.skipped("No G-code path provided")
        try:
            with open(gcode_path, "r", encoding="utf-8", errors="ignore") as f:
                content = f.read()
            if "; OrcaFEM Structural & Thermal Report" in content:
                return orca.ExecutionResult.success("Already stamped")
            ftype = self._extract_str(content, "filament_type", "")
            dims = self._measure_gcode_bounds(content)
            if not ftype or dims is None:
                return orca.ExecutionResult.skipped("No filament_type or no extrusion moves: not stamping")
            bed = self._extract_float(content, "hot_plate_temp", self._extract_float(content, "bed_temperature", 60.0))
            m = compute_thermo_structural_metrics(
                ftype, self._extract_float(content, "nozzle_temperature", 0.0), bed,
                self._extract_float(content, "chamber_temperature", 0.0), self._extract_float(content, "layer_height", 0.2),
                self._extract_float(content, "sparse_infill_density", 20.0), int(self._extract_float(content, "wall_loops", 3.0)),
                *dims, line_width=self._extract_float(content, "line_width", 0.45),
                top_layers=int(self._extract_float(content, "top_shell_layers", 4.0)),
                fan_pct=self._extract_float(content, "fan_min_speed", 50.0))
            if not m["matched"]:
                return orca.ExecutionResult.skipped(m["risk"])
            stamp = (
                "; ============================================================\n"
                f"; OrcaFEM Structural & Thermal Report [{TARGET_ARCH}] (bounding-box basis, UNCALIBRATED)\n"
                f"; Polymer: {m['polymer']} (Tg {m['tg_c']} C)\n"
                f"; Z weld: {m['z_bond_pct']}% of bulk | Strength Z/XY: {m['yield_z_mpa']}/{m['yield_xy_mpa']} MPa\n"
                f"; Predicted warping lift: ~{m['warping_curl_mm']} mm | Max service temp: {m['max_service_temp_c']} C\n"
                f"; Assessment: {m['risk']}\n"
                "; ============================================================\n"
            )
            with open(gcode_path, "w", encoding="utf-8") as f:
                f.write(stamp + content)
            return orca.ExecutionResult.success("OrcaFEM report stamped into G-code")
        except Exception as exc:
            return orca.ExecutionResult.failure(orca.PluginResult.RecoverableError, f"OrcaFEM G-code stamp failed: {exc}")

    @staticmethod
    def _extract_str(text: str, key: str, default: str) -> str:
        m = re.search(rf";\s*{re.escape(key)}\s*=\s*([^\r\n;]+)", text)
        return m.group(1).strip().strip('"') if m else default

    @staticmethod
    def _extract_float(text: str, key: str, default: float) -> float:
        m = re.search(rf";\s*{re.escape(key)}\s*=\s*([+-]?\d*\.?\d+)", text)
        return float(m.group(1)) if m else default

    @staticmethod
    def _measure_gcode_bounds(text: str):
        """Bounding box of EXTRUDING moves only (travels, prime lines and wipes would inflate it). None if there are none."""
        lo, hi = [math.inf] * 3, [-math.inf] * 3
        x = y = z = 0.0
        e_prev, rel_e = 0.0, False
        for line in text.splitlines():
            if line.startswith("M83"): rel_e = True
            elif line.startswith("M82"): rel_e = False
            if not line.startswith(("G0 ", "G1 ", "G92 ")): continue
            vals = {w[0]: float(w[1:]) for w in line.split(";")[0].split()[1:] if len(w) > 1 and w[0] in "XYZE" and re.fullmatch(r"[-+]?\d*\.?\d+", w[1:])}
            if line.startswith("G92 "):
                e_prev = vals.get("E", e_prev)
                continue
            x, y, z = vals.get("X", x), vals.get("Y", y), vals.get("Z", z)
            e = vals.get("E")
            extruding = e is not None and (e > 0 if rel_e else e > e_prev)
            if e is not None and not rel_e: e_prev = e
            if extruding and ("X" in vals or "Y" in vals):
                lo, hi = [min(a, b) for a, b in zip(lo, (x, y, z))], [max(a, b) for a, b in zip(hi, (x, y, z))]
        if not math.isfinite(lo[0]):
            return None
        return max(1.0, hi[0] - lo[0]), max(1.0, hi[1] - lo[1]), max(1.0, hi[2])


@orca.plugin
class OrcaFEM@@CLS@@Plugin(orca.base):
    def register_capabilities(self) -> None:
        orca.register_capability(OrcaFEMPageCapability)
        orca.register_capability(OrcaFEMQuickAnalysisCapability)
        orca.register_capability(OrcaFEMSlicingPipelineCapability)
