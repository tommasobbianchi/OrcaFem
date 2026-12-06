"""Minimal CalculiX harness: structured C3D8 box mesh, .inp writer, run, parse nodal displacements/reactions.
Units: mm, N, MPa, K. Everything stdlib + numpy."""
import re, subprocess, pathlib, numpy as np

def box(nx, ny, nz, sx, sy, sz, x0=0.0, y0=0.0, z0=0.0):
    """Nodes (n,3) and C3D8 connectivity (m,8) 0-based, node id = i + (nx+1)*(j + (ny+1)*k)."""
    xs, ys, zs = (np.linspace(a, a + s, n + 1) for a, s, n in ((x0, sx, nx), (y0, sy, ny), (z0, sz, nz)))
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    nodes = np.stack([X.transpose(2, 1, 0).ravel(), Y.transpose(2, 1, 0).ravel(), Z.transpose(2, 1, 0).ravel()], 1)
    nid = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)
    el = [[nid(i, j, k), nid(i+1, j, k), nid(i+1, j+1, k), nid(i, j+1, k),
           nid(i, j, k+1), nid(i+1, j, k+1), nid(i+1, j+1, k+1), nid(i, j+1, k+1)]
          for k in range(nz) for j in range(ny) for i in range(nx)]
    return nodes, np.array(el)

def ids(arr):  # 1-based, 8 per line max 16 values per line for ccx
    a = [str(int(v) + 1) for v in arr]
    return "\n".join(", ".join(a[i:i+10]) for i in range(0, len(a), 10))

def run(inp_text, name, workdir):
    d = pathlib.Path(workdir); d.mkdir(parents=True, exist_ok=True)
    (d / f"{name}.inp").write_text(inp_text)
    p = subprocess.run(["ccx", name], cwd=d, capture_output=True, text=True, timeout=900)
    if not (d / f"{name}.dat").exists() or "*ERROR" in p.stdout + p.stderr:
        raise RuntimeError(f"ccx failed:\n{(p.stdout + p.stderr)[-1500:]}")
    return d / f"{name}.dat"

def parse_dat(path):
    """{(kind, step_increment_time): {node: [values]}} for displacements ('U') and reaction forces ('RF'); last block wins per kind."""
    out, cur, key = {}, None, None
    for line in pathlib.Path(path).read_text().splitlines():
        m = re.match(r"\s*(displacements|forces) .*time\s+([\d.Ee+-]+)", line)
        if m:
            key = ("U" if m.group(1) == "displacements" else "RF", float(m.group(2))); out[key] = {}; continue
        if key and line.strip():
            t = line.split()
            if len(t) >= 4:
                try: out[key][int(t[0])] = [float(v) for v in t[1:4]]
                except ValueError: key = None
    return out
