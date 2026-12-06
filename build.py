#!/usr/bin/env python3
"""Generate one single-file plugin per architecture (model.py inlined) and zip them: python3 build.py [outdir]"""
import pathlib, sys, zipfile

ARCHS = ["linux_arm64", "linux_x86_64", "macosx_arm64", "macosx_x86_64", "win_arm64", "win_x86_64"]
here = pathlib.Path(__file__).parent
out = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else here / "dist")
tpl, model = (here / "plugin_template.py").read_text(), (here / "model.py").read_text()
# drop the model's own imports: the template already has them
model = "\n".join(l for l in model.splitlines() if l not in ("import math", "import re"))
(out / "plugins").mkdir(parents=True, exist_ok=True)
for arch in ARCHS:
    cls = "".join(p.capitalize() for p in arch.split("_"))
    (out / "plugins" / f"orcafem_plugin_{arch}.py").write_text(tpl.replace("# @@MODEL@@", model).replace("@@ARCH@@", arch).replace("@@CLS@@", cls))
with zipfile.ZipFile(out / "orcafem_workspace.zip", "w", zipfile.ZIP_DEFLATED) as z:
    for p in sorted((out / "plugins").glob("*.py")) + [here / "README.md"]:
        if p.exists(): z.write(p, p.relative_to(out) if p.parent == out / "plugins" else p.name)
print("built", len(ARCHS), "plugins ->", out)
