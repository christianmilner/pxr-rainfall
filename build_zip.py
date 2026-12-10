"""Build dist/pxr_rainfall.zip for QGIS Plugins > Install from ZIP."""
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parent
SKIP_DIRS = {".git", "tests", "dist", "__pycache__", ".claude", ".vscode", "pxr"}
SKIP_FILES = {".DS_Store", ".gitignore", "build_zip.py"}

out = ROOT / "dist" / "pxr_rainfall.zip"
out.parent.mkdir(exist_ok=True)
with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zf:
    for path in sorted(ROOT.rglob("*")):
        rel = path.relative_to(ROOT)
        if path.is_file() and not SKIP_DIRS & set(rel.parts) and path.name not in SKIP_FILES and path.suffix != ".pyc":
            zf.write(path, Path("pxr_rainfall") / rel)
print(out)
