#!/usr/bin/env python3
"""Build and verify the IACR ePrint PDF and self-contained LuaLaTeX source bundle
for the release whitepaper (Dead Math Society template).

Outputs written to --out-dir:
  - ecdlp-lhalf-iacr-eprint.pdf   (primary PDF submission, 100% embedded fonts)
  - ecdlp-lhalf-iacr-source.zip   (self-contained LuaLaTeX source archive)

With --self-test, extracts the source zip into an isolated temporary directory,
compiles main.tex from scratch with latexmk -pdflua, and verifies zero errors,
zero undefined/multiply-defined references, zero overfull boxes, US Letter page
dimensions, and 100% embedded non-Type-3 fonts.
"""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent.parent
WHITEPAPER_DIR = ROOT / "whitepaper"
TEMPLATE_DIR = ROOT / "templates" / "dead-math-paper"

LUA_MODULES = [
    "cypherstack_mask.lua",
    "deadmath_firstpage_art.lua",
    "deadmath_marginalia.lua",
    "deadmath_sha256.lua",
    "sexy_ca.lua",
    "sexy_frame.lua",
    "sexy_hilbert.lua",
    "sexy_horizon.lua",
    "sexy_ink.lua",
    "sexy_logo.lua",
    "sexy_skyline.lua",
]

README_BUILD = """Standalone LuaLaTeX build instructions (Dead Math Society class):

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter.
Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and
Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New
Mexico State University, Las Cruces, NM), Freeman Slaughter (University of
South Florida), and Luke Szramowski (Cypher Stack).

1. Ensure TeX Live with LuaLaTeX and latexmk is installed.
2. Compile from this directory:

       latexmk -pdflua -interaction=nonstopmode -file-line-error main.tex

   The bundled .latexmkrc sets $pdf_mode = 4 so plain `latexmk main.tex` also
   builds with LuaLaTeX using the local deadmath-paper.cls and lua/ modules.
"""

BUNDLE_LATEXMKRC = """# Standalone LuaLaTeX configuration for the bundled Dead Math Society class.
$pdf_mode = 4;
"""


def _check_log_clean(log_path: Path) -> None:
    text = log_path.read_text(encoding="utf-8", errors="replace")
    hard_patterns = [
        (r"^! ", "TeX error"),
        (r"^.+:\d+: ", "file-line-error"),
        (r"LaTeX Warning: Reference .* undefined", "undefined reference"),
        (r"LaTeX Warning: Citation .* undefined", "undefined citation"),
        (r"LaTeX Warning: There were multiply-defined labels", "multiply-defined label"),
        (r"Package hyperref Warning:", "hyperref warning"),
        (r"Missing character:", "missing glyph"),
        (r"Overfull \\hbox", "overfull hbox"),
    ]
    failures: list[str] = []
    for pat, label in hard_patterns:
        hits = re.findall(pat, text, flags=re.M)
        if hits:
            failures.append(f"{label} ({len(hits)}x)")
    if failures:
        raise RuntimeError(f"LaTeX log check failed in {log_path}: {', '.join(failures)}")


def _check_pdf_quality(pdf_path: Path) -> tuple[int, str, int]:
    info = subprocess.run(["pdfinfo", str(pdf_path)], capture_output=True, text=True, check=True)
    pages = None
    page_size = ""
    for line in info.stdout.splitlines():
        if line.startswith("Pages:"):
            pages = int(line.split(":", 1)[1].strip())
        elif line.startswith("Page size:"):
            page_size = line.split(":", 1)[1].strip()
    if pages is None or pages < 1:
        raise RuntimeError(f"Could not determine page count for {pdf_path}")
    if "612 x 792" not in page_size:
        raise RuntimeError(f"Expected US Letter (612 x 792 pts), got: {page_size}")

    fonts = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    lines = fonts.stdout.splitlines()
    if len(lines) < 3:
        raise RuntimeError(f"Unexpected pdffonts output for {pdf_path}")
    emb_idx = lines[0].find("emb")
    if emb_idx < 0:
        raise RuntimeError("Could not locate emb column in pdffonts output")
    font_rows = lines[2:]
    for row in font_rows:
        if "Type 3" in row:
            raise RuntimeError(f"Forbidden Type 3 font detected: {row}")
        if row[emb_idx : emb_idx + 3].strip() != "yes":
            raise RuntimeError(f"Unembedded font detected: {row}")
    return pages, page_size, len(font_rows)


def _compile_dir(work_dir: Path) -> tuple[int, str, int]:
    proc = subprocess.run(
        ["latexmk", "-pdflua", "-interaction=nonstopmode", "-file-line-error", "-g", "main.tex"],
        cwd=str(work_dir),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        tail = "\n".join((proc.stdout + "\n" + proc.stderr).splitlines()[-40:])
        raise RuntimeError(f"latexmk failed (rc={proc.returncode}) in {work_dir}:\n{tail}")
    _check_log_clean(work_dir / "main.log")
    return _check_pdf_quality(work_dir / "main.pdf")


def build_bundle(out_dir: Path, self_test: bool) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    tex_src = WHITEPAPER_DIR / "main.tex"
    cls_src = TEMPLATE_DIR / "deadmath-paper.cls"
    if not tex_src.exists():
        raise FileNotFoundError(f"Missing {tex_src}")
    if not cls_src.exists():
        raise FileNotFoundError(f"Missing {cls_src}")

    zip_path = out_dir / "ecdlp-lhalf-iacr-source.zip"
    pdf_out = out_dir / "ecdlp-lhalf-iacr-eprint.pdf"

    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.write(tex_src, "main.tex")
        zf.write(cls_src, "deadmath-paper.cls")
        for mod in LUA_MODULES:
            mod_path = TEMPLATE_DIR / "lua" / mod
            if not mod_path.exists():
                raise FileNotFoundError(f"Missing {mod_path}")
            zf.write(mod_path, f"lua/{mod}")
        zf.writestr(".latexmkrc", BUNDLE_LATEXMKRC)
        zf.writestr("README-BUILD.txt", README_BUILD)

    # Always compile in an isolated temp directory built from the exact bundle
    # so the emitted PDF is guaranteed to match the zipped source archive.
    with tempfile.TemporaryDirectory(prefix="iacr-eprint-build-") as td:
        stage = Path(td)
        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(stage)
        pages, page_size, n_fonts = _compile_dir(stage)
        shutil.copy2(stage / "main.pdf", pdf_out)

    sha_pdf = hashlib.sha256(pdf_out.read_bytes()).hexdigest()
    sha_zip = hashlib.sha256(zip_path.read_bytes()).hexdigest()

    if self_test:
        with tempfile.TemporaryDirectory(prefix="iacr-eprint-selftest-") as td2:
            stage2 = Path(td2)
            with zipfile.ZipFile(zip_path, "r") as zf:
                zf.extractall(stage2)
            p2, ps2, f2 = _compile_dir(stage2)
            assert p2 == pages and ps2 == page_size and f2 == n_fonts

    print(
        f"[PASS] Built IACR ePrint artifacts in {out_dir}\n"
        f"  PDF: {pdf_out.name} ({pages} pages, {page_size}, {n_fonts}/{n_fonts} fonts embedded, sha256={sha_pdf})\n"
        f"  ZIP: {zip_path.name} ({zip_path.stat().st_size} bytes, sha256={sha_zip})\n"
        f"  Self-test: {'PASS' if self_test else 'skipped'}"
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Build IACR ePrint PDF and source zip for the whitepaper.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / ".scratch" / "iacr-submission",
        help="Output directory for ecdlp-lhalf-iacr-eprint.pdf and ecdlp-lhalf-iacr-source.zip",
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Re-extract the source zip into a clean temp directory and verify standalone LuaLaTeX rebuild",
    )
    args = parser.parse_args()
    return build_bundle(args.out_dir, args.self_test)


if __name__ == "__main__":
    raise SystemExit(main())
