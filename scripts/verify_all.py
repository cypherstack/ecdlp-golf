#!/usr/bin/env python3
"""Run all fifteen standalone red-witness verification suites in parallel."""

import concurrent.futures
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent

SUITES = [
    ROOT / "papers" / "ec-dlog-golf-01-parallelogram-ties" / "verify_paper_01.py",
    ROOT / "papers" / "ec-dlog-golf-02-shift-collapse" / "verify_paper_02.py",
    ROOT / "papers" / "ec-dlog-golf-03-lll-free-batch-voronoi" / "verify_paper_03.py",
    ROOT / "papers" / "ec-dlog-golf-04-unphased-binary-recursion" / "verify_paper_04.py",
    ROOT / "papers" / "ec-dlog-golf-05-epsilon-free-windows" / "verify_paper_05.py",
    ROOT / "papers" / "ec-dlog-golf-06-dual-lattice-modp-and-outer-newton" / "verify_paper_06.py",
    ROOT / "papers" / "ec-dlog-golf-07-modular-form-free-tiers" / "verify_paper_07.py",
    ROOT / "papers" / "ec-dlog-golf-08-fast-1d-windows-and-fshift" / "verify_paper_08.py",
    ROOT / "papers" / "ec-dlog-golf-09-outer-collapse-pencils-and-walls" / "verify_paper_09.py",
    ROOT / "papers" / "ec-dlog-golf-10-adjoint-projection-smolyak-and-coarse-shells" / "verify_paper_10.py",
    ROOT / "papers" / "ec-dlog-golf-11-jacobi-theta-collapse-and-single-side-slopes" / "verify_paper_11.py",
    ROOT / "papers" / "ec-dlog-golf-12-unified-tiers-abelian-roots-and-b-audit" / "verify_paper_12.py",
    ROOT / "papers" / "ec-dlog-golf-13-mirror-barriers-fwht-and-x0b-conservation" / "verify_paper_13.py",
    ROOT / "papers" / "ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis" / "verify_paper_14.py",
    ROOT / "whitepaper" / "verify_whitepaper.py",
]


def run_one(script: Path):
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    proc = subprocess.run(
        [sys.executable, str(script)],
        cwd=str(script.parent),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    return script, proc.returncode, proc.stdout, proc.stderr


def main() -> int:
    failed = []
    mutants_rejected = 0
    mutants_total = 0
    mutant_re = re.compile(r"(\d+)/(\d+)\s+(?:rejected|mutants|red-witness)", re.IGNORECASE)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(run_one, SUITES))

    for script, rc, out, err in results:
        rel = script.relative_to(ROOT)
        status = "PASS" if rc == 0 else f"FAIL (exit {rc})"
        print(f"=== {rel}: {status} ===")
        if out.strip():
            print(out.strip())
            matches = mutant_re.findall(out)
            if matches:
                r_cnt, t_cnt = matches[-1]
                mutants_rejected += int(r_cnt)
                mutants_total += int(t_cnt)
        if err.strip():
            print(err.strip(), file=sys.stderr)
        if rc != 0:
            failed.append(str(rel))

    if failed:
        print(f"\nFAILED ({len(failed)}/{len(SUITES)}): {', '.join(failed)}", file=sys.stderr)
        return 1
    if mutants_total > 0:
        print(
            f"\nALL {len(SUITES)}/{len(SUITES)} VERIFICATION SUITES PASSED "
            f"({mutants_rejected}/{mutants_total} red-witness mutants rejected)."
        )
    else:
        print(f"\nALL {len(SUITES)}/{len(SUITES)} VERIFICATION SUITES PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
