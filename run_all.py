#!/usr/bin/env python3
"""
Master pipeline runner for the Lupus Nephritis (LN) Wnt/beta-catenin lncRNA
reproducible analysis repository (scripts 01 through 06).

Runs each standalone script sequentially using the active Python interpreter
(sys.executable) with UTF-8 stdio enabled for Windows PowerShell compatibility.

Usage (Windows PowerShell, single-line):
    python run_all.py
    python run_all.py --dry-run
    python run_all.py --skip 03 04
    python run_all.py --only 02 06
    python run_all.py --continue-on-error
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Iterable, List, Optional, Tuple


PIPELINE_STEPS: Tuple[Tuple[str, str, str], ...] = (
    ("01", "01_qpcr_stats_and_roc.py", "80-sample qRT-PCR statistics, raw Ct audit, partial Spearman & Harrell bootstrap ROC"),
    ("02", "02_hpa_immune_deconvolution.py", "HPA v23.0 blood immune-cell expression mapping (18 sorted subsets + total PBMC)"),
    ("03", "03_geo_gse65391_analysis.py", "GEO GSE65391 (GPL10558) LN vs. Non-renal SLE + subject deduplication sensitivity"),
    ("04", "04_geo_gse232381_rnaseq.py", "GEO GSE232381 (GPL24676) PBMC bulk RNA-seq target extraction & EBSeq PPEE/PPDE audit"),
    ("05", "05_geo_gse234249_gse102547.py", "GEO GSE234249 (whole blood, n=3 vs 3) & GSE102547 (plasma probe coverage audit)"),
    ("06", "06_verify_manuscript_numbers.py", "Automated verification of outputs against manuscript benchmark numbers"),
)


def parse_args(argv: Optional[Iterable[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Sequentially execute LN Wnt/beta-catenin lncRNA analysis scripts 01-06."
    )
    parser.add_argument("--only", nargs="+", metavar="STEP", help="Run only specified step IDs (e.g., 01 02 06)")
    parser.add_argument("--skip", nargs="+", metavar="STEP", help="Skip specified step IDs (e.g., 03 04)")
    parser.add_argument("--continue-on-error", action="store_true", help="Continue remaining steps even if a step fails")
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing them")
    parser.add_argument("--results-dir", type=Path, default=None, help="Optional --results-dir forwarded to step 06")
    parser.add_argument("--tol", type=float, default=None, help="Optional --tol forwarded to step 06")
    return parser.parse_args(argv)


def normalize_step_id(raw: str) -> str:
    raw = raw.strip()
    return raw.zfill(2) if raw.isdigit() else raw


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = parse_args(argv)
    repo_root = Path(__file__).resolve().parent

    only_set = {normalize_step_id(s) for s in args.only} if args.only else None
    skip_set = {normalize_step_id(s) for s in args.skip} if args.skip else set()

    selected = [
        step for step in PIPELINE_STEPS
        if (only_set is None or step[0] in only_set) and step[0] not in skip_set
    ]

    if not selected:
        print("No pipeline steps matched the requested --only / --skip filters.")
        return 1

    env = os.environ.copy()
    env["PYTHONUTF8"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"

    print("=" * 78)
    print(f"LN Wnt/beta-catenin lncRNA Reproducible Pipeline | Python: {sys.executable}")
    print(f"Repository root: {repo_root}")
    print(f"Selected steps : {', '.join(s[0] for s in selected)}")
    print("=" * 78)

    results: List[Tuple[str, str, str, float]] = []
    pipeline_start = time.perf_counter()

    try:
        for step_id, filename, description in selected:
            script_path = repo_root / filename
            cmd = [sys.executable, str(script_path)]

            if step_id == "06":
                if args.results_dir is not None:
                    cmd.extend(["--results-dir", str(args.results_dir)])
                if args.tol is not None:
                    cmd.extend(["--tol", str(args.tol)])

            print(f"\n[{step_id}/06] {filename}")
            print(f"        {description}")
            print(f"        CMD: {' '.join(cmd)}")

            if not script_path.is_file():
                print(f"        [FAIL] Missing script file: {script_path}")
                results.append((step_id, filename, "MISSING", 0.0))
                if not args.continue_on_error:
                    break
                continue

            if args.dry_run:
                results.append((step_id, filename, "DRY-RUN", 0.0))
                continue

            t0 = time.perf_counter()
            proc = subprocess.run(cmd, cwd=str(repo_root), env=env, check=False)
            elapsed = time.perf_counter() - t0

            if proc.returncode == 0:
                print(f"        [PASS] Completed in {elapsed:.2f}s (exit code 0)")
                results.append((step_id, filename, "PASS", elapsed))
            else:
                print(f"        [FAIL] Exited with code {proc.returncode} after {elapsed:.2f}s")
                results.append((step_id, filename, f"FAIL({proc.returncode})", elapsed))
                if not args.continue_on_error:
                    print("\nStopping pipeline on first error. Use --continue-on-error to run remaining steps.")
                    break
    except KeyboardInterrupt:
        print("\nPipeline interrupted by user (KeyboardInterrupt).")
        return 130

    total_elapsed = time.perf_counter() - pipeline_start
    print("\n" + "=" * 78)
    print(f"{'STEP':<6} {'SCRIPT':<36} {'STATUS':<12} {'TIME (s)':>10}")
    print("-" * 78)
    for step_id, filename, status, elapsed in results:
        print(f"{step_id:<6} {filename:<36} {status:<12} {elapsed:>10.2f}")
    print("-" * 78)
    print(f"Total runtime: {total_elapsed:.2f}s")
    print("=" * 78)

    failed = any(status not in {"PASS", "DRY-RUN"} for _, _, status, _ in results)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())