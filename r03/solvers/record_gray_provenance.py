#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from r02.solvers.run_gray_bridge import TARGETS, build_gray_bridge_params, write_param_file


def run_bench_for(tag: str, num_blocks: int = 50) -> dict:
    bin_path = ROOT / "r03" / "solvers" / "gray_bench_compare"
    if not bin_path.is_file():
        build = subprocess.run(
            [
                "cc", "-O2", "-std=c99", "-Wall", "-Wextra",
                "r03/solvers/gray_bench_compare.c",
                "-o", "r03/solvers/gray_bench_compare",
            ],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
            timeout=90,
        )
        if build.returncode != 0:
            raise RuntimeError(f"gray_bench_compare build failed: {(build.stderr or build.stdout).strip()}")
    prm = build_gray_bridge_params(*TARGETS[tag])
    param_path = ROOT / "r03" / "solvers" / f"_tmp_bench_{tag}.txt"
    try:
        write_param_file(param_path, prm)
        cmd = [
            str(bin_path),
            "--param",
            str(param_path),
            "--start-block",
            "0",
            "--bench-compare",
            str(num_blocks),
        ]
        proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"gray_bench_compare failed for {tag}: {(proc.stderr or proc.stdout).strip()}")
        for line in proc.stdout.splitlines():
            s = line.strip()
            if s.startswith("BENCH "):
                data = json.loads(s[6:].strip())
                assert data.get("hits_match") is True and data.get("blocks") == num_blocks
                return data
        raise RuntimeError(f"Missing BENCH line for {tag}: {proc.stdout.strip()}")
    finally:
        param_path.unlink(missing_ok=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Record or verify Gray 4-mul provenance telemetry.")
    parser.add_argument("--verify-only", action="store_true", help="Verify live bench + pinned JSON without mutating JSON.")
    args = parser.parse_args(argv)

    bench_289_cauchy = run_bench_for("289_cauchy", 50)
    bench_289_plonky3 = run_bench_for("289_plonky3", 50)
    for b in (bench_289_cauchy, bench_289_plonky3):
        assert b.get("hits_match") is True and b.get("blocks") == 50 and b.get("candidates") == 3276800
        assert float(b.get("speedup_ratio", 0.0)) >= 5.0

    gray_json = json.loads((ROOT / "r02" / "witnesses" / "collisions_rf2_gray.json").read_text(encoding="utf-8"))
    witness_rates = {
        rec["target"]: {
            "r_f": rec["r_f"],
            "r_p": rec["r_p"],
            "out_len": rec["out_len"],
            "mds_type": rec["mds_type"],
            "block": rec["block"],
            "tested": rec["tested"],
            "c_elapsed_s": rec["c_elapsed_s"],
            "rate_mcps": rec["rate_mcps"],
            "passed": rec["passed"],
        }
        for rec in gray_json["records"]
    }
    assert len(witness_rates) == 4 and all(w["passed"] is True for w in witness_rates.values())

    out_path = ROOT / "r03" / "results" / "gray_benchmark_provenance.json"
    if args.verify_only:
        pinned = json.loads(out_path.read_text(encoding="utf-8"))
        assert pinned.get("all_passed") is True
        assert pinned.get("witness_search_rates") == witness_rates
        pinned_bench = pinned.get("paired_benchmark", {})
        for tag in ("289_cauchy", "289_plonky3"):
            rec = pinned_bench[tag]
            assert rec.get("hits_match") is True and rec.get("blocks") == 50 and rec.get("candidates") == 3276800
            assert float(rec.get("speedup_ratio", 0.0)) >= 5.0
        print(json.dumps({
            "all_passed": True,
            "mode": "verify-only",
            "live_speedups": {
                "289_cauchy": bench_289_cauchy["speedup_ratio"],
                "289_plonky3": bench_289_plonky3["speedup_ratio"],
            },
            "pinned_speedups": {
                "289_cauchy": pinned_bench["289_cauchy"]["speedup_ratio"],
                "289_plonky3": pinned_bench["289_plonky3"]["speedup_ratio"],
            },
        }))
        return 0

    out = {
        "all_passed": True,
        "paired_benchmark": {
            "289_cauchy": bench_289_cauchy,
            "289_plonky3": bench_289_plonky3,
        },
        "witness_search_rates": witness_rates,
        "historical_r02_baseline_notes": {
            "pre_cubic_39mul_calibration_mcps_task463": 0.69,
            "cubic_4mul_calibration_mcps_298_cauchy_task500": 19.88,
            "source_files": ["r02/solvers/gray_bridge_solver.c", "r02/witnesses/collisions_rf2_gray.json"],
        },
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "all_passed": True,
        "cauchy_speedup": bench_289_cauchy["speedup_ratio"],
        "plonky3_speedup": bench_289_plonky3["speedup_ratio"],
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
