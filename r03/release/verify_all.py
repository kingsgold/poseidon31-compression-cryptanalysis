#!/usr/bin/env python3
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Callable

REPO_ROOT = Path(__file__).resolve().parents[2]
TWO_MIB = 2 * 1024 * 1024
clean_env = {
    "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
    "PYTHONNOUSERSITE": "1",
}
WITNESS_SPECS = (
    ("r01/witnesses/collisions_rf2.json", 8),
    ("r01/witnesses/collisions_rf4_icml.json", 2),
    ("r01/witnesses/preimage_rf2_krylov.json", 2),
    ("r02/witnesses/collisions_krylov_icml_out2.json", 12),
    ("r02/witnesses/collisions_rf2_gray.json", 4),
    ("r03/witnesses/collisions_krylov_icml_gb_out3.json", 6),
)


def run_guarded(cmd_args: list[str]) -> tuple[int, str, str, float]:
    cmd = [
        str(REPO_ROOT / "tools" / "run_guarded.sh"),
        "--mode", "vmem", "--timeout", "85", "--mem-mb", "512", "--",
        *cmd_args,
    ]
    t0 = time.monotonic()
    proc = subprocess.run(
        cmd,
        cwd=str(REPO_ROOT),
        env=clean_env,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        timeout=90,
    )
    return proc.returncode, proc.stdout, proc.stderr, round(time.monotonic() - t0, 4)


def _parse_json(text: str) -> dict[str, Any]:
    s = text.strip()
    try:
        return json.loads(s)
    except json.JSONDecodeError:
        idx = s.find("{")
        if idx < 0:
            raise
        return json.loads(s[idx:])


def main() -> int:
    checks: dict[str, dict[str, Any]] = {}
    witness_counts: dict[str, int] = {}
    hygiene: dict[str, Any] = {"oversized_files": [], "stray_tmp_files": [], "max_bytes_outside_venv": 0}

    def run_step(name: str, fn: Callable[[], float | None]) -> None:
        t0 = time.monotonic()
        try:
            dt = fn()
            checks[name] = {"passed": True, "elapsed_s": dt if dt is not None else round(time.monotonic() - t0, 4)}
        except Exception as exc:
            checks[name] = {"passed": False, "elapsed_s": round(time.monotonic() - t0, 4), "error": str(exc)}

    def step_py_selftest() -> float:
        rc, out, err, dt = run_guarded([sys.executable, "verifier/verify_poseidon31.py", "--self-test"])
        assert rc == 0 and "SELF-TEST PASSED" in out, f"rc={rc} err={err.strip()}"
        return dt

    def step_py_witnesses() -> float:
        elapsed = 0.0
        for rel_path, expected in WITNESS_SPECS:
            rc, out, err, dt = run_guarded([sys.executable, "verifier/verify_poseidon31.py", "--verify-witness", rel_path])
            assert rc == 0, f"{rel_path} rc={rc} err={err.strip()}"
            payload = _parse_json(out)
            assert payload.get("total") == expected and payload.get("all_passed") is True, f"{rel_path}: {payload}"
            witness_counts[rel_path] = int(payload["total"])
            elapsed += dt
        assert sum(witness_counts.values()) == 34
        return round(elapsed, 4)

    def step_c99_indep() -> float:
        bin_path = REPO_ROOT / "r03/release/indep_verify_c99"
        if not bin_path.is_file():
            build = subprocess.run(
                [
                    "cc", "-O2", "-std=c99", "-Wall", "-Wextra",
                    "r03/release/indep_verify_c99.c",
                    "-o", "r03/release/indep_verify_c99",
                ],
                cwd=str(REPO_ROOT),
                env=clean_env,
                stdin=subprocess.DEVNULL,
                capture_output=True,
                text=True,
                timeout=90,
            )
            assert build.returncode == 0, f"c99 build failed rc={build.returncode} err={build.stderr.strip()}"
        rc, out, err, dt = run_guarded([
            "./r03/release/indep_verify_c99",
            "--self-test",
            "--vectors", "r03/release/official_plonky3_vec.txt",
            "--verify-manifest", "r03/release/all_witnesses_34.txt",
        ])
        assert rc == 0, f"rc={rc} err={err.strip()}"
        payload = _parse_json(out)
        assert (
            payload.get("all_passed") is True
            and payload.get("self_test") is True
            and payload.get("positive_passed") == 34
            and payload.get("negative_rejected") == 34
            and payload.get("total") == 34
        ), f"c99 mismatch: {payload}"
        return dt

    def step_f5_koszul() -> float:
        rc, out, err, dt = run_guarded([sys.executable, "r03/solvers/f5_koszul_probe.py"])
        assert rc == 0 and _parse_json(out).get("all_passed") is True, f"rc={rc} err={err.strip()}"
        return dt

    def step_dz8_rp9() -> float:
        rc, out, err, dt = run_guarded([sys.executable, "r03/solvers/dz8_and_rp9_probe.py"])
        assert rc == 0 and _parse_json(out).get("all_passed") is True, f"rc={rc} err={err.strip()}"
        return dt

    def step_gray_provenance() -> float:
        rc, out, err, dt = run_guarded([sys.executable, "r03/solvers/record_gray_provenance.py", "--verify-only"])
        assert rc == 0 and _parse_json(out).get("all_passed") is True, f"rc={rc} err={err.strip()}"
        return dt

    def step_krylov_core() -> float:
        rc, out, err, dt = run_guarded([sys.executable, "r02/solvers/krylov_icml_core.py"])
        assert rc == 0 and _parse_json(out).get("all_passed") is True, f"rc={rc} err={err.strip()}"
        return dt

    def _check_latex_hygiene(tex_text: str) -> None:
        assert "`" not in tex_text, "eprint_paper_r03.tex contains raw backtick"
        assert "\u2013" not in tex_text and "\u2014" not in tex_text, "eprint_paper_r03.tex contains Unicode dash"
        stack: list[str] = []
        for tok in re.finditer(r"\\(begin|end)\{([^}]+)\}", tex_text):
            if tok.group(1) == "begin":
                stack.append(tok.group(2))
            else:
                assert stack and stack.pop() == tok.group(2), f"LaTeX env mismatch: {tok.group(0)}"
        assert not stack, f"Unclosed LaTeX environments: {stack}"
        math_stripped = re.sub(r"\\\[.*?\\\]", " MATH ", tex_text, flags=re.S)
        math_stripped = re.sub(r"\$.*?\$", " MATH ", math_stripped, flags=re.S)
        assert "_" not in math_stripped.replace(r"\_", ""), "Unescaped underscore outside math mode in .tex"
        bal = 0
        for ch in tex_text.replace(r"\{", "").replace(r"\}", ""):
            if ch == "{":
                bal += 1
            elif ch == "}":
                bal -= 1
            assert bal >= 0, "Negative brace balance in .tex"
        assert bal == 0, f"Unbalanced braces in .tex: {bal}"
        m = re.search(r"\\begin\{tabular\}\{([^}]+)\}(.*?)\\end\{tabular\}", tex_text, flags=re.S)
        assert m is not None and m.group(1) == "lrrrrrrrr", f"Unexpected tabular colspec: {m.group(1) if m else None}"
        ncols = len(m.group(1))
        for row in m.group(2).splitlines():
            s = row.strip()
            if s and not s.startswith("\\") and "&" in s:
                assert s.count("&") == ncols - 1, f"Bad column count in tabular row: {s}"

    def step_schemas_and_release() -> None:
        loaded: dict[str, dict[str, Any]] = {}
        for rel in (
            "r03/results/f5_koszul_and_dz8_probe.json",
            "r03/results/gray_benchmark_provenance.json",
            "r02/results/krylov_icml_metrics.json",
        ):
            data = json.loads((REPO_ROOT / rel).read_text(encoding="utf-8"))
            assert data.get("all_passed") is True, f"{rel} not all_passed"
            loaded[rel] = data
        for rel in (
            "r03/release/eprint_paper_r03.md",
            "r03/release/eprint_paper_r03.tex",
            "r03/release/README.md",
            "r03/release/indep_verify_c99.c",
            "r03/release/all_witnesses_34.txt",
            "r03/release/official_plonky3_vec.txt",
        ):
            fp = REPO_ROOT / rel
            assert fp.is_file() and fp.stat().st_size > 100, f"missing/empty {rel}"

        md_text = (REPO_ROOT / "r03/release/eprint_paper_r03.md").read_text(encoding="utf-8")
        tex_text = (REPO_ROOT / "r03/release/eprint_paper_r03.tex").read_text(encoding="utf-8")
        readme_text = (REPO_ROOT / "r03/release/README.md").read_text(encoding="utf-8")
        _check_latex_hygiene(tex_text)

        pb = loaded["r03/results/gray_benchmark_provenance.json"]["paired_benchmark"]
        c_spd = f"{pb['289_cauchy']['speedup_ratio']:.3f}"
        p_spd = f"{pb['289_plonky3']['speedup_ratio']:.3f}"
        for name, txt in (("eprint_paper_r03.md", md_text), ("eprint_paper_r03.tex", tex_text), ("README.md", readme_text)):
            assert c_spd in txt and p_spd in txt, f"{name} missing pinned Gray speedups {c_spd}/{p_spd}"
        assert "file:///" not in readme_text, "README.md contains non-portable file:/// path"

        rp9 = loaded["r03/results/f5_koszul_and_dz8_probe.json"]["dz8_and_rp9"]["cauchy"]["rp9_frontier"]
        req_rp9 = (
            f"{rp9['outer_slices_log2']:.2f}",
            f"{rp9['frontier_asym_291_ell9_f4_237']:.2f}",
            f"{rp9['frontier_sym_49_ell9_f4_237']:.2f}",
        )
        for val_str in req_rp9:
            assert val_str in md_text and val_str in tex_text, f"Missing pinned R_P=9 number {val_str} in manuscript"

    def step_hygiene() -> None:
        max_bytes = 0
        for dirpath, dirnames, filenames in os.walk(REPO_ROOT):
            dirnames[:] = sorted(d for d in dirnames if d not in {".venv", ".git"})
            for fname in sorted(filenames):
                fpath = Path(dirpath) / fname
                rel = fpath.relative_to(REPO_ROOT).as_posix()
                if fname.startswith("_tmp_params_") or fname.startswith("_tmp_bench_"):
                    hygiene["stray_tmp_files"].append(rel)
                if not fpath.is_symlink() and fpath.is_file():
                    sz = fpath.stat().st_size
                    max_bytes = max(max_bytes, sz)
                    if sz > TWO_MIB:
                        hygiene["oversized_files"].append({"path": rel, "bytes": sz})
        hygiene["max_bytes_outside_venv"] = max_bytes
        assert not hygiene["oversized_files"] and not hygiene["stray_tmp_files"]

    for name, fn in (
        ("py_self_test", step_py_selftest),
        ("py_witnesses_34", step_py_witnesses),
        ("c99_indep_34_pos_neg", step_c99_indep),
        ("cold_f5_koszul_probe", step_f5_koszul),
        ("cold_dz8_and_rp9_probe", step_dz8_rp9),
        ("cold_gray_provenance", step_gray_provenance),
        ("cold_krylov_icml_core", step_krylov_core),
        ("release_schemas_and_files", step_schemas_and_release),
        ("hygiene_2mib", step_hygiene),
    ):
        run_step(name, fn)

    total_witnesses = sum(witness_counts.values())
    all_passed = all(c["passed"] for c in checks.values()) and total_witnesses == 34
    report = {
        "all_passed": all_passed,
        "total_witnesses": total_witnesses,
        "witness_counts": witness_counts,
        "checks": checks,
        "hygiene": hygiene,
    }
    out_path = REPO_ROOT / "r03/lead_audit/cleanroom_replay_r03.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "all_passed": all_passed,
        "total_witnesses": total_witnesses,
        "checks_passed": sum(1 for c in checks.values() if c["passed"]),
        "checks_total": len(checks),
        "max_bytes": hygiene["max_bytes_outside_venv"],
    }))
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
