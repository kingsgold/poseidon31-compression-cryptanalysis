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
        raw_bytes = tex_text.encode("utf-8")
        assert all(b < 128 for b in raw_bytes), "eprint_paper_r03.tex must be pure ASCII"
        assert not re.search(r"`[A-Za-z0-9_./*\\-]{2,}`", tex_text), "Markdown code backticks in .tex"
        assert not re.search(r"\b(TODO|FIXME|XXX|TBD)\b", tex_text), "Unresolved placeholder in .tex"

        # Strip comments and mask verbatim blocks
        masked_lines: list[str] = []
        in_verb = False
        for line in tex_text.splitlines():
            if in_verb:
                if r"\end{verbatim}" in line:
                    in_verb = False
                masked_lines.append("")
                continue
            if r"\begin{verbatim}" in line:
                in_verb = True
                masked_lines.append("")
                continue
            out_chars: list[str] = []
            i = 0
            while i < len(line):
                if line[i] == "\\" and i + 1 < len(line):
                    out_chars.append(line[i : i + 2])
                    i += 2
                    continue
                if line[i] == "%":
                    break
                out_chars.append(line[i])
                i += 1
            masked_lines.append("".join(out_chars))
        clean = "\n".join(masked_lines)

        def _extract_braced(s: str, start: int) -> tuple[str, int] | None:
            if start >= len(s) or s[start] != "{":
                return None
            depth = 0
            j = start
            while j < len(s):
                if s[j] == "\\" and j + 1 < len(s):
                    j += 2
                    continue
                if s[j] == "{":
                    depth += 1
                elif s[j] == "}":
                    depth -= 1
                    if depth == 0:
                        return s[start + 1 : j], j + 1
                j += 1
            return None

        def _count_cols(spec: str) -> int:
            s = spec
            while "@{" in s:
                idx = s.index("@{")
                res = _extract_braced(s, idx + 1)
                if res is None:
                    break
                s = s[:idx] + s[res[1] :]
            s = re.sub(r"\*\{(\d+)\}\{([^}]*)\}", lambda m: int(m.group(1)) * m.group(2), s)
            s = re.sub(r"([pmb])\{[^}]*\}", r"\1", s)
            return sum(1 for ch in s if ch in ("l", "c", "r", "p", "m", "b", "X"))

        # Brace balance (respecting escaped \{ and \})
        bal = 0
        for line in masked_lines:
            i = 0
            while i < len(line):
                if line[i] == "\\" and i + 1 < len(line):
                    i += 2
                    continue
                if line[i] == "{":
                    bal += 1
                elif line[i] == "}":
                    bal -= 1
                    assert bal >= 0, "Negative brace balance in .tex"
                i += 1
        assert bal == 0, f"Unbalanced braces in .tex: {bal}"

        math_envs = {
            "equation", "equation*", "align", "align*", "gather", "gather*",
            "multline", "multline*", "pmatrix", "bmatrix", "vmatrix", "cases", "array",
        }
        exempt_re = re.compile(r"\\(?:label|ref|eqref|cite|bibitem|url|href)\{[^}]*\}")
        env_stack: list[str] = []
        in_inline = False
        in_bracket = False
        in_paren = False
        for lineno, line in enumerate(masked_lines, 1):
            is_cmd_def = line.lstrip().startswith((r"\newcommand{", r"\DeclareRobustCommand{"))
            scan = exempt_re.sub(" ", line)
            i = 0
            while i < len(scan):
                if scan.startswith(r"\begin{", i):
                    rb = _extract_braced(scan, i + 6)
                    if rb is not None:
                        env_stack.append(rb[0])
                        i = rb[1]
                        continue
                if scan.startswith(r"\end{", i):
                    re_e = _extract_braced(scan, i + 4)
                    if re_e is not None:
                        assert env_stack and env_stack.pop() == re_e[0], f"Line {lineno}: env mismatch {re_e[0]}"
                        i = re_e[1]
                        continue
                ch = scan[i]
                if ch == "\\" and i + 1 < len(scan):
                    nxt = scan[i + 1]
                    if nxt == "[":
                        assert not in_bracket, f"Line {lineno}: nested '\\['"
                        in_bracket = True
                    elif nxt == "]":
                        assert in_bracket, f"Line {lineno}: unmatched '\\]'"
                        in_bracket = False
                    elif nxt == "(":
                        assert not in_paren, f"Line {lineno}: nested '\\('"
                        in_paren = True
                    elif nxt == ")":
                        assert in_paren, f"Line {lineno}: unmatched '\\)'"
                        in_paren = False
                    i += 2
                    continue
                if ch == "$":
                    assert not (i + 1 < len(scan) and scan[i + 1] == "$"), f"Line {lineno}: avoid raw '$$'"
                    in_inline = not in_inline
                elif ch in ("_", "^") and not is_cmd_def:
                    in_math = in_inline or in_bracket or in_paren or any(e in math_envs for e in env_stack)
                    assert in_math, f"Line {lineno}: unescaped '{ch}' outside math mode"
                i += 1
        assert not env_stack, f"Unclosed environments: {env_stack}"
        assert not in_inline and not in_bracket and not in_paren, "Unclosed math delimiter"

        # Check all tabular blocks for exact column counts
        scan_clean = exempt_re.sub(" ", clean)
        pos = 0
        tab_count = 0
        while True:
            idx_b = scan_clean.find(r"\begin{tabular}", pos)
            if idx_b < 0:
                break
            res_spec = _extract_braced(scan_clean, idx_b + len(r"\begin{tabular}"))
            assert res_spec is not None, "tabular missing colspec"
            ncols = _count_cols(res_spec[0])
            idx_e = scan_clean.find(r"\end{tabular}", res_spec[1])
            assert idx_e > res_spec[1], "unclosed tabular"
            body = scan_clean[res_spec[1] : idx_e]
            pos = idx_e + len(r"\end{tabular}")
            tab_count += 1
            row_chars: list[str] = []
            amps = 0
            nested = 0
            k = 0
            rows: list[tuple[str, int]] = []
            while k < len(body):
                if body.startswith(r"\begin{", k):
                    rb = _extract_braced(body, k + 6)
                    if rb is not None:
                        nested += 1
                        row_chars.append(body[k : rb[1]])
                        k = rb[1]
                        continue
                if body.startswith(r"\end{", k):
                    re_e = _extract_braced(body, k + 4)
                    if re_e is not None:
                        nested = max(0, nested - 1)
                        row_chars.append(body[k : re_e[1]])
                        k = re_e[1]
                        continue
                if body[k] == "\\" and k + 1 < len(body):
                    if body[k + 1] == "\\" and nested == 0:
                        rows.append(("".join(row_chars), amps))
                        row_chars = []
                        amps = 0
                        k += 2
                        if k < len(body) and body[k] == "[":
                            eb = body.find("]", k)
                            if eb != -1:
                                k = eb + 1
                        continue
                    row_chars.append(body[k : k + 2])
                    k += 2
                    continue
                if body[k] == "&" and nested == 0:
                    amps += 1
                row_chars.append(body[k])
                k += 1
            for r_txt, r_amps in rows:
                stripped = re.sub(r"\\(?:toprule|midrule|bottomrule|hline)|\\cline\{[^}]*\}", "", r_txt).strip()
                if stripped:
                    assert r_amps == ncols - 1, f"Tabular #{tab_count} row has {r_amps + 1} cols, expected {ncols}: {stripped[:60]}"
        assert tab_count >= 1, "No tabular blocks found"

        # Labels, refs, bibitems, cites
        labels = re.findall(r"\\label\{([^}]+)\}", clean)
        assert len(labels) == len(set(labels)), "Duplicate \\label"
        refs = re.findall(r"\\(?:eq)?ref\{([^}]+)\}", clean)
        assert set(refs) <= set(labels), f"Undefined refs: {sorted(set(refs) - set(labels))}"
        bibs = re.findall(r"\\bibitem\{([^}]+)\}", clean)
        assert len(bibs) == len(set(bibs)), "Duplicate \\bibitem"
        cites: set[str] = set()
        for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", clean):
            for key in m.group(1).split(","):
                cites.add(key.strip())
        assert cites <= set(bibs), f"Undefined cites: {sorted(cites - set(bibs))}"
        assert set(bibs) <= cites, f"Uncited bibitems: {sorted(set(bibs) - cites)}"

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
