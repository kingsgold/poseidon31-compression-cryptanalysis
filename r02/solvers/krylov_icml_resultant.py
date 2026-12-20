#!/usr/bin/env python3
from __future__ import annotations

import argparse
import inspect
import json
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from r02.solvers.krylov_icml_core import build_krylov_icml
from verifier.ref_mds_matrix import _poly_divmod, _poly_gcd, _poly_trim, _roots_over_gfp
from verifier.verify_poseidon31 import KOALABEAR_P, verify_compression_collision

FAST_TARGETS = [(2, 6, 1), (2, 7, 1), (2, 8, 1), (2, 6, 2), (2, 7, 2)]
SYM48_TARGETS = [(2, 8, 2)]
ALL_TARGETS = FAST_TARGETS + SYM48_TARGETS


def interp_consecutive_newton(start: int, ys: list[int], p: int) -> list[int]:
    n = len(ys)
    if n == 0:
        return []
    diff = [y % p for y in ys]
    if n == 1:
        return diff
    inv = [0] + [pow(j, -1, p) for j in range(1, n)]
    for j in range(1, n):
        inv_j = inv[j]
        for k in range(n - 1, j - 1, -1):
            diff[k] = (diff[k] - diff[k - 1]) * inv_j % p
    s = start % p
    coeffs = [0] * n
    coeffs[0] = diff[n - 1]
    for j in range(n - 2, -1, -1):
        xj = (s + j) % p
        for i in range(n - 1 - j, 0, -1):
            coeffs[i] = (coeffs[i - 1] - xj * coeffs[i]) % p
        coeffs[0] = (diff[j] - xj * coeffs[0]) % p
    return coeffs


def poly_eval(coeffs: list[int], x: int, p: int) -> int:
    x %= p
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % p
    return acc


def poly_resultant(f: list[int], g: list[int], p: int) -> int:
    f = _poly_trim([c % p for c in f])
    g = _poly_trim([c % p for c in g])
    if not f or not g or f == [0] or g == [0]:
        return 0
    df, dg = len(f) - 1, len(g) - 1
    if df == 0 and dg == 0:
        return 1
    if df == 0:
        return pow(f[0], dg, p)
    if dg == 0:
        return pow(g[0], df, p)
    _, r = _poly_divmod(f, g, p)
    r = _poly_trim(r)
    if not r or r == [0]:
        return 0
    dr = len(r) - 1
    sign = p - 1 if ((df * dg) & 1) else 1
    factor = sign * pow(g[-1], df - dr, p) % p
    return factor * poly_resultant(g, r, p) % p


def _make_krylov(mds_type: str, r_f0: int, r_p: int, r_f1: int, seed: int) -> dict:
    kw = {"mds_type": mds_type, "mds": mds_type, "r_f0": r_f0, "r_p": r_p, "r_f1": r_f1, "r_f": r_f0 + r_f1, "out_len": 2}
    req = {"p": KOALABEAR_P, "seed": seed}
    call_kw = {}
    for k, param in inspect.signature(build_krylov_icml).parameters.items():
        if k in kw:
            call_kw[k] = kw[k]
        elif k in req and param.default is inspect.Parameter.empty:
            call_kw[k] = req[k]
    return build_krylov_icml(**call_kw)


def solve_target(mds_type: str, r_f0: int, r_p: int, r_f1: int, rng: random.Random, seed: int, max_trials: int = 32) -> dict | None:
    p = KOALABEAR_P
    kr = _make_krylov(mds_type, r_f0, r_p, r_f1, seed)
    eval_f_tilde, recover_wl, eval_u_pair = kr["eval_f_tilde"], kr["recover_wl"], kr["eval_u_pair"]
    idx_elim, idx_keep = 7, 6
    n_u = len(kr["weights"]) if "weights" in kr else kr.get("n_u", 8)
    d_eq = kr.get("d_eq", 6 if r_f1 == 1 else 24)
    w_keep = 1 if idx_keep < r_p else 3
    w_elim = 1 if idx_elim < r_p else 3
    d_keep, d_elim = d_eq // w_keep, d_eq // w_elim
    deg_res = (d_eq * d_eq) // (w_keep * w_elim)
    n_pts = deg_res + 3
    t0 = time.perf_counter()

    for trial in range(1, max_trials + 1):
        u_base = [rng.randrange(1, p) for _ in range(n_u)]
        u = list(u_base)
        rows0, rows1 = [], []
        for x_grid in range(d_elim + 1):
            u[idx_elim] = x_grid
            ys0, ys1 = [], []
            for y_grid in range(d_keep + 1):
                u[idx_keep] = y_grid
                ft, _ = eval_f_tilde(u)
                ys0.append(ft[0])
                ys1.append(ft[1])
            rows0.append(interp_consecutive_newton(0, ys0, p))
            rows1.append(interp_consecutive_newton(0, ys1, p))

        cols0 = [interp_consecutive_newton(0, [rows0[a][b] for a in range(d_elim + 1)], p) for b in range(d_keep + 1)]
        cols1 = [interp_consecutive_newton(0, [rows1[a][b] for a in range(d_elim + 1)], p) for b in range(d_keep + 1)]
        C0 = [[cols0[b][a] for b in range(d_keep + 1)] for a in range(d_elim + 1)]
        C1 = [[cols1[b][a] for b in range(d_keep + 1)] for a in range(d_elim + 1)]
        while C0 and not any(C0[-1]):
            C0.pop()
        while C1 and not any(C1[-1]):
            C1.pop()
        if len(C0) <= 1 or len(C1) <= 1:
            continue

        start = 0
        while any(poly_eval(C0[-1], t, p) == 0 or poly_eval(C1[-1], t, p) == 0 for t in range(start, start + n_pts)):
            start += n_pts + 17

        res_vals = []
        for k in range(n_pts):
            t = (start + k) % p
            f_t = [poly_eval(row, t, p) for row in C0]
            g_t = [poly_eval(row, t, p) for row in C1]
            assert f_t[-1] != 0 and g_t[-1] != 0
            res_vals.append(poly_resultant(f_t, g_t, p))

        R = interp_consecutive_newton(start, res_vals, p)
        if len(R) >= deg_res + 3:
            assert R[-1] % p == 0 and R[-2] % p == 0
        R_trim = _poly_trim(R)
        if not R_trim or len(R_trim) <= 1:
            continue

        for y_val in _roots_over_gfp(R_trim, p):
            y_val %= p
            f_y = _poly_trim([poly_eval(row, y_val, p) for row in C0])
            g_y = _poly_trim([poly_eval(row, y_val, p) for row in C1])
            if not f_y and not g_y:
                continue
            G = _poly_trim(_poly_gcd(f_y, g_y, p) if (f_y and g_y) else (f_y or g_y))
            if len(G) <= 1:
                continue
            for x_val in _roots_over_gfp(G, p):
                u_sol = list(u_base)
                u_sol[idx_keep] = y_val
                u_sol[idx_elim] = x_val % p
                _, lam3, _ = recover_wl(u_sol)
                if not lam3 or lam3 % p == 0:
                    continue
                x_in, y_in = eval_u_pair(u_sol)
                if x_in is None or y_in is None:
                    continue
                x_list, y_list = [int(v) for v in x_in], [int(v) for v in y_in]
                if x_list == y_list:
                    continue
                res = verify_compression_collision(
                    x_list, y_list, r_f=r_f0 + r_f1, r_p=r_p, out_len=2, mds_type=mds_type, r_f0=r_f0, r_f1=r_f1
                )
                if res.get("passed"):
                    raw_digest = res["hx"]
                    digest = [int(v) for v in raw_digest]
                    return {
                        "type": "compression_collision",
                        "mds_type": mds_type,
                        "r_f": r_f0 + r_f1,
                        "r_f0": r_f0,
                        "r_f1": r_f1,
                        "r_p": r_p,
                        "out_len": 2,
                        "trials": trial,
                        "elapsed_s": round(time.perf_counter() - t0, 6),
                        "x": x_list,
                        "y": y_list,
                        "hx": digest,
                    }
    return None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mds", choices=["cauchy", "plonky3", "both"], default="both")
    parser.add_argument("--targets", choices=["fast", "sym48", "all"], default="all")
    parser.add_argument("--out", default="r02/witnesses/collisions_krylov_icml_out2.json")
    parser.add_argument("--append", action="store_true")
    parser.add_argument("--seed", type=int, default=20260202)
    args = parser.parse_args()

    mds_list = ["cauchy", "plonky3"] if args.mds == "both" else [args.mds]
    targets = FAST_TARGETS if args.targets == "fast" else (SYM48_TARGETS if args.targets == "sym48" else ALL_TARGETS)
    rng = random.Random(args.seed)

    new_witnesses: list[dict] = []
    all_ok = True
    for mds_type in mds_list:
        for r_f0, r_p, r_f1 in targets:
            t_start = time.perf_counter()
            w = solve_target(mds_type, r_f0, r_p, r_f1, rng, args.seed)
            dt = time.perf_counter() - t_start
            if w is not None:
                new_witnesses.append(w)
                print(f"[OK] mds={mds_type:7s} (r_f0={r_f0}, r_p={r_p}, r_f1={r_f1}) trials={w['trials']} time={dt:.3f}s", flush=True)
            else:
                all_ok = False
                print(f"[FAIL] mds={mds_type:7s} (r_f0={r_f0}, r_p={r_p}, r_f1={r_f1}) time={dt:.3f}s", flush=True)

    out_path = Path(args.out)
    wkey = lambda item: (item["mds_type"], item["r_f0"], item["r_p"], item["r_f1"], item["out_len"])
    if args.append and out_path.exists():
        existing = json.loads(out_path.read_text(encoding="utf-8")).get("records", [])
        new_keys = {wkey(item) for item in new_witnesses}
        deduped: dict[tuple, dict] = {}
        for item in existing:
            k = wkey(item)
            if k not in new_keys:
                deduped[k] = item
        records = list(deduped.values()) + new_witnesses
    else:
        records = new_witnesses

    out_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {"suite": "krylov_icml_out2", "all_passed": all_ok, "count": len(records), "records": records}
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    if not all_ok:
        assert all_ok, "One or more Krylov ICML resultant targets failed"
        sys.exit(1)


if __name__ == "__main__":
    main()
