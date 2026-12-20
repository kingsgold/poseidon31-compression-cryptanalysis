#!/usr/bin/env python3
from __future__ import annotations

import argparse
import itertools
import json
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from r02.solvers.krylov_icml_core import build_krylov_icml
from r02.solvers.macaulay_dsol_probe import _mono1d, _poly_rem
from r03.solvers.f5_koszul_probe import gb_wgrevlex_full
from verifier.ref_mds_matrix import _poly_trim, _roots_over_gfp
from verifier.verify_poseidon31 import KOALABEAR_P, verify_compression_collision

FAST_TARGETS = [(2, 6, 1), (2, 7, 1)]
RP8_TARGETS = [(2, 8, 1)]
ALL_TARGETS = FAST_TARGETS + RP8_TARGETS


def fast_nullspace(rows: list[list[int]], ncols: int, p: int) -> list[list[int]]:
    mat = [[v % p for v in row] for row in rows]
    nrows = len(mat)
    piv_cols: list[int] = []
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        piv = -1
        for i in range(r, nrows):
            if mat[i][c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            mat[r], mat[piv] = mat[piv], mat[r]
        inv = pow(mat[r][c], -1, p)
        pr = mat[r]
        if inv != 1:
            for j in range(c, ncols):
                if pr[j]:
                    pr[j] = (pr[j] * inv) % p
        nz = [j for j in range(c + 1, ncols) if pr[j]]
        for i in range(nrows):
            if i == r:
                continue
            ri = mat[i]
            fac = ri[c]
            if fac:
                ri[c] = 0
                for j in nz:
                    ri[j] = (ri[j] - fac * pr[j]) % p
        piv_cols.append(c)
        r += 1
    piv_set = set(piv_cols)
    ns: list[list[int]] = []
    for fc in range(ncols):
        if fc in piv_set:
            continue
        vec = [0] * ncols
        vec[fc] = 1
        for pr_i, pc in enumerate(piv_cols):
            if mat[pr_i][fc]:
                vec[pc] = (p - mat[pr_i][fc]) % p
        ns.append(vec)
    return ns


def extract_3var_polys(kr: dict, u_fixed: list[int], r_p: int) -> list[dict[tuple[int, int, int], int]]:
    var_idx = (5, 6, 7)
    degs = [6 if idx < r_p else 2 for idx in var_idx]
    dims = [d + 1 for d in degs]
    evals = []
    for pt in itertools.product(*(range(n) for n in dims)):
        u = list(u_fixed)
        for a, idx in enumerate(var_idx):
            u[idx] = pt[a]
        ft, _ = kr["eval_f_tilde"](u)
        evals.append(ft[:3])

    polys: list[dict[tuple[int, int, int], int]] = []
    total_pts = dims[0] * dims[1] * dims[2]
    for out_i in range(3):
        arr = [ev[out_i] for ev in evals]
        for axis in range(3):
            n_ax = dims[axis]
            stride = dims[1] * dims[2] if axis == 0 else (dims[2] if axis == 1 else 1)
            outer = total_pts // (n_ax * stride)
            for pre in range(outer):
                for post in range(stride):
                    base = pre * n_ax * stride + post
                    coeffs = _mono1d([arr[base + k * stride] for k in range(n_ax)])
                    for k in range(n_ax):
                        arr[base + k * stride] = coeffs[k]
        polys.append({
            pt: c
            for pt, c in zip(itertools.product(*(range(n) for n in dims)), arr)
            if c
        })
    return polys


def build_basis_and_mt(red_G: list[dict], red_lms: list[tuple[int, ...]], wkey, weights: tuple[int, ...], p: int):
    bounds = [min(lm[k] for lm in red_lms if sum(lm) == lm[k]) for k in range(3)]
    B = [
        e
        for e in itertools.product(*(range(b) for b in bounds))
        if not any(all(e[k] >= lm[k] for k in range(3)) for lm in red_lms)
    ]
    B.sort(key=wkey)
    b_idx = {e: idx for idx, e in enumerate(B)}
    dim = len(B)

    MT = [[0] * dim for _ in range(dim)]
    for j, e in enumerate(B):
        shifted = (e[0], e[1], e[2] + 1)
        row_idx = b_idx.get(shifted)
        if row_idx is not None:
            MT[j][row_idx] = 1
        else:
            rem = _poly_rem({shifted: 1}, red_G, red_lms, wkey, p)
            for me, c in rem.items():
                MT[j][b_idx[me]] = c
    return B, b_idx, MT


def solve_target(mds_type: str, r_p: int, rng: random.Random, max_trials: int) -> dict | None:
    p = KOALABEAR_P
    kr = build_krylov_icml(2, r_p, 1, mds_type=mds_type)
    weights = tuple(1 if idx < r_p else 3 for idx in (5, 6, 7))
    t0 = time.perf_counter()

    for trial in range(1, max_trials + 1):
        u_fixed = [rng.randrange(1, p) for _ in range(8)]
        polys = extract_3var_polys(kr, u_fixed, r_p)
        gb = gb_wgrevlex_full(polys, weights, p)
        red_G, red_lms, wkey = gb["G"], gb["lms"], gb["wkey"]
        B, b_idx, MT = build_basis_and_mt(red_G, red_lms, wkey, weights, p)
        dim = len(B)
        idx_1, idx_5, idx_6, idx_7 = b_idx[(0, 0, 0)], b_idx[(1, 0, 0)], b_idx[(0, 1, 0)], b_idx[(0, 0, 1)]

        v = [rng.randrange(1, p) for _ in range(dim)]
        vs = [v]
        for _ in range(dim):
            v = [sum(MT[r][c] * v[c] for c in range(dim)) % p for r in range(dim)]
            vs.append(v)

        rows_kryl = [[vs[k][r] for k in range(dim + 1)] for r in range(dim)]
        ns_poly = fast_nullspace(rows_kryl, dim + 1, p)
        if not ns_poly:
            continue
        min_poly = _poly_trim(ns_poly[0])
        if len(min_poly) <= 1:
            continue

        for lam in _roots_over_gfp(min_poly, p):
            mat_eig = [[(MT[r][c] - (lam if r == c else 0)) % p for c in range(dim)] for r in range(dim)]
            for w in fast_nullspace(mat_eig, dim, p):
                if w[idx_1] % p == 0:
                    continue
                inv1 = pow(w[idx_1], -1, p)
                u5 = (w[idx_5] * inv1) % p
                u6 = (w[idx_6] * inv1) % p
                u7 = (w[idx_7] * inv1) % p
                u_sol = list(u_fixed)
                u_sol[5], u_sol[6], u_sol[7] = u5, u6, u7
                _, lam3, _ = kr["recover_wl"](u_sol)
                if lam3 % p == 0:
                    continue
                x, y = kr["eval_u_pair"](u_sol)
                if x == y:
                    continue
                res = verify_compression_collision(
                    x, y, r_f=3, r_p=r_p, out_len=3, mds_type=mds_type, r_f0=2, r_f1=1
                )
                if res.get("passed") is True:
                    return {
                        "type": "compression_collision",
                        "mds_type": mds_type,
                        "r_f": 3,
                        "r_f0": 2,
                        "r_p": r_p,
                        "r_f1": 1,
                        "out_len": 3,
                        "weights": list(weights),
                        "max_gb_deg": gb["max_gb_deg"],
                        "max_useful_spoly_deg": gb["max_useful_spoly_deg"],
                        "dim_quotient": dim,
                        "trials": trial,
                        "elapsed_s": round(time.perf_counter() - t0, 6),
                        "x": [int(v) for v in x],
                        "y": [int(v) for v in y],
                        "hx": [int(v) for v in res["hx"]],
                    }
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mds", choices=["cauchy", "plonky3", "both"], default="both")
    ap.add_argument("--targets", choices=["fast", "rp8", "all"], default="all")
    ap.add_argument("--out", default="r03/witnesses/collisions_krylov_icml_gb_out3.json")
    ap.add_argument("--append", action="store_true")
    ap.add_argument("--seed", type=int, default=20260310)
    ap.add_argument("--max-trials", type=int, default=16)
    args = ap.parse_args()

    mds_list = ["cauchy", "plonky3"] if args.mds == "both" else [args.mds]
    targets = FAST_TARGETS if args.targets == "fast" else (RP8_TARGETS if args.targets == "rp8" else ALL_TARGETS)
    rng = random.Random(args.seed)

    new_records: list[dict] = []
    all_ok = True
    for mds_type in mds_list:
        for r_f0, r_p, r_f1 in targets:
            rec = solve_target(mds_type, r_p, rng, args.max_trials)
            if rec is None:
                all_ok = False
                print(f"[FAIL] {mds_type} ({r_f0},{r_p},{r_f1})", flush=True)
            else:
                new_records.append(rec)
                print(
                    f"[OK] {mds_type:7s} ({r_f0},{r_p},{r_f1}) out=3 dim={rec['dim_quotient']} "
                    f"gb_deg={rec['max_gb_deg']} trials={rec['trials']} t={rec['elapsed_s']:.3f}s",
                    flush=True,
                )

    out_path = Path(args.out) if Path(args.out).is_absolute() else ROOT / args.out
    wkey_rec = lambda item: (item["mds_type"], item["r_f0"], item["r_p"], item["r_f1"], item["out_len"])
    if args.append and out_path.exists():
        existing = json.loads(out_path.read_text(encoding="utf-8")).get("records", [])
        new_keys = {wkey_rec(r) for r in new_records}
        records = [r for r in existing if wkey_rec(r) not in new_keys] + new_records
    else:
        records = new_records

    out_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {"suite": "krylov_icml_gb_out3", "all_passed": all_ok, "count": len(records), "records": records}
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
