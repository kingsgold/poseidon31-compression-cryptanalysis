#!/usr/bin/env python3
from __future__ import annotations

import itertools
import json
import math
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from r01.solvers.active_bridge_collision import (
    _mds_powers,
    legendre_ok,
    mat_vec,
    rref_and_nullspace,
    sqrt_mod_p,
)
from r02.solvers.krylov_icml_core import build_krylov_icml
from r02.solvers.krylov_icml_resultant import poly_resultant
from r02.solvers.macaulay_dsol_probe import _mono1d, eval_reduced_F
from verifier.verify_poseidon31 import KOALABEAR_P, Poseidon31, T


def fast_rank_gf_p(rows: list[list[int]], ncols: int, p: int) -> int:
    pivots: dict[int, dict[int, int]] = {}
    for row in rows:
        cur = {c: v % p for c, v in enumerate(row) if v % p != 0}
        while cur:
            piv_col = min(cur)
            piv = pivots.get(piv_col)
            if piv is None:
                inv = pow(cur[piv_col], -1, p)
                pivots[piv_col] = {c: (v * inv) % p for c, v in cur.items()}
                break
            factor = cur.pop(piv_col)
            for c, pv in piv.items():
                if c == piv_col:
                    continue
                nv = (cur.get(c, 0) - factor * pv) % p
                if nv:
                    cur[c] = nv
                else:
                    cur.pop(c, None)
    return len(pivots)


def _expected_hf_series(n: int, deg_f: int) -> list[int]:
    poly = [1]
    base = [1] * deg_f
    for _ in range(n):
        nxt = [0] * (len(poly) + len(base) - 1)
        for i, a in enumerate(poly):
            for j, b in enumerate(base):
                nxt[i + j] += a * b
        poly = nxt
    return poly + [0]


def probe_dz8_projective(mds_type: str, rng: random.Random) -> dict:
    p = KOALABEAR_P
    kr_48 = build_krylov_icml(2, 8, 2, mds_type)
    b3_mat = [
        [(0 - (kr_48["e0_c"][k][j] if j < k else 0)) % p for j in range(8)]
        for k in range(8)
    ]
    z_star = rref_and_nullspace(b3_mat, 8, p)[3][0]

    # n = 2 projective line P^1 through z_star
    col1_2 = [rng.randrange(1, p) for _ in range(8)]
    pts2 = [eval_reduced_F(kr_48, [(t * z_star[r] + col1_2[r]) % p for r in range(8)])[:2] for t in range(9)]
    f0 = _mono1d([pts2[t][0] for t in range(9)])
    f1 = _mono1d([pts2[t][1] for t in range(9)])
    assert len(f0) == 9 and f0[8] != 0 and len(f1) == 9 and f1[8] != 0
    res_n2 = poly_resultant(f0, f1, p)
    assert res_n2 != 0

    polys2 = [
        {(e0, 8 - e0): c for e0, c in enumerate(f0) if c},
        {(e0, 8 - e0): c for e0, c in enumerate(f1) if c},
    ]
    exp2 = _expected_hf_series(2, 8)
    hf2 = []
    for d in range(16):
        mons_d = [(e0, d - e0) for e0 in range(d + 1)]
        if d < 8:
            rk = 0
        else:
            col_idx = {m: idx for idx, m in enumerate(mons_d)}
            rows = []
            for fp in polys2:
                for m0 in range(d - 8 + 1):
                    m = (m0, d - 8 - m0)
                    row = [0] * len(mons_d)
                    for eq, c in fp.items():
                        row[col_idx[(m[0] + eq[0], m[1] + eq[1])]] = c
                    rows.append(row)
            rk = fast_rank_gf_p(rows, len(mons_d), p)
        hf2.append(len(mons_d) - rk)
    assert hf2 == exp2 and hf2[15] == 0 and sum(hf2) == 64

    # n = 3 projective 2-plane P^2 through z_star
    col1_3 = [rng.randrange(1, p) for _ in range(8)]
    col2_3 = [rng.randrange(1, p) for _ in range(8)]
    grid_vals = [
        eval_reduced_F(
            kr_48,
            [(y0 * z_star[r] + y1 * col1_3[r] + col2_3[r]) % p for r in range(8)],
        )[:3]
        for y0 in range(9)
        for y1 in range(9)
    ]
    polys3: list[dict[tuple[int, int, int], int]] = []
    for i in range(3):
        arr = [ev[i] for ev in grid_vals]
        for axis in (0, 1):
            stride = 9 if axis == 0 else 1
            outer = 1 if axis == 0 else 9
            for pre in range(outer):
                for post in range(stride):
                    base = pre * 9 * stride + post
                    coeffs = _mono1d([arr[base + k * stride] for k in range(9)])
                    for k in range(9):
                        arr[base + k * stride] = coeffs[k]
        fp = {}
        for idx, c in enumerate(arr):
            if c == 0:
                continue
            e0, e1 = idx // 9, idx % 9
            assert e0 + e1 <= 8
            fp[(e0, e1, 8 - e0 - e1)] = c
        polys3.append(fp)

    exp3 = _expected_hf_series(3, 8)
    hf3 = []
    for d in range(23):
        mons_d = [(e0, e1, d - e0 - e1) for e0 in range(d + 1) for e1 in range(d - e0 + 1)]
        if d < 8:
            rk = 0
        else:
            col_idx = {m: idx for idx, m in enumerate(mons_d)}
            dm = d - 8
            mults = [(m0, m1, dm - m0 - m1) for m0 in range(dm + 1) for m1 in range(dm - m0 + 1)]
            rows = []
            for fp in polys3:
                for m in mults:
                    row = [0] * len(mons_d)
                    for eq, c in fp.items():
                        row[col_idx[(m[0] + eq[0], m[1] + eq[1], m[2] + eq[2])]] = c
                    rows.append(row)
            rk = fast_rank_gf_p(rows, len(mons_d), p)
        hf3.append(len(mons_d) - rk)
    assert hf3 == exp3 and hf3[22] == 0 and sum(hf3) == 512

    return {
        "n2_resultant_nonzero": True,
        "n2_hf": hf2,
        "n2_dim": 64,
        "n3_hf_len": len(hf3),
        "n3_hf_22": hf3[22],
        "n3_dim": 512,
        "n3_hf_head": hf3[:12],
        "n3_hf_tail": hf3[12:],
    }


def _inv_mat_mod(mat: list[list[int]], p: int) -> list[list[int]]:
    n = len(mat)
    aug = [[v % p for v in row] + [1 if c == r else 0 for c in range(n)] for r, row in enumerate(mat)]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if piv is None:
            raise ValueError("Matrix is singular mod p")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv = pow(aug[col][col], -1, p)
        aug[col] = [(v * inv) % p for v in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [(aug[r][c] - fac * aug[col][c]) % p for c in range(2 * n)]
    return [row[n:] for row in aug]


def probe_rp9_frontier(mds_type: str) -> dict:
    p = KOALABEAR_P
    pos = Poseidon31(r_f=3, r_p=9, mds_type=mds_type, r_f0=2, r_f1=1)
    M = pos.mds
    m_pows = _mds_powers(M, 11, p)
    Z0 = list(range(6))
    A = list(range(6, T))

    rk_d, _, _, ns_d = rref_and_nullspace([[M[r][c] for c in range(8, T)] for r in Z0], 8, p)
    assert rk_d == 6 and len(ns_d) == 2

    rk_g, _, _, ns_g = rref_and_nullspace([[m_pows[k + 1][0][c] for c in A] for k in range(9)], 10, p)
    assert rk_g == 9 and len(ns_g) == 1
    gamma_hat = [0] * T
    for idx, i in enumerate(A):
        gamma_hat[i] = ns_g[0][idx] % p

    c_lin = 1
    while True:
        d1_pre = [0] * 8 + [(ns_d[0][j] + c_lin * ns_d[1][j]) % p for j in range(8)]
        d1_hat = mat_vec(M, d1_pre, p)
        if all(d1_hat[i] != 0 for i in A):
            break
        c_lin += 1

    inv_3d = [0 if i not in A else pow((3 * d1_hat[i]) % p, -1, p) for i in range(T)]
    d3 = [pow(d1_hat[i], 3, p) for i in range(T)]
    tau = 1
    mu_A = [0] * T
    while True:
        if all((tau * gamma_hat[i] - d3[i]) * inv_3d[i] % p != 0 and legendre_ok((tau * gamma_hat[i] - d3[i]) * inv_3d[i] % p, p) for i in A):
            for i in A:
                mu_A[i] = sqrt_mod_p((tau * gamma_hat[i] - d3[i]) * inv_3d[i] % p, p)
            break
        tau += 1

    mid_A = [0] * T
    for i in A:
        mid_A[i] = (pow(mu_A[i], 3, p) + 3 * mu_A[i] * pow(d1_hat[i], 2, p)) % p
    L9 = [
        [m_pows[k + 1][0][z] for z in Z0] + [sum(m_pows[k + 1][0][i] * mid_A[i] for i in A) % p]
        for k in range(9)
    ]
    L7 = L9[:7]
    rk_L7 = rref_and_nullspace(L7, 7, p)[0]
    assert rk_L7 == 7

    B = [[(-m_pows[k - j][0][0]) % p if j < k else 0 for j in range(9)] for k in range(9)]
    L7_inv = _inv_mat_mod(L7, p)
    C_compat = [
        [
            (B[r][j] - sum(L9[r][c] * sum(L7_inv[c][k] * B[k][j] for k in range(7)) for c in range(7))) % p
            for j in range(9)
        ]
        for r in (7, 8)
    ]
    rk_compat_top_z = rref_and_nullspace(C_compat, 9, p)[0]
    assert rk_compat_top_z == 2

    two_log2_p = 2.0 * math.log2(p)
    outer_slices_log2 = round(math.log2(math.comb(16, 6)) + math.log2(p + 1) + math.log2(p / 2), 2)
    return {
        "rk_delta1_constraint": rk_d,
        "dim_delta1_kernel": len(ns_d),
        "rk_gamma_constraint": rk_g,
        "dim_gamma_kernel": len(ns_g),
        "c_lin": c_lin,
        "tau": tau,
        "rk_L7": rk_L7,
        "rk_compat_top_z": rk_compat_top_z,
        "outer_slices_log2": outer_slices_log2,
        "n_vars": 9,
        "n_compat_deg3": 2,
        "n_out_eqs": 7,
        "d_sol_291": 24,
        "d_reg_291": 40,
        "d_sol_49": 150,
        "d_reg_49": 166,
        "frontier_asym_291_ell9_f4_237": round(2.37 * math.log2(math.comb(24 + 9, 9)) + two_log2_p, 2),
        "frontier_asym_291_ell9_f4_reg_237": round(2.37 * math.log2(math.comb(40 + 9, 9)) + two_log2_p, 2),
        "frontier_asym_291_ell9_f4_281": round(2.81 * math.log2(math.comb(24 + 9, 9)) + two_log2_p, 2),
        "frontier_sym_49_ell9_f4_237": round(2.37 * math.log2(math.comb(150 + 9, 9)) + two_log2_p, 2),
        "frontier_sym_49_ell9_f4_reg_237": round(2.37 * math.log2(math.comb(166 + 9, 9)) + two_log2_p, 2),
        "frontier_sym_49_ell9_f4_281": round(2.81 * math.log2(math.comb(150 + 9, 9)) + two_log2_p, 2),
    }


def main() -> int:
    rng = random.Random(20260318)
    out: dict = {"all_passed": True, "mds": {}}
    for mds_type in ("cauchy", "plonky3"):
        out["mds"][mds_type] = {
            "dz8_48_projective": probe_dz8_projective(mds_type, rng),
            "rp9_frontier": probe_rp9_frontier(mds_type),
        }

    p1 = ROOT / "r03" / "results" / "dz8_and_rp9_probe.json"
    p1.parent.mkdir(parents=True, exist_ok=True)
    p1.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    koszul_path = ROOT / "r03" / "results" / "f5_koszul_probe.json"
    if koszul_path.is_file():
        kos = json.loads(koszul_path.read_text(encoding="utf-8"))
        merged = {
            "all_passed": bool(kos.get("all_passed") and out.get("all_passed")),
            "f5_koszul": kos["mds"],
            "dz8_and_rp9": out["mds"],
        }
        (ROOT / "r03" / "results" / "f5_koszul_and_dz8_probe.json").write_text(
            json.dumps(merged, indent=2) + "\n", encoding="utf-8"
        )

    print(json.dumps({
        "all_passed": True,
        "cauchy_n3_dim": out["mds"]["cauchy"]["dz8_48_projective"]["n3_dim"],
        "plonky3_n3_dim": out["mds"]["plonky3"]["dz8_48_projective"]["n3_dim"],
        "rp9_rk_L7": {m: out["mds"][m]["rp9_frontier"]["rk_L7"] for m in ("cauchy", "plonky3")},
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
