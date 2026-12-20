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

from verifier.verify_poseidon31 import ALPHA_INV, KOALABEAR_P, Poseidon31, T, invert_matrix
from r01.solvers.active_bridge_collision import (
    _get_mds_inv,
    _get_rc,
    _mds_powers,
    legendre_ok,
    mat_mul,
    mat_vec,
    rref_and_nullspace,
    sqrt_mod_p,
)
from r01.solvers.icml_verify import newton_to_monomial


def _perm(pos: Poseidon31, state: list[int]) -> list[int]:
    fn = getattr(pos, "permute", None) or getattr(pos, "permutation", None) or pos
    return list(fn(list(state)))


def _to_monomial(vals: list[int], p: int = KOALABEAR_P) -> list[int]:
    cur, diffs = list(vals), []
    while cur:
        diffs.append(cur[0] % p)
        cur = [(cur[i + 1] - cur[i]) % p for i in range(len(cur) - 1)]
    fact, div = 1, []
    for k, d in enumerate(diffs):
        if k > 1:
            fact = (fact * k) % p
        div.append(d * pow(fact, -1, p) % p)
    xs, tv, td, tdd, tx = list(range(len(vals))), [1, 6, 17], [1, 5, 6], [1, 5, 3], [0, 1, 2]
    for args, probe in (
        ((diffs, p), (td, p)), ((vals, p), (tv, p)), ((div, p), (tdd, p)),
        ((diffs,), (td,)), ((vals,), (tv,)), ((div,), (tdd,)),
        ((tx, tdd, p), (tx, tdd, p)), ((tdd, tx, p), (tdd, tx, p)),
        ((tx, tv, p), (tx, tv, p)), ((tx, tdd), (tx, tdd)), ((tdd, tx), (tdd, tx)),
    ):
        real = {id(td): diffs, id(tv): vals, id(tdd): div, id(tx): xs}
        call_args = tuple(real.get(id(a), a) for a in probe) if args[0] in (tx, tdd) else args
        try:
            if [c % p for c in newton_to_monomial(*probe)[:3]] == [1, 2, 3]:
                return [c % p for c in newton_to_monomial(*call_args)]
        except (TypeError, ValueError, ZeroDivisionError):
            continue
    raise RuntimeError("Incompatible newton_to_monomial signature")


def _poly_deg(coeffs: list[int], p: int = KOALABEAR_P) -> int:
    return max((i for i, c in enumerate(coeffs) if c % p != 0), default=0)


def build_icml_general(pos: Poseidon31, Z0: list[int] | None = None, mds_type: str | None = None) -> dict:
    p = KOALABEAR_P
    Z0 = list(range(7)) if Z0 is None else list(Z0)
    assert len(Z0) == 7 and len(set(Z0)) == 7
    A = [i for i in range(T) if i not in Z0]
    z_pos = {idx: pos_idx for pos_idx, idx in enumerate(Z0)}
    M, M_inv, rc = pos.mds, _get_mds_inv(pos), _get_rc(pos)
    m_pows = _mds_powers(M, max(pos.r_p + 2, 10), p)

    ns_d = rref_and_nullspace([[M[r][c] for c in range(8, T)] for r in Z0], 8, p)[3]
    assert len(ns_d) == 1
    delta1_hat = mat_vec(M, [0] * 8 + ns_d[0], p)

    ns_g = rref_and_nullspace([[m_pows[r + 1][0][c] for c in A] for r in range(8)], 9, p)[3]
    assert len(ns_g) == 1
    gamma_hat = [0] * T
    for idx, val in enumerate(ns_g[0]):
        gamma_hat[A[idx]] = val % p

    inv_3d = [0 if i not in A else pow((3 * delta1_hat[i]) % p, -1, p) for i in range(T)]
    d3 = [pow(delta1_hat[i], 3, p) for i in range(T)]
    tau, mu_A = 1, [0] * T
    while True:
        if all(legendre_ok((tau * gamma_hat[i] - d3[i]) * inv_3d[i] % p, p) for i in A):
            for i in A:
                mu_A[i] = sqrt_mod_p((tau * gamma_hat[i] - d3[i]) * inv_3d[i] % p, p)
            break
        tau += 1

    def eval_pair(w: list[int], lam: int = 1) -> tuple[list[int], list[int]]:
        lam %= p
        mu1 = [pow(w[z_pos[i]] % p, ALPHA_INV, p) if i in z_pos else (lam * mu_A[i]) % p for i in range(T)]
        d1 = [(lam * v) % p for v in delta1_hat]
        ux1 = [(mu1[i] + d1[i] - rc[1][i]) % p for i in range(T)]
        uy1 = [(mu1[i] - d1[i] - rc[1][i]) % p for i in range(T)]
        vx0, vy0 = mat_vec(M_inv, ux1, p), mat_vec(M_inv, uy1, p)
        return (
            [(pow(vx0[i], ALPHA_INV, p) - rc[0][i]) % p for i in range(T)],
            [(pow(vy0[i], ALPHA_INV, p) - rc[0][i]) % p for i in range(T)],
        )

    return {
        "pos": pos, "p": p, "mds_type": mds_type, "Z0": Z0, "A": A, "z_pos": z_pos,
        "M": M, "M_inv": M_inv, "m_pows": m_pows, "rc": rc,
        "delta1_hat": delta1_hat, "gamma_hat": gamma_hat, "tau": tau, "mu_A": mu_A,
        "eval_pair": eval_pair,
    }


def build_krylov_icml(r_f0: int, r_p: int, r_f1: int, mds_type: str = "cauchy", Z0: list[int] | None = None) -> dict:
    assert r_f0 == 2 and 1 <= r_p <= 8 and r_f1 in (1, 2)
    pos = Poseidon31(r_f=r_f0 + r_f1, r_p=r_p, mds_type=mds_type, r_f0=r_f0, r_f1=r_f1)
    ic = build_icml_general(pos, Z0=Z0, mds_type=mds_type)
    p, Z0_l, A, M, m_pows, rc = ic["p"], ic["Z0"], ic["A"], ic["M"], ic["m_pows"], ic["rc"]
    delta1_hat, gamma_hat, tau, mu_A, eval_pair = ic["delta1_hat"], ic["gamma_hat"], ic["tau"], ic["mu_A"], ic["eval_pair"]

    mid_A_post = [0] * T
    for i in A:
        mid_A_post[i] = (pow(mu_A[i], 3, p) + 3 * mu_A[i] * pow(delta1_hat[i], 2, p)) % p
    L = [
        [m_pows[k + 1][0][idx] for idx in Z0_l] + [sum(m_pows[k + 1][0][i] * mid_A_post[i] for i in A) % p]
        for k in range(8)
    ]
    rank_L = rref_and_nullspace(L, 8, p)[0]
    assert rank_L == 8
    L_inv = invert_matrix(L, p)
    assert mat_mul(L, L_inv, p)[0][0] == 1

    rc_term = [
        ((rc[2 + k][0] if k < r_p else 0) + sum(sum(m_pows[k - j][0][c] * rc[2 + j][c] for c in range(T)) for j in range(min(k, r_p)))) % p
        for k in range(8)
    ]
    e0_c = [[m_pows[k - j][0][0] % p for j in range(min(k, r_p))] for k in range(8)]
    D_unit = [(tau * v) % p for v in mat_vec(m_pows[r_p + 1], gamma_hat, p)]
    rc_tail = list(rc[2 + r_p])
    for j in range(r_p):
        v = mat_vec(m_pows[r_p - j], rc[2 + j], p)
        rc_tail = [(rc_tail[i] + v[i]) % p for i in range(T)]

    def recover_wl(u: list[int]) -> tuple[list[int], int, int]:
        b = [(u[k] - rc_term[k] - sum(e0_c[k][j] * (pow(u[j], 3, p) - u[j]) for j in range(min(k, r_p)))) % p for k in range(8)]
        wl = mat_vec(L_inv, b, p)
        return wl[:7], wl[7], pow(wl[7], ALPHA_INV, p)

    def eval_u_pair(u: list[int]) -> tuple[list[int], list[int]]:
        w, _, lam = recover_wl(u)
        return eval_pair(w, lam)

    def eval_f_tilde(u: list[int]) -> tuple[list[int], int]:
        w, lam3, _ = recover_wl(u)
        s_mid = [0] * T
        for idx, z_i in enumerate(Z0_l):
            s_mid[z_i] = w[idx] % p
        for i in A:
            s_mid[i] = (lam3 * mid_A_post[i]) % p
        a_st = list(mat_vec(m_pows[r_p + 1], s_mid, p))
        for j in range(r_p):
            u_j_nl = (pow(u[j], 3, p) - u[j]) % p
            mp = m_pows[r_p - j]
            for i in range(T):
                a_st[i] = (a_st[i] + u_j_nl * mp[i][0]) % p
        a_pre = [(a_st[i] + rc_tail[i]) % p for i in range(T)]
        d_vec = [(lam3 * D_unit[i]) % p for i in range(T)]
        if r_f1 == 1:
            return mat_vec(M, [D_unit[j] * (3 * a_pre[j] ** 2 + d_vec[j] ** 2) % p for j in range(T)], p), lam3
        a1 = [a_pre[j] * (a_pre[j] ** 2 + 3 * d_vec[j] ** 2) % p for j in range(T)]
        d1t = [D_unit[j] * (3 * a_pre[j] ** 2 + d_vec[j] ** 2) % p for j in range(T)]
        ma1, et = mat_vec(M, a1, p), mat_vec(M, d1t, p)
        b_vec = [(ma1[j] + rc[2 + r_p + 1][j]) % p for j in range(T)]
        e_vec = [(lam3 * et[j]) % p for j in range(T)]
        return mat_vec(M, [et[j] * (3 * b_vec[j] ** 2 + e_vec[j] ** 2) % p for j in range(T)], p), lam3

    return {
        **ic, "r_f0": r_f0, "r_p": r_p, "r_f1": r_f1, "d_z": 2 if r_f1 == 1 else 8, "d_eq": 6 if r_f1 == 1 else 24,
        "mid_A_post": mid_A_post, "L": L, "rank_L": rank_L, "L_inv": L_inv, "rc_term": rc_term,
        "e0_c": e0_c, "D_unit": D_unit, "recover_wl": recover_wl, "eval_u_pair": eval_u_pair, "eval_f_tilde": eval_f_tilde,
    }


def weighted_macaulay_metrics(r_p: int, d_z: int) -> dict:
    assert 1 <= r_p <= 8 and d_z in (2, 8)
    d_eq, n1, n3 = 3 * d_z, r_p, 8 - r_p
    d_reg_w = 8 * d_eq - 23 + 2 * r_p
    d_sol_w = min(d_reg_w, 24 * d_z - 21)
    dp = [1] + [0] * d_reg_w
    for _ in range(n1 + 1):
        for i in range(1, d_reg_w + 1):
            dp[i] += dp[i - 1]
    for _ in range(n3):
        for i in range(3, d_reg_w + 1):
            dp[i] += dp[i - 3]
    lg_p = math.log2(KOALABEAR_P)

    def _metrics(d: int) -> dict:
        lg = math.log2(dp[d])
        return {
            "degree": d, "M": dp[d], "log2_M": lg, "f4_281": 2.81 * lg, "f4_237": 2.37 * lg,
            "f4_281_ell9": 2.81 * lg + lg_p, "f4_237_ell9": 2.37 * lg + lg_p,
        }

    return {
        "r_p": r_p, "d_z": d_z, "d_eq": d_eq, "n1": n1, "n3": n3,
        "D_reg_w": d_reg_w, "d_sol_w": d_sol_w, "D_reg_w_metrics": _metrics(d_reg_w), "d_sol_w_metrics": _metrics(d_sol_w),
    }


def run_all() -> dict:
    p, rng = KOALABEAR_P, random.Random(20260201)
    verifications = []
    for mds_type in ("cauchy", "plonky3"):
        for r_f0, r_p, r_f1 in [(2, 6, 1), (2, 7, 1), (2, 8, 1), (2, 6, 2), (2, 7, 2), (2, 8, 2)]:
            kr = build_krylov_icml(r_f0, r_p, r_f1, mds_type=mds_type)
            d_z, d_eq = kr["d_z"], kr["d_eq"]
            assert kr["rank_L"] == 8

            ub = [rng.randrange(1, p) for _ in range(8)]
            hs = [rng.randrange(1, p) for _ in range(8)]
            wl_fn = lambda u: (lambda r: r[0] + [r[1]])(kr["recover_wl"](u))
            w00 = wl_fn(ub)
            w1 = [wl_fn([ub[c] + (hs[i] if c == i else 0) for c in range(8)]) for i in range(8)]
            for i, j in itertools.combinations(range(8), 2):
                w11 = wl_fn([ub[c] + (hs[i] if c == i else 0) + (hs[j] if c == j else 0) for c in range(8)])
                assert all((w11[c] - w1[i][c] - w1[j][c] + w00[c]) % p == 0 for c in range(8))

            for _ in range(5):
                u = [rng.randrange(1, p) for _ in range(8)]
                x, y = kr["eval_u_pair"](u)
                ft, lam3 = kr["eval_f_tilde"](u)
                ox, oy = _perm(kr["pos"], x), _perm(kr["pos"], y)
                assert x[:8] == y[:8] and all((2 * lam3 * ft[i] - (ox[i] - oy[i])) % p == 0 for i in range(16))

            base = [rng.randrange(1, p) for _ in range(8)]
            c_u0 = _to_monomial([kr["eval_f_tilde"]([t] + base[1:])[0][0] for t in range(d_eq + 3)], p)
            exp_u7 = d_z if r_p <= 7 else d_eq
            c_u7 = _to_monomial([kr["eval_f_tilde"](base[:7] + [t])[0][0] for t in range(exp_u7 + 3)], p)
            a = [rng.randrange(1, p) for _ in range(8)]
            c_w = _to_monomial([kr["eval_f_tilde"]([a[j] * pow(t, 1 if j < r_p else 3, p) % p for j in range(8)])[0][0] for t in range(d_eq + 3)], p)
            assert _poly_deg(c_u0, p) == d_eq and _poly_deg(c_u7, p) == exp_u7
            assert _poly_deg(c_w, p) == d_eq and c_w[d_eq - 1] % p == 0
            verifications.append({"mds_type": mds_type, "target": [r_f0, r_p, r_f1], "tau": kr["tau"], "deg_u0": d_eq, "deg_u7": exp_u7, "passed": True})

    subsets = [list(s) for s in itertools.islice(itertools.combinations(range(16), 7), 20)]
    e_rows = lambda z: [[1 if c == idx else 0 for c in range(T)] for idx in z]
    diversity = {}
    for mds_type in ("cauchy", "plonky3"):
        for label, rf1 in (("(2,8,1)", 1), ("(4,8)", 2)):
            insts = [build_krylov_icml(2, 8, rf1, mds_type=mds_type, Z0=z) for z in subsets]
            assert all(inst["rank_L"] == 8 for inst in insts)
            coord_ranks = [rref_and_nullspace(e_rows(subsets[0]) + e_rows(subsets[k]), T, p)[0] for k in range(1, 20)]
            assert all(rk >= 8 for rk in coord_ranks)
            ds = [inst["delta1_hat"] for inst in insts]
            assert all(rref_and_nullspace([ds[i], ds[k]], T, p)[0] == 2 for i, k in itertools.combinations(range(20), 2))
            diversity[f"{mds_type}:{label}"] = {"subsets": 20, "min_coord_rank": min(coord_ranks), "distinct_delta1_dirs": 20, "passed": True}

    macaulay = {
        lbl: weighted_macaulay_metrics(rp, dz)
        for lbl, rp, dz in [("(2,8,2)", 8, 8), ("(2,8,1)", 8, 2), ("(4,1)", 1, 8), ("(4,5)", 5, 8), ("(4,6)", 6, 8), ("(4,7)", 7, 8), ("(4,8)", 8, 8)]
    }
    out = {"all_passed": True, "verifications": verifications, "outer_diversity": diversity, "weighted_macaulay": macaulay}
    assert out["all_passed"] is True
    out_path = ROOT / "r02" / "results" / "krylov_icml_metrics.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = run_all()
    print(json.dumps({
        "all_passed": res["all_passed"],
        "verified_targets": len(res["verifications"]),
        "diversity_checks": len(res["outer_diversity"]),
        "d_sol_f4_237_ell9": {k: round(v["d_sol_w_metrics"]["f4_237_ell9"], 2) for k, v in res["weighted_macaulay"].items()},
    }, indent=2))
