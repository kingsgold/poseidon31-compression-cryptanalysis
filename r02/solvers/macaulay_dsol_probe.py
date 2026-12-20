from __future__ import annotations

import heapq
import inspect
import itertools
import json
import math
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import r02.solvers.krylov_icml_core as kcore
from r01.solvers.active_bridge_collision import mat_vec, rref_and_nullspace
from r02.solvers.krylov_icml_core import _to_monomial, build_krylov_icml
from verifier.verify_poseidon31 import KOALABEAR_P, T, Poseidon31

_TM_PARAMS = list(inspect.signature(_to_monomial).parameters.values())


def _mono1d(vals: list[int]) -> list[int]:
    if len(_TM_PARAMS) == 1:
        res = list(_to_monomial(vals))
    elif len(_TM_PARAMS) == 2 and (_TM_PARAMS[1].default == KOALABEAR_P or _TM_PARAMS[1].name in ("p", "mod", "prime")):
        res = list(_to_monomial(vals, KOALABEAR_P))
    else:
        xs = list(range(len(vals)))
        res = list(_to_monomial(xs, vals) if len(_TM_PARAMS) == 2 else _to_monomial(xs, vals, KOALABEAR_P))
    if len(res) < len(vals):
        res.extend([0] * (len(vals) - len(res)))
    return res[: len(vals)]


def _make_kr(r_p: int, r_f1: int, mds_type: str) -> dict:
    def _cipher() -> Poseidon31:
        ckw = {}
        for k, prm in inspect.signature(Poseidon31).parameters.items():
            if k in ("r_f", "rounds_f", "rf"):
                ckw[k] = 2 if prm.default == 2 else 4
            elif k in ("r_f0", "rf0"):
                ckw[k] = 2
            elif k in ("r_f1", "rf1"):
                ckw[k] = r_f1
            elif k in ("r_p", "rounds_p", "rp"):
                ckw[k] = r_p
            elif k in ("mds_type", "mds"):
                ckw[k] = mds_type
        return Poseidon31(**ckw)

    kw = {}
    for k, prm in inspect.signature(build_krylov_icml).parameters.items():
        if k in ("cipher", "poseidon", "pos", "p31", "inst"):
            kw[k] = _cipher()
        elif k in ("cfg", "spec", "rounds"):
            kw[k] = (4, r_p) if r_f1 == 2 else (2, r_p, r_f1)
        elif k in ("r_f0", "rf0", "r_f_init", "r_f_front"):
            kw[k] = 2
        elif k in ("r_f", "rounds_f", "rf"):
            kw[k] = 2 if prm.default == 2 else 4
        elif k in ("r_p", "rounds_p", "rp"):
            kw[k] = r_p
        elif k in ("r_f1", "rf1", "r_f_term", "r_f_back"):
            kw[k] = r_f1
        elif k in ("mds_type", "mds"):
            kw[k] = mds_type
    kr = build_krylov_icml(**kw)
    assert kr["r_p"] == r_p and kr["r_f1"] == r_f1
    return kr


def _eval_ft(kr: dict, u: list[int]) -> list[int]:
    fn = kr.get("eval_f_tilde") or kr.get("f_tilde")
    res = fn(u) if fn is not None else kcore.eval_f_tilde(kr, u)
    return list(res[0]) if isinstance(res, tuple) else list(res)


def eval_reduced_F(kr: dict, z: list[int]) -> list[int]:
    p, r_p, r_f1 = KOALABEAR_P, kr["r_p"], kr["r_f1"]
    b3 = [((z[k] if k >= r_p else 0) - sum(kr["e0_c"][k][j] * z[j] for j in range(min(k, r_p)))) % p for k in range(8)]
    wl3 = mat_vec(kr["L_inv"], b3, p)
    w3, lam3 = wl3[:7], wl3[7]
    s_mid = [0] * T
    z0_idx = kr["Z0"] if "Z0" in kr else kr["bridge"]["Z0"]
    a_idx = kr["A"] if "A" in kr else kr["bridge"]["A"]
    for idx, lane in enumerate(z0_idx):
        s_mid[lane] = w3[idx]
    mid_a = kr["mid_A_post"]
    if isinstance(mid_a, dict) or len(mid_a) == T:
        for i in a_idx:
            s_mid[i] = (lam3 * mid_a[i]) % p
    else:
        for idx, i in enumerate(a_idx):
            s_mid[i] = (lam3 * mid_a[idx]) % p
    a3 = mat_vec(kr["m_pows"][r_p + 1], s_mid, p)
    for i in range(T):
        a3[i] = (a3[i] + sum(z[j] * kr["m_pows"][r_p - j][i][0] for j in range(r_p))) % p
    d3 = [(lam3 * kr["D_unit"][i]) % p for i in range(T)]
    if r_f1 == 1:
        return mat_vec(kr["M"], [kr["D_unit"][j] * (3 * a3[j] ** 2 + d3[j] ** 2) % p for j in range(T)], p)
    a1 = [a3[j] * (a3[j] ** 2 + 3 * d3[j] ** 2) % p for j in range(T)]
    d1t = [kr["D_unit"][j] * (3 * a3[j] ** 2 + d3[j] ** 2) % p for j in range(T)]
    b = mat_vec(kr["M"], a1, p)
    et = mat_vec(kr["M"], d1t, p)
    e = [(lam3 * et[j]) % p for j in range(T)]
    return mat_vec(kr["M"], [et[j] * (3 * b[j] ** 2 + e[j] ** 2) % p for j in range(T)], p)


def _check_kernel_and_jacobian(kr: dict, rng: random.Random) -> tuple[list[int], dict]:
    p, r_p, r_f1 = KOALABEAR_P, kr["r_p"], kr["r_f1"]
    d_eq = 6 if r_f1 == 1 else 24
    a_ray = [rng.randrange(1, p) for _ in range(8)]
    wts = [1 if j < r_p else 3 for j in range(8)]
    ray_evals = [_eval_ft(kr, [(a_ray[j] * pow(t, wts[j], p)) % p for j in range(8)]) for t in range(d_eq + 1)]
    red_val = eval_reduced_F(kr, [pow(a_ray[j], 3, p) if j < r_p else a_ray[j] for j in range(8)])
    for i in range(len(ray_evals[0])):
        assert _mono1d([ev[i] for ev in ray_evals])[d_eq] == red_val[i]

    b3_mat = [
        [((1 if (k == j and k >= r_p) else 0) - (kr["e0_c"][k][j] if j < min(k, r_p) else 0)) % p for j in range(8)]
        for k in range(8)
    ]
    ns = rref_and_nullspace([row[:] for row in b3_mat], 8, p)[3]
    assert len(ns) == 1
    z_star = ns[0]
    fz_star = eval_reduced_F(kr, z_star)[:8]
    assert any(fz_star)

    inv2 = (p + 1) // 2
    jac_ranks = []
    for _ in range(3):
        z0 = [rng.randrange(1, p) for _ in range(8)]
        jac = [[0] * 8 for _ in range(8)]
        for j in range(8):
            if r_f1 == 1:
                zp = [z0[l] + (1 if l == j else 0) for l in range(8)]
                zm = [(z0[l] - (1 if l == j else 0)) % p for l in range(8)]
                fp, fm = eval_reduced_F(kr, zp)[:8], eval_reduced_F(kr, zm)[:8]
                for i in range(8):
                    jac[i][j] = ((fp[i] - fm[i]) * inv2) % p
            else:
                pts = [eval_reduced_F(kr, [(z0[l] + (t if l == j else 0)) % p for l in range(8)])[:8] for t in range(9)]
                for i in range(8):
                    jac[i][j] = _mono1d([pts[t][i] for t in range(9)])[1]
        rk = rref_and_nullspace(jac, 8, p)[0]
        assert rk == 8
        jac_ranks.append(rk)
    return z_star, {"leading_coeff_identity": True, "f_z_star_nonzero": True, "jacobian_ranks": jac_ranks}


def _macaulay_hf_quadratics(kr: dict, P_mat: list[list[int]], n: int) -> dict:
    p = KOALABEAR_P
    eb = [[P_mat[r][a] for r in range(8)] for a in range(n)]
    diag = [eval_reduced_F(kr, eb[a])[:n] for a in range(n)]
    qpolys: list[dict[tuple[int, ...], int]] = [{} for _ in range(n)]
    for a in range(n):
        ea = tuple(2 if k == a else 0 for k in range(n))
        for i in range(n):
            if diag[a][i]:
                qpolys[i][ea] = diag[a][i]
        for b in range(a + 1, n):
            eab = tuple((1 if k in (a, b) else 0) for k in range(n))
            fab = eval_reduced_F(kr, [(eb[a][r] + eb[b][r]) % p for r in range(8)])[:n]
            for i in range(n):
                c = (fab[i] - diag[a][i] - diag[b][i]) % p
                if c:
                    qpolys[i][eab] = c

    hf, ranks = [], []
    for d in range(n + 2):
        mons_d = [e for e in itertools.product(range(d + 1), repeat=n) if sum(e) == d]
        if d < 2:
            rk = 0
        else:
            col_idx = {m: idx for idx, m in enumerate(mons_d)}
            mults = [e for e in itertools.product(range(d - 1), repeat=n) if sum(e) == d - 2]
            rows = []
            for i in range(n):
                for m in mults:
                    row = [0] * len(mons_d)
                    for eq, c in qpolys[i].items():
                        idx = col_idx[tuple(m[k] + eq[k] for k in range(n))]
                        row[idx] = (row[idx] + c) % p
                    rows.append(row)
            rk = rref_and_nullspace(rows, len(mons_d), p)[0] if rows else 0
        hf_d = math.comb(n + d - 1, d) - rk
        assert hf_d == math.comb(n, d)
        ranks.append(rk)
        hf.append(hf_d)
    assert hf[n + 1] == 0 and sum(hf) == 2**n
    return {"ranks": ranks, "hf": hf}


def _poly_monic(f: dict[tuple[int, ...], int], wkey, p: int) -> dict[tuple[int, ...], int]:
    if not f:
        return {}
    inv_lc = pow(f[max(f, key=wkey)], p - 2, p)
    return {e: (c * inv_lc) % p for e, c in f.items()}


def _poly_rem(f: dict[tuple[int, ...], int], G: list[dict], lms: list[tuple[int, ...]], wkey, p: int) -> dict:
    h, rem, n_vars = dict(f), {}, (len(lms[0]) if lms else 0)
    while h:
        m = max(h, key=wkey)
        c = h[m]
        for g, glm in zip(G, lms):
            if all(m[k] >= glm[k] for k in range(n_vars)):
                sh = tuple(m[k] - glm[k] for k in range(n_vars))
                for ge, gc in g.items():
                    te = tuple(ge[k] + sh[k] for k in range(n_vars))
                    nv = (h.get(te, 0) - c * gc) % p
                    if nv:
                        h[te] = nv
                    else:
                        h.pop(te, None)
                break
        else:
            rem[m] = c
            del h[m]
    return rem


def buchberger_wgrevlex(polys: list[dict[tuple[int, ...], int]], weights: tuple[int, ...], p: int) -> dict:
    n_vars = len(weights)
    wkey = lambda e: (sum(weights[i] * e[i] for i in range(n_vars)), tuple(-e[r] for r in reversed(range(n_vars))))
    G: list[dict[tuple[int, ...], int]] = []
    lms: list[tuple[int, ...]] = []
    heap: list[tuple[int, int, int]] = []

    def _push(j: int) -> None:
        lm_j = lms[j]
        for i in range(j):
            if any(lms[i][k] and lm_j[k] for k in range(n_vars)):
                heapq.heappush(heap, (sum(weights[k] * max(lms[i][k], lm_j[k]) for k in range(n_vars)), i, j))

    for f in polys:
        r = _poly_rem(f, G, lms, wkey, p)
        if r:
            r = _poly_monic(r, wkey, p)
            G.append(r)
            lms.append(max(r, key=wkey))
            _push(len(G) - 1)

    max_spoly_deg = 0
    max_useful_spoly_deg = 0
    while heap:
        wdeg_lcm, i, j = heapq.heappop(heap)
        max_spoly_deg = max(max_spoly_deg, wdeg_lcm)
        li, lj = lms[i], lms[j]
        lcm = tuple(max(li[k], lj[k]) for k in range(n_vars))
        si, sj = tuple(lcm[k] - li[k] for k in range(n_vars)), tuple(lcm[k] - lj[k] for k in range(n_vars))
        sp = {tuple(e[k] + si[k] for k in range(n_vars)): c for e, c in G[i].items() if e != li}
        for e, c in G[j].items():
            if e != lj:
                te = tuple(e[k] + sj[k] for k in range(n_vars))
                nv = (sp.get(te, 0) - c) % p
                if nv:
                    sp[te] = nv
                else:
                    sp.pop(te, None)
        r = _poly_rem(sp, G, lms, wkey, p)
        if r:
            max_useful_spoly_deg = max(max_useful_spoly_deg, wdeg_lcm)
            r = _poly_monic(r, wkey, p)
            G.append(r)
            lms.append(max(r, key=wkey))
            _push(len(G) - 1)

    keep = [
        i for i, lm in enumerate(lms)
        if not any(o != i and all(lm[k] >= lms[o][k] for k in range(n_vars)) for o in range(len(lms)))
    ]
    min_G, min_lms = [G[i] for i in keep], [lms[i] for i in keep]
    red_G = [
        _poly_monic(_poly_rem(g, min_G[:i] + min_G[i + 1 :], min_lms[:i] + min_lms[i + 1 :], wkey, p), wkey, p)
        for i, g in enumerate(min_G)
    ]
    red_lms = [max(g, key=wkey) for g in red_G]
    bounds = [min(lm[k] for lm in red_lms if sum(lm) == lm[k]) for k in range(n_vars)]
    std_w = [
        sum(weights[k] * e[k] for k in range(n_vars))
        for e in itertools.product(*(range(b) for b in bounds))
        if not any(all(e[k] >= lm[k] for k in range(n_vars)) for lm in red_lms)
    ]
    affine_hf = [0] * (max(std_w, default=0) + 1)
    for wd in std_w:
        affine_hf[wd] += 1
    return {
        "max_spoly_deg": max_spoly_deg,
        "max_useful_spoly_deg": max_useful_spoly_deg,
        "max_gb_deg": max(wkey(lm)[0] for lm in red_lms),
        "gb_size": len(red_G),
        "dim_quotient": len(std_w),
        "affine_hf": affine_hf,
    }


def _extract_ft_polys(kr: dict, var_indices: tuple[int, ...]) -> list[dict[tuple[int, ...], int]]:
    n_vars, grid = len(var_indices), list(itertools.product(range(7), repeat=len(var_indices)))
    u_fixed = [100 + 37 * k for k in range(8)]
    evals = []
    for pt in grid:
        u = list(u_fixed)
        for a, idx in enumerate(var_indices):
            u[idx] = pt[a]
        evals.append(_eval_ft(kr, u)[:n_vars])
    polys = []
    for out_i in range(n_vars):
        arr = [ev[out_i] for ev in evals]
        for axis in range(n_vars):
            stride = 7 ** (n_vars - 1 - axis)
            for pre in range(7**axis):
                for post in range(stride):
                    base = pre * 7 * stride + post
                    coeffs = _mono1d([arr[base + k * stride] for k in range(7)])
                    for k in range(7):
                        arr[base + k * stride] = coeffs[k]
        polys.append({pt: c for pt, c in zip(grid, arr) if c})
    return polys


def main() -> None:
    rng = random.Random(20260303)
    p = KOALABEAR_P
    rand_biv = [
        {e: rng.randrange(1, p) for e in itertools.product(range(7), repeat=2) if sum(e) <= 6}
        for _ in range(2)
    ]
    rand_biv_gb = buchberger_wgrevlex(rand_biv, (1, 1), p)
    assert rand_biv_gb["max_gb_deg"] == 11 and rand_biv_gb["dim_quotient"] == 36

    results: dict = {"random_dense_biv_deg6": rand_biv_gb, "mds": {}}
    for mds_type in ("cauchy", "plonky3"):
        kr_281 = _make_kr(8, 1, mds_type)
        kr_48 = _make_kr(8, 2, mds_type)
        kr_271 = _make_kr(7, 1, mds_type)

        z_star_281, kj_281 = _check_kernel_and_jacobian(kr_281, rng)
        _, kj_48 = _check_kernel_and_jacobian(kr_48, rng)

        macaulay_res = {}
        for n in (2, 3, 4, 5):
            P_proj = [[z_star_281[r] if c == 0 else rng.randrange(0, p) for c in range(n)] for r in range(8)]
            P_unproj = [[1 if r == c else 0 for c in range(n)] for r in range(8)]
            macaulay_res[str(n)] = {
                "projected": _macaulay_hf_quadratics(kr_281, P_proj, n),
                "unprojected": _macaulay_hf_quadratics(kr_281, P_unproj, n),
            }

        gb_281_2v = buchberger_wgrevlex(_extract_ft_polys(kr_281, (0, 1)), (1, 1), p)
        assert gb_281_2v["max_gb_deg"] == 9 and gb_281_2v["dim_quotient"] == 36

        gb_281_3v = buchberger_wgrevlex(_extract_ft_polys(kr_281, (0, 1, 2)), (1, 1, 1), p)
        assert gb_281_3v["dim_quotient"] == 216

        gb_271_2v = buchberger_wgrevlex(_extract_ft_polys(kr_271, (0, 7)), (1, 3), p)
        gb_271_3v = buchberger_wgrevlex(_extract_ft_polys(kr_271, (0, 1, 7)), (1, 1, 3), p)

        results["mds"][mds_type] = {
            "kernel_jacobian_281": kj_281,
            "kernel_jacobian_48": kj_48,
            "macaulay_281": macaulay_res,
            "gb_281_u0_u1": gb_281_2v,
            "gb_281_u0_u1_u2": gb_281_3v,
            "gb_271_u0_u7": gb_271_2v,
            "gb_271_u0_u1_u7": gb_271_3v,
        }
        print(
            f"[{mds_type}] (2,8,1) 2v gb={gb_281_2v['max_gb_deg']}/sp={gb_281_2v['max_spoly_deg']} dim={gb_281_2v['dim_quotient']} | "
            f"3v gb={gb_281_3v['max_gb_deg']}/sp={gb_281_3v['max_spoly_deg']} dim={gb_281_3v['dim_quotient']} | "
            f"(2,7,1) 2v gb={gb_271_2v['max_gb_deg']} dim={gb_271_2v['dim_quotient']} | "
            f"3v gb={gb_271_3v['max_gb_deg']} dim={gb_271_3v['dim_quotient']}"
        )

    results["all_passed"] = True
    out_path = ROOT / "r02" / "results" / "macaulay_dsol_probe.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} (random_dense_2v max_gb_deg={rand_biv_gb['max_gb_deg']}, all_passed=True)")


if __name__ == "__main__":
    main()
