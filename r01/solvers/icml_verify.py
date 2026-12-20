from __future__ import annotations

import inspect
import json
import random
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from verifier.ref_mds_matrix import _roots_over_gfp
from verifier.verify_poseidon31 import (
    ALPHA_INV,
    KOALABEAR_P,
    T,
    Poseidon31,
    verify_compression_collision,
)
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

_LEG_2ARG = len(inspect.signature(legendre_ok).parameters) >= 2


def _leg_ok(a: int, p: int) -> bool:
    return legendre_ok(a, p) if _LEG_2ARG else legendre_ok(a)


def _nullspace(mat: list[list[int]], p: int = KOALABEAR_P) -> list[list[int]]:
    return rref_and_nullspace(mat, len(mat[0]), p)[3]


def _rank(mat: list[list[int]], p: int = KOALABEAR_P) -> int:
    return rref_and_nullspace(mat, len(mat[0]), p)[0]


def _get_mds(pos: Poseidon31) -> list[list[int]]:
    for attr in ("mds", "mds_matrix", "M", "_mds"):
        val = getattr(pos, attr, None)
        if val is not None:
            return val
    raise AttributeError("MDS matrix attribute not found on Poseidon31")


def _call_mds_inv(pos: Poseidon31, M: list[list[int]], mds_type: str) -> list[list[int]]:
    params = list(inspect.signature(_get_mds_inv).parameters.values())
    n0 = params[0].name.lower()
    arg0 = mds_type if "type" in n0 else (pos if n0 in ("pos", "perm", "cipher") else M)
    req = sum(1 for q in params if q.default is inspect.Parameter.empty)
    return _get_mds_inv(arg0, KOALABEAR_P) if req >= 2 else _get_mds_inv(arg0)


def _call_mds_powers(pos: Poseidon31, M: list[list[int]], mds_type: str, max_k: int) -> list[list[list[int]]]:
    params = list(inspect.signature(_mds_powers).parameters.values())
    n0 = params[0].name.lower()
    arg0 = mds_type if "type" in n0 else (pos if n0 in ("pos", "perm", "cipher") else M)
    if len(params) == 1:
        return _mds_powers(arg0)
    req = sum(1 for q in params if q.default is inspect.Parameter.empty)
    return _mds_powers(arg0, max_k, KOALABEAR_P) if req >= 3 else _mds_powers(arg0, max_k)


def _call_rc(pos: Poseidon31) -> list:
    params = list(inspect.signature(_get_rc).parameters.values())
    if params[0].name.lower() in ("r_f", "rf", "rounds_f"):
        return _get_rc(pos.r_f, pos.r_p)
    return _get_rc(pos)


def _add_rc(state: list[int], rc_r, p: int, sign: int = 1) -> list[int]:
    if isinstance(rc_r, int):
        out = list(state)
        out[0] = (out[0] + sign * rc_r) % p
        return out
    if len(rc_r) == 1:
        out = list(state)
        out[0] = (out[0] + sign * rc_r[0]) % p
        return out
    return [(state[i] + sign * rc_r[i]) % p for i in range(T)]


def _perm(pos: Poseidon31, state: list[int]) -> list[int]:
    s = list(state)
    if hasattr(pos, "permute"):
        return pos.permute(s)
    return pos(s) if callable(pos) else pos.permutation(s)


def check_univariate_degree(fn, expected_deg: int, p: int, x0: int = 17) -> bool:
    vals = [fn((x0 + j) % p) % p for j in range(expected_deg + 2)]
    deg_nonzero = vals[0] != 0 if expected_deg == 0 else False
    for order in range(1, expected_deg + 2):
        vals = [(vals[i + 1] - vals[i]) % p for i in range(len(vals) - 1)]
        if order == expected_deg:
            deg_nonzero = vals[0] != 0
    return deg_nonzero and vals[0] == 0


def _assert_exact_degree(fn, expected_deg: int, p: int) -> None:
    assert check_univariate_degree(fn, expected_deg, p, x0=17) is True
    assert check_univariate_degree(fn, expected_deg, p, x0=101) is True


def newton_to_monomial(xs: list[int], ys: list[int], p: int) -> list[int]:
    n = len(xs)
    dd = [y % p for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            dd[i] = (dd[i] - dd[i - 1]) * pow((xs[i] - xs[i - j]) % p, -1, p) % p
    coeffs = [0] * n
    coeffs[0] = dd[n - 1]
    deg = 0
    for i in range(n - 2, -1, -1):
        xi = xs[i] % p
        for k in range(deg, -1, -1):
            coeffs[k + 1] = (coeffs[k + 1] + coeffs[k]) % p
            coeffs[k] = (-xi * coeffs[k]) % p
        coeffs[0] = (coeffs[0] + dd[i]) % p
        deg += 1
    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    assert sum(c * pow(xs[0], i, p) for i, c in enumerate(coeffs)) % p == ys[0] % p
    return coeffs


def build_icml_setup(pos: Poseidon31, ell: int, mds_type: str | None = None) -> dict:
    p = KOALABEAR_P
    m_type = mds_type or getattr(pos, "mds_type", "cauchy")
    M = _get_mds(pos)
    M_inv = _call_mds_inv(pos, M, m_type)
    m_pows = _call_mds_powers(pos, M, m_type, ell + 2)
    rc = _call_rc(pos)
    z = 15 - ell
    Z0 = list(range(z))
    A = list(range(z, T))
    ns_d = _nullspace([[M[r][c] for c in range(ell, T)] for r in Z0], p)
    assert len(ns_d) == 1
    delta1_pre = [0] * ell + ns_d[0]
    delta1_hat = mat_vec(M, delta1_pre, p)
    assert all(delta1_hat[i] == 0 for i in Z0)
    ns_g = _nullspace([[m_pows[r + 1][0][c] for c in A] for r in range(ell)], p)
    assert len(ns_g) == 1
    gamma_hat = [0] * z + ns_g[0]
    mu_A = [0] * T
    tau = 1
    while True:
        cand = [0] * T
        ok = True
        for i in A:
            rhs = (tau * gamma_hat[i] - pow(delta1_hat[i], 3, p)) * pow((3 * delta1_hat[i]) % p, -1, p) % p
            if not _leg_ok(rhs, p):
                ok = False
                break
            cand[i] = rhs
        if ok:
            for i in A:
                mu_A[i] = sqrt_mod_p(cand[i], p)
                assert pow(mu_A[i], 2, p) == cand[i]
            break
        tau += 1

    def eval_pair(w: list[int], lam: int = 1) -> tuple[list[int], list[int]]:
        mu1 = [0] * T
        for idx, i in enumerate(Z0):
            mu1[i] = pow(w[idx] % p, ALPHA_INV, p)
        for i in A:
            mu1[i] = (lam * mu_A[i]) % p
        d1 = [(lam * v) % p for v in delta1_hat]
        ux1 = _add_rc([(mu1[i] + d1[i]) % p for i in range(T)], rc[1], p, sign=-1)
        uy1 = _add_rc([(mu1[i] - d1[i]) % p for i in range(T)], rc[1], p, sign=-1)
        px, py = mat_vec(M_inv, ux1, p), mat_vec(M_inv, uy1, p)
        x = _add_rc([pow(v, ALPHA_INV, p) for v in px], rc[0], p, sign=-1)
        y = _add_rc([pow(v, ALPHA_INV, p) for v in py], rc[0], p, sign=-1)
        return x, y

    return {
        "z": z, "Z0": Z0, "A": A, "M": M, "M_inv": M_inv, "m_pows": m_pows, "rc": rc,
        "delta1_hat": delta1_hat, "gamma_hat": gamma_hat, "tau": tau, "mu_A": mu_A, "eval_pair": eval_pair,
    }


def run_mds_suite(mds_type: str, seed: int) -> tuple[dict, dict]:
    p = KOALABEAR_P
    rng = random.Random(seed)
    pos_base = Poseidon31(r_f=4, r_p=9, mds_type=mds_type)
    M = _get_mds(pos_base)
    M_inv = _call_mds_inv(pos_base, M, mds_type)
    assert mat_mul(M, M_inv, p) == [[1 if r == c else 0 for c in range(T)] for r in range(T)]
    m_pows = _call_mds_powers(pos_base, M, mds_type, 12)

    for ell in (9, 8):
        z = 15 - ell
        Z0, A = list(range(z)), list(range(z, T))
        assert _rank([[M[r][c] for c in range(ell, T)] for r in Z0], p) == z
        assert _rank([[m_pows[r + 1][0][c] for c in A] for r in range(ell)], p) == ell
        for s in range(1, ell + 1):
            assert _rank([[m_pows[r + 1][0][c] for c in Z0] for r in range(s)], p) == min(s, z)

    M0 = [(i * 12345 + 7) % p for i in range(T)]
    v_dir = [(i * 6789 + 3) % p for i in range(T)]
    D0 = [1 if i == 0 else (i + 1) for i in range(T)]
    for m in range(5):
        def _bridge(t: int, full_cnt: int, m_cur: int = m) -> int:
            sx = [(M0[i] + t * v_dir[i] + D0[i]) % p for i in range(T)]
            sy = [(M0[i] + t * v_dir[i] - D0[i]) % p for i in range(T)]
            for _ in range(m_cur):
                sx[0], sy[0] = pow(sx[0], 3, p), pow(sy[0], 3, p)
                sx, sy = mat_vec(M, sx, p), mat_vec(M, sy, p)
            for _ in range(full_cnt):
                sx = mat_vec(M, [pow(v, 3, p) for v in sx], p)
                sy = mat_vec(M, [pow(v, 3, p) for v in sy], p)
            return (sx[0] - sy[0]) % p

        _assert_exact_degree(lambda t, m_cur=m: _bridge(t, 1, m_cur), 3 ** (m + 1) - 1, p)
        _assert_exact_degree(lambda t, m_cur=m: _bridge(t, 2, m_cur), 3 ** (m + 2) - 1, p)

    inv2 = (p + 1) // 2
    ell_summaries = {}
    for ell in (9, 8):
        pos = Poseidon31(r_f=4, r_p=ell, mds_type=mds_type)
        st = build_icml_setup(pos, ell, mds_type)
        z, Z0, rc, eval_pair = st["z"], st["Z0"], st["rc"], st["eval_pair"]
        for _ in range(200):
            w = [rng.randrange(p) for _ in range(z)]
            x, y = eval_pair(w)
            assert x[:ell] == y[:ell]
            sx, sy = list(x), list(y)
            for r in (0, 1):
                sx = mat_vec(M, [pow(v, 3, p) for v in _add_rc(sx, rc[r], p)], p)
                sy = mat_vec(M, [pow(v, 3, p) for v in _add_rc(sy, rc[r], p)], p)
            for r in range(2, 2 + ell):
                sx, sy = _add_rc(sx, rc[r], p), _add_rc(sy, rc[r], p)
                assert (sx[0] - sy[0]) % p == 0
                sx[0], sy[0] = pow(sx[0], 3, p), pow(sy[0], 3, p)
                assert (sx[0] - sy[0]) % p == 0
                sx, sy = mat_vec(M, sx, p), mat_vec(M, sy, p)

        def _m2(w_vec: list[int]) -> list[int]:
            sx, sy = eval_pair(w_vec)
            for r in (0, 1):
                sx = mat_vec(M, [pow(v, 3, p) for v in _add_rc(sx, rc[r], p)], p)
                sy = mat_vec(M, [pow(v, 3, p) for v in _add_rc(sy, rc[r], p)], p)
            return [((sx[i] + sy[i]) * inv2) % p for i in range(T)]

        m2_zero = _m2([0] * z)
        for _ in range(50):
            wa = [rng.randrange(p) for _ in range(z)]
            wb = [rng.randrange(p) for _ in range(z)]
            mab, ma, mb = _m2([(wa[i] + wb[i]) % p for i in range(z)]), _m2(wa), _m2(wb)
            assert all((mab[i] - ma[i] - mb[i] + m2_zero[i]) % p == 0 for i in range(T))

        ns_ml = _nullspace([[m_pows[r + 1][0][c] for c in Z0] for r in range(z - 1)], p)
        assert len(ns_ml) == 1
        v_ml, w0_ml = ns_ml[0], [rng.randrange(p) for _ in range(z)]
        deg_ml = 8 * (3 ** (ell - (z - 1)))

        def _fn_ml(t: int) -> int:
            xt, yt = eval_pair([(w0_ml[i] + t * v_ml[i]) % p for i in range(z)])
            return (_perm(pos, xt)[0] - _perm(pos, yt)[0]) % p

        _assert_exact_degree(_fn_ml, deg_ml, p)
        ell_summaries[str(ell)] = {"tau": st["tau"], "midpoint_leakage_deg": deg_ml}

    pos5 = Poseidon31(r_f=4, r_p=5, mds_type=mds_type)
    st5 = build_icml_setup(pos5, 8, mds_type)
    ns5 = _nullspace([[m_pows[r + 1][0][c] for c in range(7)] for r in range(5)], p)
    assert len(ns5) == 2
    v5 = [(ns5[0][i] + 2 * ns5[1][i]) % p for i in range(7)]
    w0_5 = [rng.randrange(p) for _ in range(7)]
    _assert_exact_degree(
        lambda t: (_perm(pos5, st5["eval_pair"]([(w0_5[i] + t * v5[i]) % p for i in range(7)], 1)[0])[0]
                   - _perm(pos5, st5["eval_pair"]([(w0_5[i] + t * v5[i]) % p for i in range(7)], 1)[1])[0]) % p,
        8, p,
    )
    mu_A5, d1_5 = st5["mu_A"], st5["delta1_hat"]
    mid_A_post = [0] * 7 + [(pow(mu_A5[i], 3, p) + 3 * mu_A5[i] * pow(d1_5[i], 2, p)) % p for i in range(7, T)]
    mat_5x8 = [
        [m_pows[r + 1][0][i] for i in range(7)] + [sum(m_pows[r + 1][0][i] * mid_A_post[i] for i in range(7, T)) % p]
        for r in range(5)
    ]
    ns_5x8 = _nullspace(mat_5x8, p)
    assert len(ns_5x8) == 3
    b_lam = next(b for b in ns_5x8 if b[7] != 0)
    b_oth = next(b for b in ns_5x8 if b is not b_lam)
    vec8 = [(b_lam[j] + b_oth[j]) % p for j in range(8)] if (b_lam[7] + b_oth[7]) % p != 0 else b_lam
    v_w, v_lam = vec8[:7], vec8[7]
    w0_q = [rng.randrange(p) for _ in range(7)]
    lam0 = rng.randrange(1, p)
    while any((lam0 + t * v_lam) % p == 0 for t in range(250)):
        lam0 = (lam0 + 1) % p or 1
    xz, yz = st5["eval_pair"](w0_q, 0)
    assert (_perm(pos5, xz)[0] - _perm(pos5, yz)[0]) % p == 0

    def _fn_quot(t: int) -> int:
        lam_cap = (lam0 + t * v_lam) % p
        xt, yt = st5["eval_pair"]([(w0_q[i] + t * v_w[i]) % p for i in range(7)], pow(lam_cap, ALPHA_INV, p))
        return ((_perm(pos5, xt)[0] - _perm(pos5, yt)[0]) * pow(lam_cap, -1, p)) % p

    _assert_exact_degree(_fn_quot, 8, p)

    pos8 = Poseidon31(r_f=4, r_p=8, mds_type=mds_type)
    st8 = build_icml_setup(pos8, 8, mds_type)
    ns8 = _nullspace([[m_pows[r + 1][0][c] for c in range(7)] for r in range(6)], p)
    assert len(ns8) == 1
    v8, xs72, witness = ns8[0], list(range(73)), None
    for trial in range(25):
        w0_8 = [rng.randrange(p) for _ in range(7)]
        ys72 = []
        for tv in xs72:
            xt, yt = st8["eval_pair"]([(w0_8[i] + tv * v8[i]) % p for i in range(7)])
            ys72.append((_perm(pos8, xt)[0] - _perm(pos8, yt)[0]) % p)
        roots = _roots_over_gfp(newton_to_monomial(xs72, ys72, p), p)
        if roots:
            t_star = int(roots[0])
            wx, wy = st8["eval_pair"]([(w0_8[i] + t_star * v8[i]) % p for i in range(7)])
            assert wx[:8] == wy[:8]
            ver = verify_compression_collision(wx, wy, 4, 8, 1, mds_type=mds_type, seeded=False)
            assert ver["passed"] is True
            witness = {
                "type": "compression_collision",
                "label": f"A2_icml_{mds_type}_rf4_rp8_out1",
                "mds_type": mds_type, "seeded": False, "r_f": 4, "r_p": 8, "out_len": 1,
                "ell": 8, "s": 6, "degree": 72, "trial": trial, "t_star": t_star,
                "x": [int(v) for v in wx], "y": [int(v) for v in wy], "verification": ver,
            }
            break
    assert witness is not None
    res = {
        "mds_type": mds_type, "invariant_1_ranks": True, "invariant_2_bridge_degrees": True,
        "invariant_3_icml": ell_summaries, "lambda_quotient_deg8": True,
        "witness_trial": witness["trial"], "witness_passed": True,
    }
    return res, witness


def main() -> int:
    mds_results, records = {}, []
    for idx, mds_type in enumerate(("cauchy", "plonky3")):
        res, wit = run_mds_suite(mds_type, seed=20260401 + idx * 997)
        mds_results[mds_type] = res
        records.append(wit)
        print(f"[{mds_type}] all invariants OK | witness (4,8,1) found on trial={wit['trial']} t*={wit['t_star']}")

    out_res = REPO_ROOT / "r01" / "results" / "a2_icml.json"
    out_wit = REPO_ROOT / "r01" / "witnesses" / "collisions_rf4_icml.json"
    out_res.parent.mkdir(parents=True, exist_ok=True)
    out_wit.parent.mkdir(parents=True, exist_ok=True)
    out_res.write_text(json.dumps({"passed": True, "prime": KOALABEAR_P, "results": mds_results}, indent=2) + "\n")
    out_wit.write_text(json.dumps({"records": records}, indent=2) + "\n")
    print(f"Wrote {out_res.relative_to(REPO_ROOT)} and {out_wit.relative_to(REPO_ROOT)} ({len(records)} witnesses).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
