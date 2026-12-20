from __future__ import annotations

import argparse
import json
import random
import re
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from verifier.verify_poseidon31 import (
    ALPHA_INV,
    KOALABEAR_P,
     T,
    Poseidon31,
    invert_matrix,
    verify_compression_collision,
)

C_SOLVER = Path(__file__).resolve().parent / "sign_mitm_solver"


def _get_mds_inv(pos: Poseidon31) -> list[list[int]]:
    mds_inv = getattr(pos, "mds_inv", None)
    if mds_inv is not None:
        return mds_inv
    try:
        return invert_matrix(pos.mds, KOALABEAR_P)
    except TypeError:
        return invert_matrix(pos.mds)


def _get_rc(pos: Poseidon31) -> list[list[int]]:
    raw = getattr(pos, "rc", None)
    if raw is None:
        raw = getattr(pos, "round_constants")
    if raw and isinstance(raw[0], int):
        return [list(raw[i : i + T]) for i in range(0, len(raw), T)]
    return [list(row[:T]) for row in raw]


def mat_mul(A: list[list[int]], B: list[list[int]], p: int = KOALABEAR_P) -> list[list[int]]:
    k, n = len(B), len(B[0])
    Bt = list(zip(*B))
    return [[sum(row[t] * Bt[j][t] for t in range(k)) % p for j in range(n)] for row in A]


def mat_vec(M: list[list[int]], v: list[int], p: int = KOALABEAR_P) -> list[int]:
    return [sum(row[j] * v[j] for j in range(len(v))) % p for row in M]


def rref_and_nullspace(
    rows: list[list[int]], ncols: int, p: int = KOALABEAR_P
) -> tuple[int, list[int], list[list[int]], list[list[int]]]:
    mat = [[val % p for val in row] for row in rows]
    nrows = len(mat)
    piv_cols: list[int] = []
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        piv = next((i for i in range(r, nrows) if mat[i][c] != 0), -1)
        if piv == -1:
            continue
        if piv != r:
            mat[r], mat[piv] = mat[piv], mat[r]
        inv = pow(mat[r][c], p - 2, p)
        mat[r] = [(val * inv) % p for val in mat[r]]
        for i in range(nrows):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                mat[i] = [(mat[i][j] - fac * mat[r][j]) % p for j in range(ncols)]
        piv_cols.append(c)
        r += 1

    piv_set = set(piv_cols)
    null_basis: list[list[int]] = []
    for fc in range(ncols):
        if fc in piv_set:
            continue
        vec = [0] * ncols
        vec[fc] = 1
        for idx, pc in enumerate(piv_cols):
            vec[pc] = (-mat[idx][fc]) % p
        null_basis.append(vec)
    return len(piv_cols), piv_cols, mat, null_basis


def legendre_ok(a: int, p: int = KOALABEAR_P) -> bool:
    a %= p
    return a == 0 or pow(a, (p - 1) // 2, p) == 1


def sqrt_mod_p(a: int, p: int = KOALABEAR_P) -> int:
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        raise ValueError(f"{a} is a quadratic non-residue mod {p}")
    q, s = p - 1, 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    g = 2
    while pow(g, (p - 1) // 2, p) != p - 1:
        g += 1
    m = s
    c = pow(g, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    assert (r * r) % p == a % p
    return r


def invert_from_last_full_input(
    pos: Poseidon31, X2: list[int], Y2: list[int]
) -> tuple[list[int], list[int]]:
    assert pos.r_f == 2
    p = getattr(pos, "p", KOALABEAR_P)
    alpha_inv = getattr(pos, "alpha_inv", ALPHA_INV)
    mds_inv = _get_mds_inv(pos)
    rc = _get_rc(pos)
    last_r = pos.r_f + pos.r_p - 1

    def _inv_state(state: list[int]) -> list[int]:
        s = [(state[i] - rc[last_r][i]) % p for i in range(16)]
        for r in range(pos.r_p, 0, -1):
            s = mat_vec(mds_inv, s, p)
            s[0] = pow(s[0], alpha_inv, p)
            s = [(s[i] - rc[r][i]) % p for i in range(16)]
        s = mat_vec(mds_inv, s, p)
        s = [pow(v, alpha_inv, p) for v in s]
        s = [(s[i] - rc[0][i]) % p for i in range(16)]
        return s

    return _inv_state(X2), _inv_state(Y2)


def _mds_powers(M: list[list[int]], max_exp: int, p: int) -> list[list[list[int]]]:
    ident = [[1 if i == j else 0 for j in range(16)] for i in range(16)]
    pows = [ident]
    for _ in range(max_exp):
        pows.append(mat_mul(pows[-1], M, p))
    return pows


def _output_cancel_system(
    M: list[list[int]], Delta_out: list[int], out_len: int, p: int
) -> tuple[int, list[int], list[int], list[list[int]], list[int]]:
    aug: list[list[int]] = []
    for a in range(out_len):
        c_row = [(3 * M[a][i] * Delta_out[i]) % p for i in range(16)]
        d_val = (-sum(M[a][i] * pow(Delta_out[i], 3, p) for i in range(16))) % p
        aug.append(c_row + [d_val])
    rank, piv_cols, rref_rows, _ = rref_and_nullspace(aug, 17, p)
    piv_set = set(piv_cols)
    free_cols = [c for c in range(16) if c not in piv_set]
    b = [rref_rows[j][16] % p for j in range(rank)]
    A = [[(-rref_rows[j][fc]) % p for fc in free_cols] for j in range(rank)]
    return rank, piv_cols, free_cols, A, b


def solve_m0(mds_type: str, out_len: int) -> dict:
    t0 = time.perf_counter()
    p = KOALABEAR_P
    r_f, r_p = 2, 15 - out_len
    pos = Poseidon31(r_f=r_f, r_p=r_p, mds_type=mds_type)
    M, M_inv = pos.mds, _get_mds_inv(pos)
    m_pows = _mds_powers(M, r_p, p)

    eqs = [list(M_inv[a]) for a in range(out_len)] + [list(m_pows[r][0]) for r in range(r_p)]
    rank, _, _, null_basis = rref_and_nullspace(eqs, 16, p)
    assert rank == 15 and len(null_basis) == 1
    Delta_out = mat_vec(m_pows[r_p], null_basis[0], p)

    c_rank, piv_cols, free_cols, A, b = _output_cancel_system(M, Delta_out, out_len, p)
    assert 16 not in piv_cols
    rng = random.Random(1000 + out_len)
    trials = 0
    while True:
        trials += 1
        y_free = [rng.randrange(p) for _ in free_cols]
        z_free = [(yf * yf) % p for yf in y_free]
        z_piv = [
            (b[j] + sum(A[j][k] * z_free[k] for k in range(len(free_cols)))) % p
            for j in range(c_rank)
        ]
        if all(legendre_ok(zp, p) for zp in z_piv):
            y_piv = [sqrt_mod_p(zp, p) for zp in z_piv]
            break

    Y = [0] * 16
    for j, c in enumerate(piv_cols):
        Y[c] = y_piv[j]
    for k, c in enumerate(free_cols):
        Y[c] = y_free[k]
    X2 = [(Y[i] + Delta_out[i]) % p for i in range(16)]
    Y2 = [(Y[i] - Delta_out[i]) % p for i in range(16)]
    x, y = invert_from_last_full_input(pos, X2, Y2)
    assert verify_compression_collision(
        x, y, 2, r_p, out_len, mds_type=mds_type, seeded=False
    )["passed"] is True
    return {
        "type": "compression_collision",
        "label": f"A1_m0_{mds_type}_rf2_rp{r_p}_out{out_len}",
        "x": x,
        "y": y,
        "r_f": 2,
        "r_p": r_p,
        "out_len": out_len,
        "mds_type": mds_type,
        "seeded": False,
        "solver_stats": {"method": "m0", "trials": trials, "elapsed_sec": round(time.perf_counter() - t0, 6)},
    }


def _extract_y_signed(
    stdout: str, p: int, out_len: int, A: list[list[int]], b: list[int], inv_perm: list[int], rhs: int
) -> list[int] | None:
    n_free = 16 - out_len

    def _valid(cand: list[int]) -> bool:
        ys = [v % p for v in cand]
        if sum(inv_perm[i] * ys[i] for i in range(16)) % p != rhs:
            return False
        zf = [(ys[out_len + k] * ys[out_len + k]) % p for k in range(n_free)]
        return all(
            (ys[j] * ys[j]) % p == (b[j] + sum(A[j][k] * zf[k] for k in range(n_free))) % p
            for j in range(out_len)
        )

    for line in reversed(stdout.splitlines()):
        nums = [int(tok) for tok in re.findall(r"-?\d+", line)]
        if len(nums) >= 16 and _valid(nums[-16:]):
            return [v % p for v in nums[-16:]]
    all_nums = [int(tok) for tok in re.findall(r"-?\d+", stdout)]
    for idx in range(len(all_nums) - 15):
        if _valid(all_nums[idx : idx + 16]):
            return [v % p for v in all_nums[idx : idx + 16]]
    return None


def solve_m1_sign_mitm(mds_type: str, out_len: int) -> dict:
    t0 = time.perf_counter()
    p = KOALABEAR_P
    r_f, r_p, r = 2, 16 - out_len, 15 - out_len
    pos = Poseidon31(r_f=r_f, r_p=r_p, mds_type=mds_type)
    M, M_inv, rc = pos.mds, _get_mds_inv(pos), _get_rc(pos)
    m_pows = _mds_powers(M, r, p)

    eqs = [list(M_inv[a]) for a in range(out_len)] + [list(m_pows[j][0]) for j in range(r)]
    rank, _, _, null_basis = rref_and_nullspace(eqs, 16, p)
    assert rank == 15 and len(null_basis) == 1
    base_dr = mat_vec(m_pows[r], null_basis[0], p)
    assert base_dr[0] != 0

    c_last = rc[1 + r_p]
    target_rhs = sum(M_inv[0][i] * c_last[i] for i in range(16)) % p
    seed, max_iters, n_free = 424242 + out_len, 120000000, 16 - out_len

    for alpha in range(1, 64):
        delta_r = [(alpha * val) % p for val in base_dr]
        assert delta_r[0] != 0
        post = list(delta_r)
        post[0] = (post[0] + pow(delta_r[0], 3, p) - delta_r[0]) % p
        Delta_out = mat_vec(M, post, p)
        c_rank, piv_cols, free_cols, A, b = _output_cancel_system(M, Delta_out, out_len, p)
        if c_rank != out_len or piv_cols[-1] >= 16:
            continue
        inv_row0_perm = [M_inv[0][c] for c in piv_cols + free_cols]
        stdin_str = "\n".join([
            f"{p} {out_len} {n_free}",
            *(" ".join(str(x) for x in row) for row in A),
            " ".join(str(x) for x in b),
            " ".join(str(x) for x in inv_row0_perm),
            f"{target_rhs}\n{seed} {max_iters}\n",
        ])
        try:
            proc = subprocess.run([str(C_SOLVER)], input=stdin_str, text=True, capture_output=True, check=True)
        except subprocess.CalledProcessError:
            continue
        y_signed = _extract_y_signed(proc.stdout, p, out_len, A, b, inv_row0_perm, target_rhs)
        if y_signed is None:
            continue
        Y = [0] * 16
        for idx, c in enumerate(piv_cols + free_cols):
            Y[c] = y_signed[idx]
        X2 = [(Y[i] + Delta_out[i]) % p for i in range(16)]
        Y2 = [(Y[i] - Delta_out[i]) % p for i in range(16)]
        x, y = invert_from_last_full_input(pos, X2, Y2)
        assert verify_compression_collision(
            x, y, 2, r_p, out_len, mds_type=mds_type, seeded=False
        )["passed"] is True
        return {
            "type": "compression_collision",
            "label": f"A1_m1_sign_mitm_{mds_type}_rf2_rp{r_p}_out{out_len}",
            "x": x,
            "y": y,
            "r_f": 2,
            "r_p": r_p,
            "out_len": out_len,
            "mds_type": mds_type,
            "seeded": False,
            "solver_stats": {"method": "m1_sign_mitm", "alpha": alpha, "seed": seed, "elapsed_sec": round(time.perf_counter() - t0, 6)},
        }
    raise RuntimeError(f"sign_mitm_solver failed for mds={mds_type}, out_len={out_len}")


def verify_active_bridge_ranks(mds_type: str) -> dict:
    p = KOALABEAR_P
    pos = Poseidon31(r_f=2, r_p=8, mds_type=mds_type)
    M, M_inv = pos.mds, _get_mds_inv(pos)
    m_pows = _mds_powers(M, 16, p)
    cases: list[dict] = []
    for out_len in (9, 8):
        for m in (0, 1, 2, 3, 4):
            k1, k2 = 15 - out_len, m
            r_p = k1 + m + k2
            rows = [list(M_inv[a]) + [0] * m for a in range(out_len)]
            rows += [list(m_pows[t][0]) + [0] * m for t in range(k1)]
            for s in range(k2):
                d_coeffs = [m_pows[m + s - j][0][0] for j in range(m)]
                rows.append(list(m_pows[k1 + m + s][0]) + d_coeffs)
            rank, _, _, null_basis = rref_and_nullspace(rows, 16 + m, p)
            assert rank == 15 + m and len(null_basis) == 1
            v = null_basis[0]
            delta0, d_jumps = v[:16], v[16:]
            in_diff = mat_vec(M_inv, delta0, p)
            input_ok = all(in_diff[a] == 0 for a in range(out_len))
            state = list(delta0)
            prefix_ok = True
            for _ in range(k1):
                prefix_ok = prefix_ok and (state[0] == 0)
                state = mat_vec(M, state, p)
            active_inputs: list[int] = []
            for j in range(m):
                active_inputs.append(state[0])
                state[0] = (state[0] + d_jumps[j]) % p
                state = mat_vec(M, state, p)
            suffix_ok = True
            for _ in range(k2):
                suffix_ok = suffix_ok and (state[0] == 0)
                state = mat_vec(M, state, p)
            active_ok = all(val != 0 for val in active_inputs)
            passed = (rank == 15 + m) and (len(null_basis) == 1) and input_ok and prefix_ok and active_ok and suffix_ok
            assert passed
            cases.append({"mds_type": mds_type, "out_len": out_len, "m": m, "r_p": r_p, "rank": rank, "null_dim": 1, "active_inputs": active_inputs, "passed": passed})
    return {"mds_type": mds_type, "passed": all(c["passed"] for c in cases), "cases": cases}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mds", choices=("cauchy", "plonky3", "both"), default="both")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--ranks-out", type=Path, default=None)
    args = ap.parse_args()

    mds_list = ("cauchy", "plonky3") if args.mds == "both" else (args.mds,)
    records: list[dict] = []
    rank_reports: list[dict] = []
    for mds_type in mds_list:
        rep = verify_active_bridge_ranks(mds_type)
        rank_reports.append(rep)
        print(f"[ranks] mds={mds_type}: {len(rep['cases'])}/10 bridge rank checks passed")
        for out_len in (9, 8):
            rec0 = solve_m0(mds_type, out_len)
            records.append(rec0)
            print(f"[m=0] {rec0['label']} verified ({rec0['solver_stats']['elapsed_sec']}s)")
            rec1 = solve_m1_sign_mitm(mds_type, out_len)
            records.append(rec1)
            print(f"[m=1] {rec1['label']} verified ({rec1['solver_stats']['elapsed_sec']}s)")

    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps({"records": records}, indent=2) + "\n", encoding="utf-8")
    if args.ranks_out is not None:
        args.ranks_out.parent.mkdir(parents=True, exist_ok=True)
        args.ranks_out.write_text(json.dumps({"results": rank_reports}, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
