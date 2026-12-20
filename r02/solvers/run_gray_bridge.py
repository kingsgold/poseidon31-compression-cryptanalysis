#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import random
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from r01.solvers.active_bridge_collision import (
    _get_mds_inv,
    _get_rc,
    _mds_powers,
    invert_from_last_full_input,
    legendre_ok,
    mat_mul,
    mat_vec,
    rref_and_nullspace,
    sqrt_mod_p,
)
from verifier.verify_poseidon31 import (
    ALPHA_INV,
    KOALABEAR_P,
    T,
    Poseidon31,
    invert_matrix,
    verify_compression_collision,
)

TARGETS: dict[str, tuple[int, int, str, int]] = {
    "289_cauchy": (8, 9, "cauchy", 0x289C0001),
    "289_plonky3": (8, 9, "plonky3", 0x28900002),
    "298_cauchy": (9, 8, "cauchy", 0x29800003),
    "298_plonky3": (9, 8, "plonky3", 0x29800004),
}


def build_gray_bridge_params(r_p: int, ell: int, mds_type: str, seed_base: int) -> dict:
    p = KOALABEAR_P
    assert T == 16 and r_p + ell == 17
    r = 15 - ell
    pos = Poseidon31(r_f=2, r_p=r_p, mds_type=mds_type)
    M, M_inv, rc = pos.mds, _get_mds_inv(pos), _get_rc(pos)
    m_pows = _mds_powers(M, r + 3, p)
    M_inv2 = mat_mul(M_inv, M_inv, p)

    rows = [[*M_inv[i][:T], 0] for i in range(ell)]
    rows += [[*m_pows[k][0][:T], 0] for k in range(r)]
    rows.append([*m_pows[r + 1][0][:T], M[0][0] % p])
    rk, _, _, ns = rref_and_nullspace(rows, 17, p)
    assert rk == 16 and len(ns) == 1
    v_base, d0_base = ns[0][:T], ns[0][T]

    a0 = mat_vec(m_pows[r], v_base, p)[0]
    assert a0 != 0
    inv_a0, inv_3 = pow(a0, -1, p), pow(3, -1, p)
    base_df = [(mat_vec(m_pows[r + 2], v_base, p)[i] + d0_base * m_pows[2][i][0]) % p for i in range(T)]

    alpha = 1
    while True:
        rhs = (((a0 + d0_base) * inv_a0 - (alpha * a0) ** 2) * inv_3) % p
        Delta_final = [(alpha * d) % p for d in base_df]
        if rhs != 0 and legendre_ok(rhs, p) and all(d != 0 for d in Delta_final):
            break
        alpha += 1
        assert alpha < p

    mu0 = sqrt_mod_p(rhs, p)
    nu0 = (mu0 * (mu0**2 + 3 * (alpha * a0) ** 2)) % p
    c_r1, c_last = rc[1 + r + 1], rc[1 + r_p]
    c_term = mat_vec(M_inv, c_r1, p)[0]
    tgt_plus, tgt_minus = (c_term + nu0) % p, (c_term - nu0) % p

    H = [[(6 * M[r_i][j] * Delta_final[j]) % p for j in range(T)] for r_i in range(ell)]
    rhs_H = [(-sum(M[r_i][j] * 2 * pow(Delta_final[j], 3, p) for j in range(T))) % p for r_i in range(ell)]
    H_dep_inv = invert_matrix([row[:ell] for row in H], p)
    b_vec = mat_vec(H_dep_inv, rhs_H, p)
    A_mat = mat_mul(H_dep_inv, [[(-c) % p for c in row[ell:]] for row in H], p)

    rng = random.Random(seed_base)
    w_r = [nu0] + [rng.randrange(p) for _ in range(T - 1)]
    u_r1 = [(mv + cv) % p for mv, cv in zip(mat_vec(M, w_r, p), c_r1)]
    Y_p = mat_vec(M, [pow(u_r1[0], 3, p), *u_r1[1:]], p)
    s1, s2 = mat_vec(M_inv, Y_p, p)[0], mat_vec(M_inv2, Y_p, p)[0]
    assert (s2 + M_inv[0][0] * (pow(s1, ALPHA_INV, p) - s1)) % p == tgt_plus
    X2_u = [(Y_p[i] + c_last[i] + Delta_final[i]) % p for i in range(T)]
    Y2_u = [(Y_p[i] + c_last[i] - Delta_final[i]) % p for i in range(T)]
    xu, yu = invert_from_last_full_input(pos, X2_u, Y2_u)
    assert xu != yu and xu[:ell] == yu[:ell]

    return {
        "pos": pos, "r_p": r_p, "ell": ell, "r": r, "mds_type": mds_type,
        "seed_base": seed_base, "alpha": alpha, "M": M, "M_inv": M_inv, "M_inv2": M_inv2,
        "Delta_final": Delta_final, "mu0": mu0, "nu0": nu0, "c_r1": c_r1, "c_last": c_last,
        "tgt_plus": tgt_plus, "tgt_minus": tgt_minus, "b_vec": b_vec, "A_mat": A_mat,
    }


def write_param_file(path: Path, prm: dict) -> None:
    fmt = lambda seq: " ".join(str(x) for x in seq)
    ell = prm["ell"]
    free_cnt = T - ell
    lines = [
        f"{ell} {free_cnt} {prm['seed_base']}",
        f"{prm['M_inv'][0][0]} {prm['tgt_plus']} {prm['tgt_minus']}",
        fmt(prm["c_last"]),
        fmt(prm["M_inv"][0]),
        fmt(prm["M_inv2"][0]),
        fmt(prm["b_vec"]),
        *[fmt(row) for row in prm["A_mat"]],
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_solver_slice(param_path: Path, start_block: int, num_blocks: int) -> tuple[dict | None, dict, float]:
    cmd = [
        "./tools/run_guarded.sh", "--mode", "vmem", "--timeout", "85", "--mem-mb", "512",
        "--", "r02/solvers/gray_bridge_solver",
        "--param", str(param_path), "--start-block", str(start_block), "--num-blocks", str(num_blocks),
    ]
    t0 = time.monotonic()
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)
    wall_s = time.monotonic() - t0
    hit, stats, saw_marker = None, {}, False
    for line in proc.stdout.splitlines():
        s = line.strip()
        if s.startswith("HIT "):
            hit = json.loads(s[4:].strip())
            stats = hit
            saw_marker = True
            break
        if s.startswith("MISS "):
            stats = json.loads(s[5:].strip())
            saw_marker = True
    if proc.returncode == 124 and hit is None:
        return None, {"timeout": True}, wall_s
    if proc.returncode != 0 and hit is None:
        raise RuntimeError(f"Solver failed (rc={proc.returncode}): {(proc.stderr or proc.stdout).strip()}")
    if not saw_marker:
        raise RuntimeError(f"Missing HIT/MISS marker in solver stdout: {proc.stdout.strip()}")
    return hit, stats, wall_s


def invert_hit(tag: str, prm: dict, hit: dict, total_tested: int, total_c_s: float) -> dict:
    p, ell, M, D = KOALABEAR_P, prm["ell"], prm["M"], prm["Delta_final"]
    Y_eps = [int(v) % p for v in hit["Y_eps"]]
    assert len(Y_eps) == T
    assert all(
        sum(M[r_i][j] * 2 * D[j] * (3 * Y_eps[j] ** 2 + D[j] ** 2) for j in range(T)) % p == 0
        for r_i in range(ell)
    )
    X2 = [(Y_eps[i] + D[i]) % p for i in range(T)]
    Y2 = [(Y_eps[i] - D[i]) % p for i in range(T)]
    x, y = invert_from_last_full_input(prm["pos"], X2, Y2)
    res = verify_compression_collision(x, y, r_f=2, r_p=prm["r_p"], out_len=ell, mds_type=prm["mds_type"])
    assert res["passed"] is True
    rec = {
        "target": tag, "name": tag, "type": "compression_collision",
        "r_f": 2, "r_p": prm["r_p"], "out_len": ell, "mds_type": prm["mds_type"],
        "seed_base": prm["seed_base"], "alpha": prm["alpha"],
        "tested": total_tested, "c_elapsed_s": round(total_c_s, 3),
        "rate_mcps": round(total_tested / max(total_c_s, 1e-6) / 1e6, 3),
        "hx": [int(v) for v in res["hx"]],
        "x": [int(v) for v in x], "y": [int(v) for v in y], "passed": True, "verification": res,
    }
    if "block" in hit:
        rec["block"] = hit["block"]
    if "mask" in hit:
        rec["mask"] = hit["mask"]
    if "sign_hit" in hit:
        rec["sign_hit"] = hit["sign_hit"]
    return rec


def solve_target(tag: str, args: argparse.Namespace) -> dict | None:
    prm = build_gray_bridge_params(*TARGETS[tag])
    param_path = ROOT / "r02" / "solvers" / f"_tmp_params_{tag}.txt"
    u64_mask = (1 << 64) - 1
    total_tested = 0
    total_c_s = 0.0
    try:
        write_param_file(param_path, prm)
        cur_block = args.start_block & u64_mask
        hit, stats, wall_s = run_solver_slice(param_path, cur_block, args.calibrate_blocks)
        if stats.get("timeout"):
            raise RuntimeError(f"Calibration slice timed out for {tag} (blocks={args.calibrate_blocks})")
        c_s = float(stats.get("elapsed_s", wall_s))
        tested = int(stats.get("tested", 0))
        total_tested += tested
        total_c_s += c_s
        rate = tested / max(c_s, 1e-6) / 1e6
        print(f"[CAL] {tag}: start={cur_block} blocks={args.calibrate_blocks} tested={tested} c_s={c_s:.3f}s wall={wall_s:.3f}s rate={rate:.2f}M/s", flush=True)
        if hit is not None:
            print(f"[HIT] {tag}: block={hit.get('block')} total_tested={total_tested} c_s={total_c_s:.2f}s", flush=True)
            return invert_hit(tag, prm, hit, total_tested, total_c_s)
        cur_block = (cur_block + args.calibrate_blocks) & u64_mask
        slice_s = max(1.0, min(float(args.slice_seconds), 68.0))
        raw_blocks = max(500, int(slice_s * args.calibrate_blocks / max(c_s, 0.05)))
        step = 1000 if raw_blocks >= 10000 else 100
        blocks_per_slice = max(500, (raw_blocks // step) * step)
        s_idx = 0
        timeouts = 0
        while s_idx < args.max_slices:
            hit, stats, wall_s = run_solver_slice(param_path, cur_block, blocks_per_slice)
            if stats.get("timeout"):
                timeouts += 1
                blocks_per_slice = max(500, blocks_per_slice // 2)
                print(f"[TIMEOUT] {tag}: start={cur_block} wall={wall_s:.2f}s halving blocks_per_slice={blocks_per_slice}", flush=True)
                if timeouts > 6:
                    raise RuntimeError(f"Repeated guard timeouts for {tag}")
                continue
            s_idx += 1
            c_s = float(stats.get("elapsed_s", wall_s))
            tested = int(stats.get("tested", 0))
            total_tested += tested
            total_c_s += c_s
            rate = tested / max(c_s, 1e-6) / 1e6
            print(f"[SLICE {s_idx}/{args.max_slices}] {tag}: start={cur_block} blocks={blocks_per_slice} next={(cur_block + blocks_per_slice) & u64_mask} c_s={c_s:.2f}s rate={rate:.2f}M/s total={total_tested/1e6:.1f}M", flush=True)
            if hit is not None:
                print(f"[HIT] {tag}: block={hit.get('block')} total_tested={total_tested} c_s={total_c_s:.2f}s", flush=True)
                return invert_hit(tag, prm, hit, total_tested, total_c_s)
            cur_block = (cur_block + blocks_per_slice) & u64_mask
        print(f"[MISS_ALL] {tag}: next_block={cur_block} total_tested={total_tested} c_s={total_c_s:.2f}s", flush=True)
        return None
    finally:
        param_path.unlink(missing_ok=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", default="all")
    ap.add_argument("--start-block", type=lambda s: int(s, 0), default=0)
    ap.add_argument("--max-slices", type=int, default=6)
    ap.add_argument("--slice-seconds", type=float, default=65.0)
    ap.add_argument("--calibrate-blocks", type=int, default=1000)
    ap.add_argument("--out", default="r02/witnesses/collisions_rf2_gray.json")
    ap.add_argument("--append", action="store_true")
    args = ap.parse_args()

    if not (0 <= args.start_block < (1 << 64)) or args.calibrate_blocks <= 0 or args.max_slices < 0:
        ap.error("Invalid block or slice arguments")
    tags = list(TARGETS) if args.targets.strip() == "all" else [t.strip() for t in args.targets.split(",") if t.strip()]
    if not tags or any(t not in TARGETS for t in tags):
        ap.error(f"Unknown target in {args.targets!r}; valid: {','.join(TARGETS)} or all")

    out_path = Path(args.out) if Path(args.out).is_absolute() else ROOT / args.out
    records: list[dict] = []
    if args.append and out_path.exists():
        prev = json.loads(out_path.read_text(encoding="utf-8"))
        records = [r for r in prev.get("records", []) if r.get("target") not in set(tags)]

    failed: list[str] = []
    for tag in tags:
        rec = solve_target(tag, args)
        if rec is None:
            failed.append(tag)
        else:
            records.append(rec)

    all_ok = not failed and bool(records) and all(r.get("passed") is True for r in records)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {"suite": "rf2_gray_bridge", "all_passed": all_ok, "count": len(records), "records": records}
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
