#!/usr/bin/env python3
from __future__ import annotations

import heapq
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from r02.solvers.krylov_icml_core import build_krylov_icml
from r02.solvers.macaulay_dsol_probe import _extract_ft_polys, _poly_monic, _poly_rem
from verifier.verify_poseidon31 import KOALABEAR_P


def gb_wgrevlex_full(
    polys: list[dict[tuple[int, ...], int]],
    weights: tuple[int, ...],
    p: int,
    d_cap: int | None = None,
) -> dict:
    n_vars = len(weights)
    wkey = lambda e: (
        sum(weights[i] * e[i] for i in range(n_vars)),
        tuple(-e[r] for r in reversed(range(n_vars))),
    )
    G: list[dict[tuple[int, ...], int]] = []
    lms: list[tuple[int, ...]] = []
    heap: list[tuple[int, int, int]] = []
    done: set[tuple[int, int]] = set()

    def _push(j: int) -> None:
        lj = lms[j]
        for i in range(j):
            li = lms[i]
            if any(li[m] and lj[m] for m in range(n_vars)):
                wdeg = sum(weights[m] * max(li[m], lj[m]) for m in range(n_vars))
                heapq.heappush(heap, (wdeg, i, j))
            else:
                done.add((i, j))

    for f in polys:
        r = _poly_rem(f, G, lms, wkey, p)
        if r:
            r = _poly_monic(r, wkey, p)
            G.append(r)
            lms.append(max(r, key=wkey))
            _push(len(G) - 1)

    max_spoly_deg = 0
    max_useful_spoly_deg = 0
    zero_pairs_above_cap = 0
    active_pairs_above_cap = 0
    chain_skipped = 0

    while heap:
        wdeg_lcm, i, j = heapq.heappop(heap)
        if (i, j) in done:
            continue
        li, lj = lms[i], lms[j]
        lcm = tuple(max(li[m], lj[m]) for m in range(n_vars))
        skipped = False
        for k in range(len(G)):
            if k == i or k == j:
                continue
            lk = lms[k]
            if all(lk[m] <= lcm[m] for m in range(n_vars)):
                p1 = (i, k) if i < k else (k, i)
                p2 = (j, k) if j < k else (k, j)
                if p1 in done and p2 in done:
                    skipped = True
                    break
        done.add((i, j))
        if skipped:
            chain_skipped += 1
            continue

        max_spoly_deg = max(max_spoly_deg, wdeg_lcm)
        si = tuple(lcm[m] - li[m] for m in range(n_vars))
        sj = tuple(lcm[m] - lj[m] for m in range(n_vars))
        sp = {tuple(e[m] + si[m] for m in range(n_vars)): c for e, c in G[i].items() if e != li}
        for e, c in G[j].items():
            if e != lj:
                te = tuple(e[m] + sj[m] for m in range(n_vars))
                nv = (sp.get(te, 0) - c) % p
                if nv:
                    sp[te] = nv
                else:
                    sp.pop(te, None)

        r = _poly_rem(sp, G, lms, wkey, p)
        if r:
            max_useful_spoly_deg = max(max_useful_spoly_deg, wdeg_lcm)
            if d_cap is not None and wdeg_lcm > d_cap:
                active_pairs_above_cap += 1
            r = _poly_monic(r, wkey, p)
            G.append(r)
            lms.append(max(r, key=wkey))
            _push(len(G) - 1)
        elif d_cap is not None and wdeg_lcm > d_cap:
            zero_pairs_above_cap += 1

    keep = [
        i for i, lm in enumerate(lms)
        if not any(o != i and all(lm[m] >= lms[o][m] for m in range(n_vars)) for o in range(len(lms)))
    ]
    min_G, min_lms = [G[i] for i in keep], [lms[i] for i in keep]
    red_G = [
        _poly_monic(_poly_rem(g, min_G[:i] + min_G[i + 1 :], min_lms[:i] + min_lms[i + 1 :], wkey, p), wkey, p)
        for i, g in enumerate(min_G)
    ]
    red_lms = [max(g, key=wkey) for g in red_G]
    return {
        "G": red_G,
        "lms": red_lms,
        "wkey": wkey,
        "max_spoly_deg": max_spoly_deg,
        "max_useful_spoly_deg": max_useful_spoly_deg,
        "max_gb_deg": max(wkey(lm)[0] for lm in red_lms),
        "gb_size": len(red_G),
        "zero_pairs_above_cap": zero_pairs_above_cap,
        "active_pairs_above_cap": active_pairs_above_cap,
        "chain_skipped": chain_skipped,
    }


def main() -> int:
    p = KOALABEAR_P
    slices = [
        ("(2,8,1)", 8, (0, 1), (1, 1), 9),
        ("(2,7,1)", 7, (0, 7), (1, 3), 9),
        ("(2,8,1)", 8, (0, 1, 2), (1, 1, 1), 12),
        ("(2,7,1)", 7, (0, 1, 7), (1, 1, 3), 12),
    ]
    report: dict = {"all_passed": True, "mds": {}}

    for mds_type in ("cauchy", "plonky3"):
        kr_map = {7: build_krylov_icml(2, 7, 1, mds_type), 8: build_krylov_icml(2, 8, 1, mds_type)}
        mds_out = {}
        for label, r_p, var_idx, weights, cap in slices:
            n_vars = len(weights)
            polys_u = _extract_ft_polys(kr_map[r_p], var_idx)
            polys_top = []
            for f in polys_u:
                ft = {e: c for e, c in f.items() if sum(weights[m] * e[m] for m in range(n_vars)) == 6}
                assert ft
                fz = {}
                for e, c in ft.items():
                    assert all(e[m] % 3 == 0 for m in range(n_vars) if weights[m] == 1)
                    ez = tuple(e[m] // 3 if weights[m] == 1 else e[m] for m in range(n_vars))
                    fz[ez] = c
                polys_top.append(fz)

            gz = gb_wgrevlex_full(polys_top, (1,) * n_vars, p)
            gu = gb_wgrevlex_full(polys_u, weights, p, d_cap=cap)
            phi_lms = {tuple(lm[m] * 3 if weights[m] == 1 else lm[m] for m in range(n_vars)) for lm in gz["lms"]}

            assert set(gu["lms"]) == phi_lms, f"LT mismatch on {mds_type} {label} {var_idx}"
            assert gu["max_gb_deg"] == cap and gu["max_useful_spoly_deg"] == cap
            assert gu["active_pairs_above_cap"] == 0

            key = f"{label}_u{'_'.join(str(x) for x in var_idx)}"
            mds_out[key] = {
                "weights": list(weights),
                "d_cap": cap,
                "max_spoly_deg": gu["max_spoly_deg"],
                "max_useful_spoly_deg": gu["max_useful_spoly_deg"],
                "max_gb_deg": gu["max_gb_deg"],
                "gb_size": gu["gb_size"],
                "zero_pairs_above_cap": gu["zero_pairs_above_cap"],
                "active_pairs_above_cap": gu["active_pairs_above_cap"],
                "chain_skipped": gu["chain_skipped"],
                "lt_equals_phi_lt_gz": True,
                "lms_u": [list(e) for e in sorted(gu["lms"])],
            }
        report["mds"][mds_type] = mds_out

    out_path = ROOT / "r03" / "results" / "f5_koszul_probe.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "all_passed": True,
        "cauchy_zero_pairs": {k: v["zero_pairs_above_cap"] for k, v in report["mds"]["cauchy"].items()},
        "plonky3_zero_pairs": {k: v["zero_pairs_above_cap"] for k, v in report["mds"]["plonky3"].items()},
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
