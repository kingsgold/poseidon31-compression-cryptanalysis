#!/usr/bin/env python3
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from verifier.verify_poseidon31 import SEED, T

WITNESS_FILES = [
    "r01/witnesses/collisions_rf2.json",
    "r01/witnesses/collisions_rf4_icml.json",
    "r01/witnesses/preimage_rf2_krylov.json",
    "r02/witnesses/collisions_krylov_icml_out2.json",
    "r02/witnesses/collisions_rf2_gray.json",
    "r03/witnesses/collisions_krylov_icml_gb_out3.json",
]


def export_all() -> None:
    vec = json.loads((ROOT / "verifier" / "official_vectors.json").read_text(encoding="utf-8"))
    kb_exp = [int(v) for v in vec["KB_EXPECTED_16"]]
    kb_rc_raw = vec["KB_ROUND_CONSTANTS_16"]
    kb_rc = [int(v) for row in kb_rc_raw for v in row] if isinstance(kb_rc_raw[0], list) else [int(v) for v in kb_rc_raw]
    t3_x = [int(v) for v in vec["T3_COLLISION_X"]]
    t3_y = [int(v) for v in vec["T3_COLLISION_Y"]]
    if len(t3_x) == T and t3_x[0] == SEED:
        t3_x, t3_y = t3_x[1:], t3_y[1:]
    assert len(kb_exp) == 16 and len(kb_rc) == 28 * 16 and len(t3_x) == 15 and len(t3_y) == 15

    vec_out = ROOT / "r03" / "release" / "official_plonky3_vec.txt"
    vec_out.parent.mkdir(parents=True, exist_ok=True)
    vec_out.write_text(
        "\n".join([
            " ".join(str(x) for x in kb_exp),
            " ".join(str(x) for x in kb_rc),
            " ".join(str(x) for x in t3_x),
            " ".join(str(x) for x in t3_y),
        ]) + "\n",
        encoding="utf-8",
    )

    lines = []
    count = 0
    for rel in WITNESS_FILES:
        data = json.loads((ROOT / rel).read_text(encoding="utf-8"))
        for rec in data["records"]:
            rtype = rec["type"]
            kind = "preimage" if rtype in ("preimage", "compression_preimage") else "collision"
            mds = rec.get("mds_type", "cauchy")
            r_f0 = rec.get("r_f0")
            r_f1 = rec.get("r_f1")
            r_f = rec.get("r_f", (r_f0 + r_f1) if (r_f0 is not None and r_f1 is not None) else None)
            if r_f0 is None:
                r_f0 = r_f // 2
            if r_f1 is None:
                r_f1 = r_f // 2
            r_p = int(rec["r_p"])
            out_len = int(rec["out_len"])
            seeded = 1 if rec.get("seeded", False) else 0
            x = [int(v) for v in rec["x"]]
            hx = rec.get("hx") or (rec.get("verification", {}).get("hx") if isinstance(rec.get("verification"), dict) else None) or []
            hx = [int(v) for v in hx][:out_len]
            if kind == "collision":
                second = [int(v) for v in rec["y"]]
            else:
                second = [int(v) for v in rec["target"]]
            lines.append(f"{kind} {mds} {r_f} {r_f0} {r_f1} {r_p} {out_len} {seeded} {len(x)} {len(hx)}")
            lines.append(" ".join(str(v) for v in x))
            lines.append(" ".join(str(v) for v in second))
            if hx:
                lines.append(" ".join(str(v) for v in hx))
            count += 1

    man_out = ROOT / "r03" / "release" / "all_witnesses_34.txt"
    man_out.write_text(f"{count}\n" + "\n".join(lines) + "\n", encoding="utf-8")
    print(f"Exported {count} witnesses to {man_out}")


if __name__ == "__main__":
    export_all()
