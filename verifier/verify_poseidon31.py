#!/usr/bin/env python3
from __future__ import annotations

import argparse
import inspect
import json
import math
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from ref_mds_matrix import (  # noqa: E402
    _check_minpoly,
    apply_mds,
    generate_circulant_mds_matrix,
    generate_mds_matrix,
    verify_mds_matrix as _ref_verify_mds,
)

KOALABEAR_P = 2130706433
ALPHA = 3
ALPHA_INV = 1420470955
T = 16
SEED = 0xC09DE4
PLONKY3_KB_FIRST_ROW_16 = [1, 1, 51, 1, 11, 17, 2, 1, 101, 63, 15, 2, 67, 22, 13, 3]
DEFAULT_VECTOR_PATH = _HERE / "official_vectors.json"

_APPLY_STATE_FIRST = next(iter(inspect.signature(apply_mds).parameters), "") in {
    "state",
    "vec",
    "vector",
    "x",
    "v",
}
_MDS_VERIFIED_CACHE: dict[tuple[int, tuple[tuple[int, ...], ...]], bool] = {}


def _is_int(val: object) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _mat_vec(mat: list[list[int]], vec: list[int], prime: int) -> list[int]:
    return apply_mds(vec, mat, prime) if _APPLY_STATE_FIRST else apply_mds(mat, vec, prime)


def validate_field_vector(vec: object, expected_len: int, prime: int = KOALABEAR_P, name: str = "vec") -> list[int]:
    if not isinstance(vec, (list, tuple)) or not _is_int(expected_len) or len(vec) != expected_len:
        raise ValueError(f"{name} must be a list/tuple of length {expected_len}")
    out: list[int] = []
    for idx, item in enumerate(vec):
        if not _is_int(item) or not (0 <= item < prime):
            raise ValueError(f"{name}[{idx}] out of field range [0, {prime - 1}]")
        out.append(item)
    return out


class GrainLFSR:
    def __init__(self, prime_bit_len: int, alpha: int, t: int, r_f: int, r_p: int) -> None:
        def _bits(val: int, width: int) -> list[int]:
            return [(val >> (width - 1 - i)) & 1 for i in range(width)]

        sbox_val = 0 if alpha == -1 else alpha
        self.prime_bit_len = prime_bit_len
        self.state: list[int] = (
            [1, 0, 1 if alpha == -1 else 0]
            + _bits(sbox_val, 5)
            + _bits(prime_bit_len, 10)
            + _bits(t, 10)
            + _bits(r_f, 10)
            + _bits(r_p, 10)
            + [1] * 32
        )
        for _ in range(160):
            self._clock()

    def _clock(self) -> int:
        s = self.state
        new_bit = s[0] ^ s[13] ^ s[23] ^ s[38] ^ s[51] ^ s[62]
        old = s[0]
        self.state = s[1:] + [new_bit]
        return old

    def get_field_element(self, prime: int) -> int:
        while True:
            val = 0
            for _ in range(self.prime_bit_len):
                val = (val << 1) | self._clock()
            if val < prime:
                return val


def invert_matrix(M: list[list[int]], prime: int) -> list[list[int]]:
    if not _is_int(prime) or prime <= 2 or not isinstance(M, (list, tuple)) or len(M) == 0:
        raise ValueError("Invalid matrix or prime")
    n = len(M)
    if any(not isinstance(row, (list, tuple)) or len(row) != n for row in M):
        raise ValueError("Matrix must be square")
    a = [[elem % prime for elem in row] for row in M]
    inv = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if a[r][col] != 0), -1)
        if piv == -1:
            raise ValueError("Singular matrix over GF(p)")
        a[col], a[piv] = a[piv], a[col]
        inv[col], inv[piv] = inv[piv], inv[col]
        inv_piv = pow(a[col][col], -1, prime)
        a[col] = [(x * inv_piv) % prime for x in a[col]]
        inv[col] = [(x * inv_piv) % prime for x in inv[col]]
        for row in range(n):
            if row != col and a[row][col] != 0:
                factor = a[row][col]
                a[row] = [(a[row][j] - factor * a[col][j]) % prime for j in range(n)]
                inv[row] = [(inv[row][j] - factor * inv[col][j]) % prime for j in range(n)]
    return inv


def verify_mds_strict(mds: object, prime: int = KOALABEAR_P) -> bool:
    if not _is_int(prime) or prime <= 2 or not isinstance(mds, (list, tuple)) or len(mds) < 2:
        return False
    t = len(mds)
    for row in mds:
        if not isinstance(row, (list, tuple)) or len(row) != t:
            return False
        if any(not _is_int(v) or not (0 <= v < prime) for v in row):
            return False
    key = (prime, tuple(tuple(r) for r in mds))
    if key in _MDS_VERIFIED_CACHE:
        return _MDS_VERIFIED_CACHE[key]
    try:
        invert_matrix(mds, prime)  # type: ignore[arg-type]
    except ValueError:
        _MDS_VERIFIED_CACHE[key] = False
        return False
    if any(mds[i][j] == 0 for i in range(t) for j in range(t)):
        _MDS_VERIFIED_CACHE[key] = False
        return False
    for r1 in range(t):
        for r2 in range(r1 + 1, t):
            for c1 in range(t):
                for c2 in range(c1 + 1, t):
                    if (mds[r1][c1] * mds[r2][c2] - mds[r1][c2] * mds[r2][c1]) % prime == 0:
                        _MDS_VERIFIED_CACHE[key] = False
                        return False
    ok = _ref_verify_mds([list(r) for r in mds], prime) is True
    _MDS_VERIFIED_CACHE[key] = ok
    return ok


def get_mds(mds_type: str, prime: int = KOALABEAR_P, t: int = T) -> list[list[int]]:
    if not _is_int(t) or t < 2:
        raise ValueError("t must be >= 2")
    if mds_type == "cauchy":
        return generate_mds_matrix(t, prime)
    if mds_type == "plonky3":
        if t != 16:
            raise ValueError("Plonky3 KoalaBear MDS requires t == 16")
        return generate_circulant_mds_matrix(PLONKY3_KB_FIRST_ROW_16, prime)
    raise ValueError(f"Unknown mds_type: {mds_type!r}")


class Poseidon31:
    def __init__(
        self,
        prime: int = KOALABEAR_P,
        alpha: int = ALPHA,
        t: int = T,
        r_f: int = 8,
        r_p: int = 20,
        rate: int | None = None,
        mds: list[list[int]] | None = None,
        mds_type: str = "cauchy",
        round_constants: list[int] | None = None,
        r_f0: int | None = None,
        r_f1: int | None = None,
    ) -> None:
        if not _is_int(prime) or prime <= 3:
            raise ValueError("Invalid prime")
        if (r_f0 is None) != (r_f1 is None):
            raise ValueError("Provide both r_f0 and r_f1, or neither")
        if r_f0 is None:
            if not _is_int(r_f) or r_f < 2 or r_f % 2 != 0:
                raise ValueError("r_f must be an even integer >= 2")
            r_f0 = r_f // 2
            r_f1 = r_f // 2
        else:
            if not _is_int(r_f0) or not _is_int(r_f1) or r_f0 < 1 or r_f1 < 1:
                raise ValueError("r_f0 and r_f1 must be integers >= 1")
            r_f = r_f0 + r_f1
        if not _is_int(r_p) or r_p < 0 or not _is_int(t) or t < 2:
            raise ValueError("Invalid r_p or t")
        if not _is_int(alpha) or alpha not in (3, -1):
            raise ValueError("alpha must be 3 or -1")
        if alpha == 3 and math.gcd(3, prime - 1) != 1:
            raise ValueError("gcd(3, prime - 1) != 1")
        if rate is not None and (not _is_int(rate) or not (1 <= rate < t)):
            raise ValueError("Invalid rate")
        self.prime, self.alpha, self.t, self.r_f, self.r_p, self.rate = prime, alpha, t, r_f, r_p, rate
        self.r_f0, self.r_f1 = r_f0, r_f1
        self.alpha_inv = (ALPHA_INV if prime == KOALABEAR_P else pow(3, -1, prime - 1)) if alpha == 3 else prime - 2
        total_rc = (r_f + r_p) * t
        if round_constants is None:
            lfsr = GrainLFSR(prime.bit_length(), alpha, t, r_f, r_p)
            self.round_constants = [lfsr.get_field_element(prime) for _ in range(total_rc)]
        elif (
            isinstance(round_constants, (list, tuple))
            and len(round_constants) == r_f + r_p
            and all(isinstance(r, (list, tuple)) for r in round_constants)
        ):
            self.round_constants = [x for r in round_constants for x in validate_field_vector(r, t, prime, "rc_row")]
        else:
            self.round_constants = validate_field_vector(round_constants, total_rc, prime, "round_constants")
        raw_mds = get_mds(mds_type, prime=prime, t=t) if mds is None else mds
        if not isinstance(raw_mds, (list, tuple)) or len(raw_mds) != t or not verify_mds_strict(raw_mds, prime):
            raise ValueError("MDS matrix failed strict verification")
        self.mds = [list(r) for r in raw_mds]
        self.mds_inv = invert_matrix(self.mds, prime)

    def _sbox(self, x: int) -> int:
        return pow(x, 3 if self.alpha == 3 else self.prime - 2, self.prime)

    def _sbox_inv(self, x: int) -> int:
        return pow(x, self.alpha_inv, self.prime)

    def permutation(self, state: list[int]) -> list[int]:
        s = validate_field_vector(state, self.t, self.prime, "state")
        r_f0, p, t, rc = self.r_f0, self.prime, self.t, self.round_constants
        for r in range(self.r_f + self.r_p):
            base = r * t
            s = [(s[i] + rc[base + i]) % p for i in range(t)]
            if r < r_f0 or r >= r_f0 + self.r_p:
                s = [self._sbox(x) for x in s]
            else:
                s[0] = self._sbox(s[0])
            s = _mat_vec(self.mds, s, p)
        return s

    def permutation_plus_linear(self, state: list[int]) -> list[int]:
        s = validate_field_vector(state, self.t, self.prime, "state")
        return self.permutation(_mat_vec(self.mds, s, self.prime))

    def inverse_permutation(self, state: list[int]) -> list[int]:
        s = validate_field_vector(state, self.t, self.prime, "state")
        r_f0, p, t, rc = self.r_f0, self.prime, self.t, self.round_constants
        for r in range(self.r_f + self.r_p - 1, -1, -1):
            s = _mat_vec(self.mds_inv, s, p)
            if r < r_f0 or r >= r_f0 + self.r_p:
                s = [self._sbox_inv(x) for x in s]
            else:
                s[0] = self._sbox_inv(s[0])
            base = r * t
            s = [(s[i] - rc[base + i]) % p for i in range(t)]
        return s

    def inverse_permutation_plus_linear(self, state: list[int]) -> list[int]:
        return _mat_vec(self.mds_inv, self.inverse_permutation(state), self.prime)

    def compression_mode_hash(self, inputs: list[int], out_length: int = T) -> list[int]:
        if not _is_int(out_length) or not (1 <= out_length <= self.t):
            raise ValueError("Invalid out_length")
        inp = validate_field_vector(inputs, self.t, self.prime, "inputs")
        perm = self.permutation(inp)
        return [(perm[i] + inp[i]) % self.prime for i in range(out_length)]

    def sponge_hash(self, inputs: list[int], out_length: int, rate: int = 8) -> list[int]:
        if not _is_int(out_length) or not (1 <= out_length <= self.t) or not _is_int(rate) or not (1 <= rate < self.t):
            raise ValueError("Invalid out_length or rate")
        if not isinstance(inputs, (list, tuple)) or len(inputs) == 0:
            raise ValueError("inputs must be non-empty")
        inp = validate_field_vector(inputs, len(inputs), self.prime, "inputs")
        state = [0] * self.t
        state[rate] = len(inp) % self.prime
        for off in range(0, len(inp), rate):
            for j, val in enumerate(inp[off : off + rate]):
                state[j] = (state[j] + val) % self.prime
            state = self.permutation(state)
        return state[:out_length]


def verify_compression_collision(
    x: list[int],
    y: list[int],
    r_f: int,
    r_p: int,
    out_len: int,
    mds_type: str = "cauchy",
    seeded: bool = False,
    round_constants: list[int] | None = None,
    prime: int = KOALABEAR_P,
    r_f0: int | None = None,
    r_f1: int | None = None,
) -> dict:
    if not _is_int(out_len) or not (1 <= out_len <= T) or not isinstance(seeded, bool):
        raise ValueError("Invalid out_len or seeded flag")
    exp_len = T - 1 if seeded else T
    vx, vy = validate_field_vector(x, exp_len, prime, "x"), validate_field_vector(y, exp_len, prime, "y")
    pos = Poseidon31(prime=prime, t=T, r_f=r_f, r_p=r_p, mds_type=mds_type, round_constants=round_constants, r_f0=r_f0, r_f1=r_f1)
    meta = {"type": "compression_collision", "r_f": pos.r_f, "r_p": r_p, "out_len": out_len, "mds_type": mds_type, "seeded": seeded}
    if r_f0 is not None:
        meta["r_f0"] = pos.r_f0
        meta["r_f1"] = pos.r_f1
    if vx == vy:
        return {"passed": False, "reason": "x == y", **meta}
    hx = pos.compression_mode_hash(([SEED % prime] + vx) if seeded else vx, out_length=out_len)
    hy = pos.compression_mode_hash(([SEED % prime] + vy) if seeded else vy, out_length=out_len)
    return {"passed": hx[:out_len] == hy[:out_len], **meta, "hx": hx, "hy": hy}


def verify_preimage(
    x: list[int],
    target: list[int],
    r_f: int,
    r_p: int,
    out_len: int,
    mode: str = "compression",
    mds_type: str = "cauchy",
    rate: int = 8,
    round_constants: list[int] | None = None,
    prime: int = KOALABEAR_P,
) -> dict:
    if not _is_int(out_len) or not (1 <= out_len <= T) or mode not in ("compression", "sponge"):
        raise ValueError("Invalid out_len or mode")
    tgt = validate_field_vector(target, out_len, prime, "target")
    pos = Poseidon31(prime=prime, t=T, r_f=r_f, r_p=r_p, mds_type=mds_type, round_constants=round_constants)
    if mode == "compression":
        hx = pos.compression_mode_hash(validate_field_vector(x, T, prime, "x"), out_length=out_len)
    else:
        if not isinstance(x, (list, tuple)) or len(x) == 0:
            raise ValueError("sponge preimage x must be non-empty")
        hx = pos.sponge_hash(validate_field_vector(x, len(x), prime, "x"), out_length=out_len, rate=rate)
    return {"passed": hx == tgt, "type": "preimage", "mode": mode, "r_f": r_f, "r_p": r_p, "out_len": out_len, "mds_type": mds_type, "rate": rate, "hx": hx, "target": tgt}


def verify_cico(
    free_inputs: list[int],
    k: int,
    r_f: int,
    r_p: int,
    fixed_in: list[int],
    fixed_out: list[int],
    plus_linear: bool = False,
    mds_type: str = "cauchy",
    round_constants: list[int] | None = None,
    prime: int = KOALABEAR_P,
) -> dict:
    if not _is_int(k) or not (1 <= k < T) or not isinstance(plus_linear, bool):
        raise ValueError("Invalid k or plus_linear")
    free = validate_field_vector(free_inputs, T - k, prime, "free_inputs")
    fin_in, fin_out = validate_field_vector(fixed_in, k, prime, "fixed_in"), validate_field_vector(fixed_out, k, prime, "fixed_out")
    pos = Poseidon31(prime=prime, t=T, r_f=r_f, r_p=r_p, mds_type=mds_type, round_constants=round_constants)
    state_in = free + fin_in
    state_out = pos.permutation_plus_linear(state_in) if plus_linear else pos.permutation(state_in)
    return {"passed": state_out[T - k :] == fin_out, "type": "cico", "k": k, "r_f": r_f, "r_p": r_p, "plus_linear": plus_linear, "mds_type": mds_type, "state_out": state_out}


def _run_self_test(vector_path: Path = DEFAULT_VECTOR_PATH) -> int:
    vectors = json.loads(vector_path.read_text(encoding="utf-8"))
    t3_x, t3_y = list(vectors["T3_COLLISION_X"]), list(vectors["T3_COLLISION_Y"])
    if len(t3_x) == T and t3_x[0] == SEED:
        t3_x, t3_y = t3_x[1:], t3_y[1:]
    assert Poseidon31(r_f=8, r_p=20, mds_type="cauchy").permutation([0] * T)[0] == 1393439926
    assert verify_compression_collision(t3_x, t3_y, 8, 20, 3, "cauchy", seeded=True)["passed"] is True
    p3 = Poseidon31(r_f=8, r_p=20, mds_type="plonky3", round_constants=vectors["KB_ROUND_CONSTANTS_16"])
    assert p3.permutation(list(range(T))) == vectors["KB_EXPECTED_16"]
    c_mds, p_mds = get_mds("cauchy"), get_mds("plonky3")
    assert verify_mds_strict(c_mds, KOALABEAR_P) is True and verify_mds_strict(p_mds, KOALABEAR_P) is True
    assert _check_minpoly(p_mds, T, KOALABEAR_P) is False
    probe = [(i * 7654321 + 17) % KOALABEAR_P for i in range(T)]
    for mt in ("cauchy", "plonky3"):
        for rf, rp in ((2, 6), (2, 7), (4, 8), (8, 20)):
            inst = Poseidon31(r_f=rf, r_p=rp, mds_type=mt)
            assert inst.inverse_permutation(inst.permutation(probe)) == probe
            assert inst.inverse_permutation_plus_linear(inst.permutation_plus_linear(probe)) == probe
        asym = Poseidon31(r_f=3, r_p=8, mds_type=mt, r_f0=2, r_f1=1)
        assert asym.inverse_permutation(asym.permutation(probe)) == probe
    assert verify_compression_collision(t3_x, list(t3_x), 8, 20, 3, "cauchy", seeded=True)["passed"] is False
    assert verify_compression_collision([(t3_x[0] + 1) % KOALABEAR_P] + t3_x[1:], t3_y, 8, 20, 3, "cauchy", seeded=True)["passed"] is False
    for bad in (-1, KOALABEAR_P, True):
        for fn in (lambda b=bad: verify_compression_collision([b] + [0] * 14, t3_y, 8, 20, 3, "cauchy", seeded=True),):
            try:
                fn()
                raise AssertionError(f"Accepted {bad!r}")
            except ValueError:
                pass
    for bad_call in (
        lambda: verify_compression_collision([0] * 14, [1] * 14, 8, 20, 3, "cauchy", seeded=True),
        lambda: verify_compression_collision([0] * 15, [1] * 15, 8, 20, 3, "cauchy", seeded=False),
        lambda: Poseidon31(r_f=3, r_p=20),
        lambda: Poseidon31(r_f=1, r_p=8, r_f0=0, r_f1=1),
        lambda: Poseidon31(r_f=3, r_p=8, r_f0=2),
    ):
        try:
            bad_call()
            raise AssertionError("Expected ValueError")
        except ValueError:
            pass
    for bad_m in (
        [[1 if i == j else 0 for j in range(T)] for i in range(T)],
        [[2 if i == j else 0 for j in range(T)] for i in range(T)],
        [[(i + 1) if i == j else 0 for j in range(T)] for i in range(T)],
        [[1 if i + j == T - 1 else 0 for j in range(T)] for i in range(T)],
    ):
        assert verify_mds_strict(bad_m, KOALABEAR_P) is False
    assert verify_compression_collision(t3_x, t3_y, 8, 20, 4, "cauchy", seeded=True)["passed"] is False
    print("SELF-TEST PASSED")
    return 0


def _verify_record(rec: dict) -> dict:
    rtype = rec["type"]
    kw = {"mds_type": rec.get("mds_type", "cauchy"), "round_constants": rec.get("round_constants"), "prime": rec.get("prime", KOALABEAR_P)}
    if rtype == "compression_collision":
        r_f0, r_f1 = rec.get("r_f0"), rec.get("r_f1")
        r_f_val = rec.get("r_f", (r_f0 + r_f1) if (r_f0 is not None and r_f1 is not None) else None)
        return verify_compression_collision(rec["x"], rec["y"], r_f_val, rec["r_p"], rec["out_len"], seeded=rec.get("seeded", False), r_f0=r_f0, r_f1=r_f1, **kw)
    if rtype in ("preimage", "compression_preimage", "sponge_preimage"):
        mode = "sponge" if rtype == "sponge_preimage" else ("compression" if rtype == "compression_preimage" else rec.get("mode", "compression"))
        return verify_preimage(rec["x"], rec["target"], rec["r_f"], rec["r_p"], rec["out_len"], mode=mode, rate=rec.get("rate", 8), **kw)
    if rtype == "cico":
        return verify_cico(rec["free_inputs"], rec["k"], rec["r_f"], rec["r_p"], rec["fixed_in"], rec["fixed_out"], plus_linear=rec.get("plus_linear", False), **kw)
    raise ValueError(f"Unknown witness type: {rtype!r}")


def _run_verify_witness(path: Path) -> int:
    raw = json.loads(path.read_text(encoding="utf-8"))
    records = raw["records"] if isinstance(raw, dict) and "records" in raw else ([raw] if isinstance(raw, dict) else raw)
    if not isinstance(records, list) or len(records) < 1 or any(not isinstance(r, dict) for r in records):
        return 1
    results: list[dict] = []
    for rec in records:
        try:
            results.append(_verify_record(rec))
        except (KeyError, TypeError, ValueError) as exc:
            results.append({"passed": False, "error": str(exc), "type": rec.get("type")})
    ok = len(results) >= 1 and all(r.get("passed") is True for r in results)
    print(json.dumps({"total": len(results), "all_passed": ok, "results": results}))
    return 0 if ok else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Deterministic verifier for PPL 167 (Poseidon-31 over KoalaBear)")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--verify-witness", type=Path)
    args = parser.parse_args(argv)
    if not args.self_test and args.verify_witness is None:
        parser.print_help()
        return 2
    rc = _run_self_test() if args.self_test else 0
    if rc == 0 and args.verify_witness is not None:
        rc = _run_verify_witness(args.verify_witness)
    return rc


if __name__ == "__main__":
    sys.exit(main())
