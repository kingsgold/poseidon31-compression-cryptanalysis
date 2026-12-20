# Poseidon-31 Compression Mode Cryptanalysis (`PPL 167`)

**Author:** Alex Lee (`alex@hushantech.com`)  
**Target:** Canonical fixed-MDS Poseidon-31 (Poseidon1 over KoalaBear $p = 2^{31} - 2^{24} + 1$, $t = 16$, $S(x) = x^3$, official $(R_F, R_P) = (8, 20)$) in feed-forward compression mode $H_\ell(x) = (\pi(x) + x)[:\ell]$ (both Cauchy and Plonky3 circulant MDS layers).  
**Program:** Ethereum Foundation / Poseidon Initiative — Attack Reward Program 2026 (`https://prizeproblems.org/problems/167/`, `https://www.poseidon-initiative.info/`, deadline `2026-12-31`).

## Key Artifacts

- **Compiled Paper (PDF, 19 pages A4):** [`poseidon31-ppl167-alex-lee.pdf`](poseidon31-ppl167-alex-lee.pdf)
- **Camera-Ready LaTeX Source:** [`r03/release/eprint_paper_r03.tex`](r03/release/eprint_paper_r03.tex)
- **Release Notes & Component Index:** [`r03/release/README.md`](r03/release/README.md)
- **Independent ISO C99 Verifier:** [`r03/release/indep_verify_c99.c`](r03/release/indep_verify_c99.c)
- **34 Verified Witnesses:** `r01/witnesses/`, `r02/witnesses/`, `r03/witnesses/` (`34/34` positive passes and `34/34` `x[0]+1` negative rejections across both Python and C99 verifiers)

## One-Command Empty-Environment Cold Verification

Requires only standard-library Python 3 and a C99 compiler (`cc` / `gcc` / `clang`). Both C99 helpers (`indep_verify_c99` and `gray_bench_compare`) compile automatically if absent, and `tools/run_guarded.sh` works on both Linux and macOS:

```bash
env -i PATH="/usr/bin:/bin" PYTHONNOUSERSITE=1 python3 r03/release/verify_all.py
```

Writes `r03/lead_audit/cleanroom_replay_r03.json` (`"all_passed": true`, `9/9` checks, `34/34` witnesses).

## Scope Note

Canonical full-round Poseidon-31 `(R_F = 8, R_P = 20)` remains unbroken. All concrete collisions and asymptotic bounds apply to reduced-round fixed-MDS instances as documented in the paper.
