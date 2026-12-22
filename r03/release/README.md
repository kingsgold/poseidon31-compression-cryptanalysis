# Poseidon-31 Compression-Mode Cryptanalysis — Verification Package

**Author:** Alex Lee (`alex@hushantech.com`, Independent Researcher)  
**Date:** December 22, 2026  
**Repository:** https://github.com/kingsgold/poseidon31-compression-cryptanalysis

This directory bundles the IACR ePrint manuscript, algebraic probes, throughput benchmarks, all 34 reduced-round witnesses, and independent Python and ISO C99 verifiers.

## Contents
- `eprint_paper_r03.tex`: Self-contained IACR ePrint LaTeX manuscript (with full 16-word colliding pairs for both 10-round 279-bit collisions in Appendix A).
- `eprint_paper_r03.md`: Synchronized Markdown summary.
- `indep_verify_c99.c`: Standalone ISO C99 verifier checking all 34 witnesses and 34 `x[0]+1` mutations.
- `export_manifest.py`, `all_witnesses_34.txt`, `official_plonky3_vec.txt`: C99 manifest and Plonky3 `(8, 20)` reference vectors.
- `../solvers/f5_koszul_probe.py`: Inhomogeneous `wgrevlex` Buchberger + Gebauer--Moeller probe.
- `../solvers/dz8_and_rp9_probe.py`: Full `t=16` `(4,8)` projective slice vanishing and `R_P=9` frontier checks.
- `../solvers/krylov_icml_gb_out3.py`: Three-variate GB + Stickelberger `out_len=3` solver.
- `../solvers/gray_bench_compare.c`, `../solvers/record_gray_provenance.py`: Paired Gray-code benchmarks (`10.845x` Cauchy, `9.822x` Plonky3).

## Verification Command

From the repository root (requires Python 3 stdlib and `cc`/`gcc`):

```bash
python3 r03/release/verify_all.py
```

Or with a minimal environment:

```bash
env -i PATH="/usr/bin:/bin" PYTHONNOUSERSITE=1 python3 r03/release/verify_all.py
```
