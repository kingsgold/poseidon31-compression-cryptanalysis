# Algebraic and Subspace-Trail Collision Attacks on Reduced-Round Poseidon-31 in Compression Mode

**Author:** Alex Lee (`alex@hushantech.com`, Independent Researcher)  
**Date:** December 22, 2026  
**Repository:** https://github.com/kingsgold/poseidon31-compression-cryptanalysis

## Requirements

- Standard-library **Python 3** (no third-party packages required)
- Standard **C99 compiler** (`cc` / `gcc`, standard libc only)

## Quick Verification

From the repository root, run the end-to-end verification suite (compiles the C99 binaries automatically if absent, runs self-tests, dual-verifies all 34 witnesses and 34 `x[0]+1` mutations in Python and C99, replays algebraic probes and paired Gray-code benchmarks, and validates LaTeX syntax and numerical parity):

```bash
python3 r03/release/verify_all.py
```

Or with a minimal environment:

```bash
env -i PATH="/usr/bin:/bin" PYTHONNOUSERSITE=1 python3 r03/release/verify_all.py
```

## Compiling the PDF

```bash
pdflatex r03/release/eprint_paper_r03.tex && pdflatex r03/release/eprint_paper_r03.tex
```

Tectonic 0.17.0 (`tectonic r03/release/eprint_paper_r03.tex`) also builds the PDF cleanly.

## Package Layout

- `r03/release/eprint_paper_r03.tex` — Self-contained IACR ePrint LaTeX source
- `r03/release/eprint_paper_r03.md` — Synchronized Markdown summary
- `r03/release/indep_verify_c99.c` — Standalone ISO C99 witness verifier
- `r03/release/verify_all.py` — End-to-end verification script
- `verifier/verify_poseidon31.py`, `verifier/ref_mds_matrix.py` — Python Poseidon-31 (KoalaBear, Cauchy & Plonky3 MDS) reference verifier
- `r01/`, `r02/`, `r03/` — Witness JSON suites (`34` total), algebraic probes, and C99 benchmark sources
- `tools/run_guarded.sh` — Resource-bounded command wrapper

See `r03/release/README.md` for per-component documentation.
