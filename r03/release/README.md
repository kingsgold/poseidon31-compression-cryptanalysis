# PPL 167 (Poseidon-31) — IACR ePrint `r03` Self-Contained Release Package

**Author**: Alex Lee (`alex@hushantech.com`)

This package bundles the camera-ready ePrint manuscript, machine-verified regularity/F5 probes, throughput provenance, all **34 reduced-round witnesses**, and two **Zero-Shared-Code** verifiers (Python reference + independent C99 verifier) under single-core `<= 512 MiB` / `<= 85s` per-invocation execution caps.

## Release Contents
- **Manuscripts**:
  - [eprint_paper_r03.md](eprint_paper_r03.md) (Markdown master)
  - [eprint_paper_r03.tex](eprint_paper_r03.tex) (LaTeX camera-ready source)
- **Zero-Shared-Code Independent C99 Verifier**:
  - [indep_verify_c99.c](indep_verify_c99.c) (`--self-test` + `--verify-manifest`, verifying `34/34` positive witnesses & `34/34` `x[0]+1` negative controls)
  - [export_manifest.py](export_manifest.py) -> [all_witnesses_34.txt](all_witnesses_34.txt), [official_plonky3_vec.txt](official_plonky3_vec.txt)
- **Empirical Probes, Benchmarks & Solvers**:
  - [f5_koszul_probe.py](../solvers/f5_koszul_probe.py) (`LM(G_u) == phi(LM(G_z))` & zero active reductions above `3*D_reg(F)`)
  - [dz8_and_rp9_probe.py](../solvers/dz8_and_rp9_probe.py) (full `t=16` `(4,8)` $d_z=8$ projective regularity $V_{\mathbb{P}^1}=V_{\mathbb{P}^2}=\emptyset$ & $R_P=9$ frontier)
  - [krylov_icml_gb_out3.py](../solvers/krylov_icml_gb_out3.py) (`6/6` end-to-end GB+Stickelberger `out_len=3` collisions)
  - [gray_bench_compare.c](../solvers/gray_bench_compare.c) & [record_gray_provenance.py](../solvers/record_gray_provenance.py) (`10.845x` Cauchy / `9.822x` Plonky3 paired inner-loop speedups)
- **Portable C99 Build Commands** (zero non-libc dependencies):
  ```bash
  cc -O2 -std=c99 -Wall -Wextra r03/release/indep_verify_c99.c -o r03/release/indep_verify_c99
  cc -O2 -std=c99 -Wall -Wextra r03/solvers/gray_bench_compare.c -o r03/solvers/gray_bench_compare
  ```
- **One-Command Cold Cleanroom Replay**:
  ```bash
  env -i PATH="$PATH" PYTHONNOUSERSITE=1 .venv/bin/python r03/release/verify_all.py
  ```
  Writes `r03/lead_audit/cleanroom_replay_r03.json` (`"all_passed": true`).
