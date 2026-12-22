# Algebraic and Subspace-Trail Collision Attacks on Reduced-Round Poseidon-31 in Compression Mode

**Author:** Alex Lee (Independent Researcher, `alex@hushantech.com`)  
**Date:** December 22, 2026  
**Code and Witnesses:** https://github.com/kingsgold/poseidon31-compression-cryptanalysis

## Abstract

We study the collision resistance of reduced-round Poseidon over the 31-bit KoalaBear prime $p = 2^{31} - 2^{24} + 1$ with state width $t = 16$, S-box $x^3$, and standard fixed Cauchy or Plonky3 circulant MDS matrices in feed-forward compression mode. At 256-bit security ($\ell = 9$ words, 279 bits), the CICO capacity $t - 2\ell$ is non-positive, blocking direct subspace restriction. We present two attacks overcoming this barrier. For $R_F = 2$, extending subspace-trail search across one active and one trailing zero-difference partial round yields a probability-$2/p$ backward test requiring four multiplications rather than inverse S-box exponentiation; reflected Gray-code enumeration delivers an order-of-magnitude inner-loop speedup and concrete 10-round 279-bit and 11-round 248-bit collisions on both MDS layers. For $R_F = 4$, composing inactive-coordinate midpoint lifting with an $8 \times 8$ Krylov bijection eliminates up to $R_P \le 8$ partial rounds without auxiliary variables, and pure-cube leading forms cap active F5 solving degrees via Koszul syzygies below the weighted Macaulay bound for $R_P \ge 2$. Under regularity assumptions and fast linear algebra ($\omega = 2.37$), lifting from $\ell = 8$ to $\ell = 9$ breaks 128-bit security up to 9 rounds ($R_P = 5$) and beats the $2^{139.45}$ birthday bound up to 12 rounds ($R_P = 8$). Full-round Poseidon-31 ($R_F = 8, R_P = 20$) remains unaffected; 34 verified witnesses and verification code are publicly available.

**Keywords:** Poseidon, KoalaBear field, compression mode, algebraic cryptanalysis, Krylov elimination, Koszul syzygies, collision.

---

## 1. Key Results

- **Theorem 1 (Zero-Auxiliary Krylov Elimination, $R_P \le 8$):** For $(r_{f0}=2, R_P \le 8, r_{f1} \in \{1, 2\})$ and fixed Cauchy or Plonky3 right-circulant MDS ($M_{i,j} = r_{(j-i)\bmod 16}$), eliminates all partial rounds with $N = 8$ variables (Cauchy $\tau=512, \det L \bmod p = 558242470$; Plonky3 $\tau=481, \det L \bmod p = 141685505$).
- **Theorem 2 (Pure-Cube Leading Terms and Weighted Macaulay / F5 Cap):** $\mathrm{in}_w(I) = I^{\mathrm{top}}$, $\mathrm{LT}_{\mathrm{wgrevlex}}(I) = \langle\phi(\mathrm{LT}_{\mathrm{grevlex}}(\langle F\rangle))\rangle$, $D_I = d_z^8 \cdot 3^{R_P}$, and $G_{\mathrm{red}}(I)$ lies unconditionally in the row space of the degree-$\le 3 D_{\mathrm{reg}}(F) = 24 d_z - 21$ weighted Macaulay / Matrix-F5 matrix ($171 < 185$ for $(4, 8)$).
  - $(4, 1)$: $2^{110.84}$ ($\omega = 2.37$), $2^{125.67}$ ($\omega = 2.81$), dense $\mathrm{FGLM}(3) = 79.75$.
  - $(4, 5)$: $2^{125.27} < 2^{128}$ ($\omega = 2.37$).
  - $(4, 8)$: $2^{136.08} < 2^{139.45}$ ($\omega = 2.37$; $\mathrm{FGLM}(2.81) = 106.07$).
- **Proposition 1 ($R_P = 9$ Frontier):** $|Z_0| = 6, |A| = 10$ gives `73.94` bits of unordered outer slices, $\mathrm{rk}(C_{\mathrm{compat}}) = 2$ (det $M_{0,0}^2$), $(2, 9, 1)$ at `121.70` $< 128$, and symmetric $(4, 9)$ at `173.40` $> 139.45$.
- **Theorem 3 (Gray-Code Cubic-Bijection Collision Test):** Probability-$2/p$ test $(u + T_\pm)^3 \equiv c_0^3 s_1 \pmod p$ (4 multiplications vs. 39). Paired single-core benchmarks (`AMD Ryzen 5 3550H`, `GCC 11.4.0 -O2`, 50 blocks = 3,276,800 candidates):
  - Cauchy $(2, 8, 9)$: `10.845`$\times$ speedup (`93.732` M/s vs. `8.643` M/s).
  - Plonky3 $(2, 8, 9)$: `9.822`$\times$ speedup (`97.853` M/s vs. `9.962` M/s).

## 2. Verified Witnesses (34 Total)

- 12 baseline witnesses (`r01/witnesses/`).
- 12 Krylov bivariate-resultant $\ell = 2$ witnesses through 12-round $(4, 8)$.
- 6 three-variate `wgrevlex` GB + Stickelberger $\ell = 3$ (93-bit) witnesses through $(2, 8, 1)$.
- 4 practical Gray-code witnesses: 10-round 279-bit $(2, 8, 9)$ and 11-round 248-bit $(2, 9, 8)$ on both Cauchy and Plonky3 MDS (raw unshrunk MSB-first Grain LFSR).

Full-round Poseidon-31 $(R_F = 8, R_P = 20)$ remains unbroken ($d_z(r_{f1}) = 3^{r_{f1}} - 1 = 2, 8, 26, 80$). See `eprint_paper_r03.tex` for full proofs, literature positioning (distinguishing `2026/1579` RC-dependent MDS from `2026/1760` adaptive MDS), and both printed 10-round 279-bit colliding pairs (Appendix A).
