# Breaking Reduced-Round Fixed-MDS Poseidon-31 Compression Mode: Krylov–ICML Elimination, Pure-Cube Solving-Degree Sharpening, and Practical 279-Bit Gray-Code Collisions

**Author**: Alex Lee (`alex@hushantech.com`)  
**Target Track**: Poseidon Initiative / Ethereum Foundation *Attack Reward Program 2026* — PPL 167 (*Poseidon-31 reduced-round attack*, IACR ePrint submission window closing `2026-12-31`).
**Domain Model**: Canonical Poseidon1 permutation over KoalaBear prime $p = 2^{31} - 2^{24} + 1 = 2130706433$ ($\alpha = 3$, $t = 16$) in feed-forward compression mode $H_\ell(x) = (\pi(x) + x)[:\ell]$, instantiated with **fixed canonical MDS matrices** (Cauchy and Plonky3 circulant) verified under `verify_mds_matrix` (Algorithms 1–3). Adaptive or round-constant-tuned MDS constructions (`2026/1579`, `2026/1760`) are explicitly excluded as out-of-model.

---

## Abstract

We present two cryptanalytic advances against canonical fixed-MDS Poseidon-31 in compression mode, strengthening both asymptotic collision bounds and practical concrete witnesses across both Cauchy and Plonky3 circulant MDS layers:

- **Canonical Symmetric-$R_F$ 256-Bit Security Track ($\ell = 9$, 279-bit output; birthday $2^{139.45}$, claimed $128$-bit security)**:
  1. **Practical 10-Round Collisions ($R_F=2, R_P=8, \ell=9$)**: Extending $R_F=2$ subspace-trail + Gray-code search to $(m=1, k_2=1)$ active/suffix partial rounds (Theorem 2), we derive an exact backward hit condition with $2/p$ rate ($\approx 2^{30}$ trials). Replacing the 39-multiplication inverse S-box evaluation with a **4-multiplication cubic-bijection equivalence** $(u+T_\pm)^3 \equiv c_0^3 s_1 \pmod p$ yields measured paired inner-loop speedups of **`10.845x`** (Cauchy `93.732M/s`) and **`9.822x`** (Plonky3 `97.853M/s`) and full guarded single-core search rates of `6.711M–18.405M/s`, solving concrete 279-bit `(2, 8, out=9)` collisions on both Cauchy and Plonky3 MDS (`1.511B` and `0.566B` candidates).
  2. **Asymptotic Symmetric $R_F=4$ ($2+R_P+2$) Collisions up to 12 Rounds (`(4, 8)`)**: Composing Inactive-Coordinate Midpoint Lift (ICML) with an $8 \times 8$ separable-cubic Krylov linear bijection absorbs all $R_P \le 8$ partial rounds with **zero auxiliary variables** ($N: 16 \to 8$, Theorem 1). We prove that pure-cube leading forms $\tilde{f}_i^{\mathrm{top}}(u) = \phi(F_i)$ keep active F5 `wgrevlex` Gröbner basis degrees capped at $d_{\mathrm{sol}}^w \le 3 D_{\mathrm{reg}}(F) = 24 d_z - 21$ (`171` vs $D_{\mathrm{reg}}^w = 185$ for `(4,8)`), rigorously preserve $\mathrm{LT}_{\mathrm{wgrevlex}}(I) = \langle \phi(\mathrm{LT}_{\mathrm{grevlex}}(\langle F \rangle)) \rangle$ via Koszul-syzygy filtering, and lift from $\ell=8$ to $\ell=9$ via $\binom{16}{7}p/2 \approx 2^{43.47} \gg p$ independent outer slices. Under standard fast linear algebra ($\omega = 2.37$ with fast/sparse FGLM), `(4, 1)` reaches $2^{110.84}$ ($2^{125.67}$ at $\omega=2.81$, with classical dense $O(N D_I^3)$ FGLM costing only $2^{110.74} < 2^{110.84}$), `(4, 5)` breaks $2^{128}$ at $2^{125.27}$ ($2^{126.47}$ unsharpened), and 12-round `(4, 8)` beats birthday at $2^{136.08}$ ($2^{138.18}$ unsharpened). We establish $V_{\mathbb{P}^1}(F)=\emptyset$ and $V_{\mathbb{P}^2}(F)=\emptyset$ directly on generic slices through $\ker(b_{(3)})$ on full $t=16$ `(4, 8)` ($d_z = 8$) over $\overline{\mathbb{F}}_p$ and identify `(4, 8)` as the exact symmetric $R_F=4$ frontier (`(4, 9)` stays on the 7-DoF $N=9$ family with $+2\log_2 p$ lift, costing $2^{173.40} > 2^{139.45}$).
- **Companion Asymmetric-$R_F$, Reduced-Output & End-to-End Algebraic Witnesses**:
  - Concrete 11-round 248-bit `(2, 9, out=8)` Gray-code collisions on both MDS (`1.147B` and `1.660B` candidates);
  - Asymmetric `(2, 8, 1)` ($\ell=9$ at $2^{89.03}$ for $\omega=2.37$ / $2^{99.80}$ for $\omega=2.81$) and `(2, 9, 1)` frontier ($N=9$, `rk(L_7)=7`, $\ell=9$ at $2^{121.70} < 2^{128}$);
  - **12** concrete Krylov–ICML `out_len=2` witnesses through 12 rounds `(4, 8)` (`21.77s` Cauchy, `29.93s` Plonky3) and **6** end-to-end `wgrevlex` Gröbner-basis + Stickelberger multiplication-matrix `out_len=3` (93-bit) witnesses through `(2, 8, 1)` (`dim=216`, `5.41s`/`6.40s`).

All theorems, regularity probes, benchmarks, and **34 reduced-round witnesses** (`12` r01 baseline + `16` r02 + `6` r03) pass deterministic verification on both our reference Python verifier and a **Zero-Shared-Code independent C99 verifier** (`34/34` positive pass and `34/34` perturb-1 negative rejections).

---

## 1. Threat Model, Track Scope & Positioning Against 2024–2026 Literature

### 1.1 Verifier-First Scope & Canonical Parameterization
Per `Poseidon31` (`verifier/verify_poseidon31.py`) and `khovratovich/poseidon-tools`:
- **Field & S-box**: KoalaBear prime $p = 2^{31} - 2^{24} + 1 = 2130706433 \equiv 2 \pmod 3$. Since $\gcd(3, p-1) = 1$, $S(x) = x^3 \bmod p$ is bijective with inverse exponent $\alpha^{-1} = 1420470955 = \texttt{0x54AAAAAB}$.
- **Permutation & Splits**: State width $t = 16$, AddRoundConstants (Grain LFSR: 80-bit seed `[1,0,0] || bits(3,5) || bits(31,10) || bits(16,10) || bits(r_f,10) || bits(r_p,10) || 1^32`, 160 warmup clocks, taps `{0,13,23,38,51,62}`) $\to$ S-box (full or lane-0 partial) $\to$ linear layer $M$. Canonical round counts are `(R_F=8, R_P=20)`; generalized asymmetric splits are written `(r_f0, r_p, r_f1)` with $R_F = r_{f0} + r_{f1}$.
- **Fixed Canonical MDS Layers**: Both standard matrices pass `verify_mds_matrix` (Algorithms 1–3, no invariant subspaces): (i) Cauchy $M_{i,j} = (i - t - j)^{-1} \bmod p$, and (ii) Plonky3 circulant with first row `[1, 1, 51, 1, 11, 17, 2, 1, 101, 63, 15, 2, 67, 22, 13, 3]`.
- **Compression Mode & PPL 167 Signposting**: $H_\ell(x) = (\pi(x) + x)[:\ell]$ (`30.9887` bits/word). For the PPL 167 256-bit collision track, $\ell = 9$ gives 279 bits (generic birthday $2^{139.45}$, claimed security $128$ bits). We clearly distinguish **symmetric-$R_F$ 279-bit results** (`(2,8,\ell=9)` concrete witnesses; `(4,1)..(4,8)` asymptotic bounds) from **companion results** (248-bit `(2,9,\ell=8)` concrete witnesses, asymmetric `(2,R_P,1)` bounds, and `out_len=2,3` concrete witnesses).

### 1.2 Verified Literature Delta (`STEP0_VERIFICATION.md`, checked `2026-12-17T19:11:00Z`)
- **Nov 2024 EF Survey** (Grassi, Rechberger, Schofnegger, Khovratovich): Reports zero concrete attacks on Poseidon-31 / KoalaBear in Table 2; compression collisions are bounded only generically by $|F|^{\ell/2}$.
- **2025–2026 Algebraic / Subspace CICO Literature (`2025/954`, `2025/1916`, `2025/2040`, `2026/150`, `2026/967`, `2026/1254`, `2026/1692`, `2026/1792`, `2026/1905`, `2026/1969`, `2026/3174`)**: Focus on permutation CICO-$k$ ($k \le 3$), interpolation, or sponge subspace trails where standard extra-constraint capacity $E_c = t - 2\ell \le 0$ collapses at $\ell \ge 8$. None compose ICML middle-start cancellation with zero-auxiliary Krylov partial-round absorption for $\ell \in \{8,9\}$ compression collisions or extend $R_F=2$ Gray-code sampling across $(m=1, k_2=1)$ active/suffix rounds.
- **Out-of-Model Adaptive MDS (`2026/1579`, `2026/1760`)**: Rely on adaptively engineered MDS matrices and do not apply to fixed Cauchy/Plonky3 instantiations.

---

## 2. Theorem 1: Krylov–ICML Elimination, Pure-Cube F5 Sharpening & 279-Bit Lift

### 2.1 Zero-Auxiliary Elimination ($R_P \le 8, r_{f0} = 2, r_{f1} \in \{1,2\}$)
Fixing $\ell_{\mathrm{in}} = 8$ ($x[:8] = y[:8]$) restricts the input difference to $0^8 \times \mathbb{F}_p^8$. Partition post-FR2-S-box lanes into any $7$-subset $Z_0 \subset \{0,\dots,15\}$ (default $\{0,\dots,6\}$) and complement $A$ ($|A|=9$):
1. Solve $(M_{Z_0, 8..15})\,\hat{\delta}_{\mathrm{pre}} = 0$ for $\hat{\delta}_1 = M(0^8 \,\|\, \hat{\delta}_{\mathrm{pre}})$ ($\hat{\delta}_1|_{Z_0}=0$; non-vanishing on $A$ follows from MDS branch number $t+1=17$).
2. Solve the $8 \times 9$ Krylov system $(M^{k+1}\hat{\gamma})_0 = 0$ ($k=0,\dots,7$) supported on $A$.
3. Select the smallest $\tau \ge 1$ (`tau=512` Cauchy, `tau=481` Plonky3) making $(\tau\hat{\gamma}_i - \hat{\delta}_{1,i}^3)/(3\hat{\delta}_{1,i}) = \mu_{A,i}^2$ nonzero squares for all $i \in A$. Parameterizing $(S_x - S_y)/2 = \Lambda \tau \hat{\gamma}$ ($\Lambda = \lambda^3$) fixes the post-FR2 midpoint vector linearly in $(w_0,\dots,w_6,\Lambda)$:
   $$S_{\mathrm{mid}}^{(R2)}[i] = \begin{cases} w_{\mathrm{pos}(i)} & i \in Z_0, \\ \Lambda (\mu_{A,i}^3 + 3\mu_{A,i}\hat{\delta}_{1,i}^2) & i \in A. \end{cases}$$
4. Across all $R_P \le 8$ partial rounds, lane-0 difference vanishes identically. Setting $u_k = (V^{(k)})_0$ yields the $8 \times 8$ system:
   $$L \begin{pmatrix} w \\ \Lambda \end{pmatrix} = b(u), \qquad b_k(u) = u_k - \mathrm{rc\_term}_k - \sum_{j < \min(k, R_P)} (M^{k-j})_{0,0}(u_j^3 - u_j).$$
   Verification in `r02/results/krylov_icml_metrics.json` confirms $\mathrm{rank}(L) = 8$, all $\binom{8}{2} = 28$ mixed second differences equal to zero (separability of $b(u)$), and exact permutation match across all 12 configurations (`(2,6,1)..(4,8)`, both MDS).
5. Propagating $A_{\mathrm{pre}} = V^{(R_P)} + c^{(2+R_P)}$ and $\Lambda D_{\mathrm{unit}}$ ($D_{\mathrm{unit}} = \tau M^{R_P+1}\hat{\gamma}$) through $r_{f1} \in \{1,2\}$ full rounds yields $\tilde{f}_0(u),\dots,\tilde{f}_7(u)$ (cancelling the factor $2\Lambda$):
   - Assign weights $1$ to $u_0,\dots,u_{R_P-1}$ ($n_1 = R_P$) and $3$ to $u_{R_P},\dots,u_7$ ($n_3 = 8 - R_P$). Then $\deg_w(A_{\mathrm{pre}}) = \deg_w(\Lambda) = 3$, giving $\deg_w(\tilde{f}_i) = 6$ ($d_z=2$) for `(2, R_P, 1)` and $\deg_w(\tilde{f}_i) = 24$ ($d_z=8$) for `(4, R_P)`. For $R_P=8$, $u_7$ enters $b_7$ linearly but enters $A_{\mathrm{pre}}$ cubically via $(u_7^3-u_7)Me_0$, keeping $\deg_{u_7}(\tilde{f}_i) \in \{6, 24\}$.
   - **Mandatory `deg-5` / `deg-23` Gap**: Every term of $b(u)$, $A_{\mathrm{pre}}$, and $\Lambda$ has weighted degree in $\{3, 1, 0\}$ ($A_{(2)} = \Lambda_{(2)} = 0$), forcing $\tilde{f}_{(3k-1)} \equiv 0$: $\tilde{f}_{(5)} \equiv 0$ ($k=2$) and $\tilde{f}_{(23)} \equiv 0$ ($k=8$).

### 2.2 Pure-Cube Leading-Form Theorem, Koszul Syzygies & F5 Solving-Degree Bound
Let $\phi: \mathbb{F}_p[z_0,\dots,z_7] \hookrightarrow \mathbb{F}_p[u_0,\dots,u_7]$ map $z_j \mapsto u_j^3$ ($j < R_P$) and $z_m \mapsto u_m$ ($m \ge R_P$). Since $b_{(3),0} \equiv 0$ and degree-3 parts of $(A, \Lambda)$ are linear in $z$, the top weighted-homogeneous forms factor strictly as $\tilde{f}_i^{\mathrm{top}}(u) = \phi(F_i)$ ($\deg(F_i) = d_z \in \{2, 8\}$).

**Theorem 1a (Pure-Cube LT Preservation & F5 Cap)**. *Whenever $(F_0,\dots,F_7)$ forms a homogeneous regular sequence in $\mathbb{F}_p[z]$:*
1. *(Zero-dimensionality)* Faithfully flat base change $\phi$ ensures $(\tilde{f}_0^{\mathrm{top}}, \dots, \tilde{f}_7^{\mathrm{top}})$ is regular in $\mathbb{F}_p[u]$ with empty locus at infinity and affine quotient dimension $D_I = d_z^8 \cdot 3^{R_P}$ (`deg-5`/`deg-23` gaps produce no degree falls; codim-9 $\Lambda=0$ solutions are filtered out).
2. *(Koszul-syzygy LT invariance)* Under weighted graded reverse lexicographic order (`wgrevlex`), $\phi$ preserves monomial order and commutes with $\mathrm{lcm}$, so the reduced `wgrevlex` Gröbner basis of $\langle \tilde{f}^{\mathrm{top}} \rangle$ equals $\phi(G_z)$. Because regularity implies the syzygy module of $(\tilde{f}_0^{\mathrm{top}},\dots,\tilde{f}_7^{\mathrm{top}})$ is generated strictly by the Koszul syzygies $\tilde{f}_j^{\mathrm{top}} e_i - \tilde{f}_i^{\mathrm{top}} e_j$, any non-Koszul representation of $0$ among top forms lifts to an affine identity $\sum q_i \tilde{f}_i$ whose top cancelation reduces modulo Koszul syzygies to lower signature without introducing any new leading terms outside $\langle \phi(\mathrm{LT}_{\mathrm{grevlex}}(\langle F \rangle)) \rangle$. Hence:
   $$\mathrm{LT}_{\mathrm{wgrevlex}}(I) = \mathrm{LT}_{\mathrm{wgrevlex}}(I^{\mathrm{top}}) = \bigl\langle \phi\bigl(\mathrm{LT}_{\mathrm{grevlex}}(\langle F \rangle)\bigr) \bigr\rangle.$$
3. *(F5 vs plain F4 solving degree)* Every signature-filtered active F5 reduction and reduced GB generator is strictly bounded in weighted degree by:
   $$d_{\mathrm{sol}}^w \le 3 D_{\mathrm{reg}}(F) = 3\bigl(8(d_z - 1) + 1\bigr) = 24 d_z - 21,$$
   strictly below the unsharpened Macaulay bound $D_{\mathrm{reg}}^w = 24 d_z - 23 + 2 R_P$ for all $R_P \ge 2$ (`27 < 41` for `(2,8,1)`; `171 < 185` for `(4,8)`). While plain Buchberger/F4 without Koszul filtering executes redundant verification pairs up to degree $d_{\mathrm{sol}}^w + 3$ (reducing identically to zero, while non-cube normal forms span up to $D_{\mathrm{reg}}^w - 1$), F5 Koszul filtering discards all such zero-reducing pairs.

*Empirical Regularity Scope*: On `(4, 8)` ($d_z = 8$), Section 3 directly establishes $V_{\mathbb{P}^1}(F) = \emptyset$ and $V_{\mathbb{P}^2}(F) = \emptyset$ over $\overline{\mathbb{F}}_p$ on generic planes through $\ker(b_{(3)})$, alongside $F(z^*) \neq 0$, `8/8` Jacobian rank, and the exact `deg-23` gap; full $8$-variable regularity of $F$ at $d_z = 8$ over $\overline{\mathbb{F}}_p$ remains an empirically corroborated regularity assumption, so conservative $D_{\mathrm{reg}}^w$ complexity figures are retained alongside $d_{\mathrm{sol}}^w$ below.

### 2.3 $1/p$ Lift, Outer Diversity & F4/FGLM Complexity Table ($N = 8$)
Solving $\tilde{f}_0=\dots=\tilde{f}_7=0$ ($\Lambda \neq 0$) enforces $H_8(x)=H_8(y)$; lane 8 matches $\pi(x)_8-\pi(y)_8 = -(x_8-y_8)$ with probability $1/p$ ($\log_2 p = 30.9887$ bits), requiring $\approx p$ outer solves. Across the first 20 subsets $Z_0 \subset \{0,\dots,15\}$ on `(2,8,1)` and `(4,8)` (`r02/results/krylov_icml_metrics.json`), all 20 satisfy $\mathrm{rank}(L)=8$, coordinate-union rank $\ge 8$ against $Z_{0,0}$, and `20/20` pairwise-independent $\hat{\delta}_1$ directions (`rank=2`), confirming $\binom{16}{7} p / 2 \approx 2^{43.47} \gg p$ genuinely distinct outer slices.

**Complexity Convention (matching the Nov 2024 EF Survey)**: Following standard algebraic cryptanalysis conventions, we report asymptotic operation exponents $\log_2(M(d_{\max})^\omega)$ for F4/F5 Macaulay linear algebra ($\omega \in \{2.81, 2.37\}$) and $\log_2(N D_I^c)$ for change-of-order FGLM ($c=3$ classical dense; $c=2.81, 2.37$ fast linear algebra; sparse Krylov/Wiedemann FGLM scales as $O(N D_I^2)$), omitting small constant prefactors, polylogarithmic factors, RAM footprint, and negligible univariate Cantor-Zassenhaus root-finding $\tilde{O}(D_I \log p)$. Note that classical dense $O(N D_I^3)$ FGLM exceeds $\mathrm{F4}_{\mathrm{sol}}(2.37)$ on `(2,8,1)`, `(2,9,1)`, and `(4,5)..(4,8)` (every sub-birthday attack target except `(4,1)`), so those $\omega = 2.37$ totals rely on fast ($c=2.37$) or sparse Wiedemann FGLM.

| Target | $(R_P, d_z)$ | $D_{\mathrm{reg}}^w$ | $d_{\mathrm{sol}}^w$ | $\log_2 M_{\mathrm{reg}}$ | $\log_2 M_{\mathrm{sol}}$ | $\mathrm{F4}_{\mathrm{reg}}$ (2.81 / 2.37) | $\mathrm{F4}_{\mathrm{sol}}$ (2.81 / 2.37) | $\log_2 D_I$ | $\mathrm{FGLM}$ (3 / 2.81 / 2.37) | $\ell=9$ Lift ($\omega=2.81 / 2.37$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `(2,8,1)` | `(8, 2)` | 41 | **27** | 28.75 | **24.49** | 80.78 / 68.13 | **68.81 / 58.04** | 20.68 | 65.04 / 61.11 / 52.01 | **99.80 / 89.03** |
| `(4,1)` | `(1, 8)` | 171 | 171 | 33.69 | 33.69 | 94.68 / 79.86 | 94.68 / 79.86 | 25.58 | 79.75 / 74.89 / 63.64 | **125.67 / 110.84** |
| `(4,5)` | `(5, 8)` | 179 | **171** | 40.29 | **39.78** | 113.21 / 95.48 | **111.78 / 94.28** | 31.92 | 98.77 / 92.71 / 78.66 | 142.77 / **125.27** |
| `(4,6)` | `(6, 8)` | 181 | **171** | 41.93 | **41.30** | 117.84 / 99.38 | **116.06 / 97.88** | 33.51 | 103.53 / 97.16 / 82.42 | 147.05 / **128.87** |
| `(4,7)` | `(7, 8)` | 183 | **171** | 43.58 | **42.82** | 122.46 / 103.29 | **120.33 / 101.49** | 35.09 | 108.28 / 101.62 / 86.17 | 151.32 / **132.48** |
| `(4,8)` | `(8, 8)` | 185 | **171** | 45.23 | **44.34** | 127.09 / 107.19 | **124.60 / 105.09** | 36.68 | 113.04 / 106.07 / 89.93 | 155.59 / **136.08** |

---

## 3. Empirical Regularity, $d_z = 8$ Vanishing, $R_P = 9$ Frontier & Concrete Witnesses

### 3.1 Exact LT Preservation, Koszul Filtering & `wgrevlex` Probing (`r02/results/macaulay_dsol_probe.json`, `r03/results/f5_koszul_and_dz8_probe.json`)
Across both Cauchy and Plonky3 MDS:
- **Inhomogeneous `wgrevlex` vs Koszul-Filtered F5**: On all 8 tested slices (`(2,8,1)` `(u_0,u_1)`, `(2,7,1)` `(u_0,u_7)` with $3D_{\mathrm{reg}}(F)=9$; `(2,8,1)` `(u_0,u_1,u_2)` and `(2,7,1)` `(u_0,u_1,u_7)` with $3D_{\mathrm{reg}}(F)=12$), reduced GBs satisfy **`LM(G_u) == phi(LM(G_z))`** identically, **`max_gb_deg == max_useful_spoly_deg == 3*D_reg(F)`**, and **`active_pairs_above_cap == 0`** (whereas dense random `deg-6` 2-var hits `11`). The only higher-degree Buchberger verification steps (`max_spoly_deg = 12` on `N=2`, `15` on `N=3`) are strictly **`1`** (`N=2`) and **`2`** (`N=3`) zero-reducing verification pairs above the cap, confirming Theorem 1a's F5/Koszul reduction directly.
- **Direct Full $t=16$ `(4, 8)` ($d_z = 8$) Projective Regularity over $\overline{\mathbb{F}}_p$**:
  - `kernel_jacobian_48`: On both MDS, $F(z^*) \neq 0$ at $z^* = \ker(b_{(3)})$ and `8/8` Jacobian rank at 3 random $z \in \mathbb{F}_p^8$.
  - **1-plane ($\mathbb{P}^1$) & 2-plane ($\mathbb{P}^2$) through $z^*$ (`r03/solvers/dz8_and_rp9_probe.py`)**: On `n=2`, homogeneous resultants `poly_resultant(f_0, f_1, p) != 0` prove $V_{\mathbb{P}^1}(F) = \emptyset$ over $\overline{\mathbb{F}}_p$ with exact Macaulay Hilbert function `[1..8..1, 0]` (`HF(15)=0`, `dim=64`). On `n=3`, exact homogeneous Macaulay ranks over `d = 0..22` yield `[1,3,6,10,15,21,28,36,42,46,48,48,46,42,36,28,21,15,10,6,3,1,0]` (`HF(22)=0`, `dim=512`), matching $(1+\dots+t^7)^3$ and proving $V_{\mathbb{P}^2}(F) = \emptyset$ over $\overline{\mathbb{F}}_p$ on generic 2-planes through $z^*$.
- **$R_P = 9$ Sharp Symmetric Frontier (`r03/solvers/dz8_and_rp9_probe.py`)**: Taking $|Z_0|=6, |A|=10$ ($\ell_{\mathrm{in}}=8$) yields a 2D $\hat{\delta}_1$-kernel ($\binom{16}{6}(p+1)(p/2) \approx 2^{73.94} \gg p^2$ outer slices), 1D $\hat{\gamma}$ across 9 partial rounds, full `rk(L_7) == 7`, and rank-2 cubic compatibility (`rk_compat_top_z == 2`) on both MDS (`tau=2736` Cauchy, `1639` Plonky3). Eliminating $(w_0,\dots,w_5,\Lambda)$ leaves 7 DoF across all $N=9$ variables (`2 deg-3` compatibility + `7 deg-(3d_z)` `out_len=7` equations, requiring a $+2\log_2 p = 61.98$ lift to $\ell=9$): for asymmetric `(2,9,1)` ($N=9$: `2 deg-3 + 7 deg-6`, $d_{\mathrm{sol}}=24$, $D_{\mathrm{reg}}=40$), $\ell=9$ lift $\mathrm{F4}_{\mathrm{sol}}(2.37) + 2\log_2 p = 59.73 + 61.98 = \mathbf{121.70} < 128$ (`135.30` unsharpened); for symmetric `(4,9)` ($N=9$: `2 deg-3 + 7 deg-24`, $d_{\mathrm{sol}} = 3(7\cdot 7 + 1) = 150$, $D_{\mathrm{reg}}=166$), $\mathrm{F4}_{\mathrm{sol}}(2.37) + 2\log_2 p = 111.42 + 61.98 = \mathbf{173.40} > 139.45$ (`176.42` unsharpened), establishing **`(4, 8)` (12 rounds)** as the sharp $R_F = 4$ sub-birthday frontier.

### 3.2 Concrete Verified `out_len=2` (`12/12`) & End-to-End GB + Stickelberger `out_len=3` (`6/6`) Witnesses
Using bivariate resultants on `(u_6, u_7)` (`r02/witnesses/collisions_krylov_icml_out2.json`) yields **12/12** verified `out_len=2` collisions through 12-round `(4, 8)`; solving full 3-variate `wgrevlex` GB + Stickelberger transpose multiplication matrices $M_{u_7}^T$ + Krylov minimal polynomials (`r03/solvers/krylov_icml_gb_out3.py`, `r03/witnesses/collisions_krylov_icml_gb_out3.json`) yields **6/6** verified `out_len=3` (93-bit) collisions through `(2, 8, 1)` (`dim=216`):

| Suite | MDS | Target | Rounds | `out_len` | Method / `dim` | Trials | Time (s) | Digest `hx` |
|---|---|---|---:|---:|---|---:|---:|---|
| `out2` | `cauchy` / `plonky3` | `(2,6,1)..(2,8,1)` | 9–11 | 2 | Biv. Resultant | 1–2 | 0.013–0.170 | `6/6` passed (`[115856311, 2084228119]` at `(2,8,1)`) |
| `out2` | `cauchy` / `plonky3` | `(4,6), (4,7)` | 10–11 | 2 | Biv. Resultant | 1–3 | 0.291–3.329 | `4/4` passed (`[813480575, 1135174153]` at `(4,7)`) |
| `out2` | `cauchy` | `(4,8)` (`R_F=4`) | 12 | 2 | Biv. Resultant (`deg<=576`) | 1 | 21.773 | `[1578659725, 792014315]` |
| `out2` | `plonky3` | `(4,8)` (`R_F=4`) | 12 | 2 | Biv. Resultant (`deg<=576`) | 2 | 29.932 | `[546453282, 1587105619]` |
| `gb_out3` | `cauchy` | `(2,6,1)` | 9 | 3 | GB+Stickelberger (`dim=24`) | 2 | 0.149 | `[1363134608, 1491026702, 1362950169]` |
| `gb_out3` | `plonky3` | `(2,6,1)` | 9 | 3 | GB+Stickelberger (`dim=24`) | 2 | 0.141 | `[141495025, 1254521840, 1124853051]` |
| `gb_out3` | `cauchy` | `(2,7,1)` | 10 | 3 | GB+Stickelberger (`dim=72`) | 1 | 0.588 | `[2034264342, 809601881, 1108631136]` |
| `gb_out3` | `plonky3` | `(2,7,1)` | 10 | 3 | GB+Stickelberger (`dim=72`) | 2 | 0.989 | `[758042311, 135396594, 1969647012]` |
| `gb_out3` | `cauchy` | `(2,8,1)` | 11 | 3 | GB+Stickelberger (`dim=216`) | 1 | 5.412 | `[1244749603, 92826696, 285067147]` |
| `gb_out3` | `plonky3` | `(2,8,1)` | 11 | 3 | GB+Stickelberger (`dim=216`) | 1 | 6.404 | `[1619632501, 490208356, 1173234601]` |

---

## 4. Theorem 2: Practical Gray-Code $(m=1, k_2=1)$ Collisions & Cubic-Bijection Speedup

### 4.1 Exact Backward Equation & $2/p$ Double-Target Rate
For $R_F = 2$, $r = 15 - \ell$ prefix zero-diff partial rounds, $m = 1$ active round $r$, and $k_2 = 1$ suffix zero-diff round $r + 1$ ($R_P = 17 - \ell$ total partial rounds):
1. Solving $M^{-1}_{0..\ell-1}v = 0$, $(M^k v)_0 = 0$ ($k=0..r-1$), and $(M^{r+1} v)_0 + M_{0,0} d_{0,\mathrm{base}} = 0$ gives a unique 1D kernel $(v, d_{0,\mathrm{base}}) \in \mathbb{F}_p^{17}$.
2. Picking smallest $\alpha \ge 1$ (`alpha=2` Cauchy, `alpha=1` Plonky3) making $\mu_0^2 = 3^{-1}\bigl((a_0 + d_{0,\mathrm{base}})a_0^{-1} - (\alpha a_0)^2\bigr)$ ($a_0 = (M^r v)_0$) a nonzero square and all entries of $\Delta_{\mathrm{final}} = \alpha(M^{r+2} v + d_{0,\mathrm{base}} M^2 e_0)$ nonzero gives two valid round-$r$ midpoints $\pm \nu_0 = \pm \mu_0(\mu_0^2 + 3(\alpha a_0)^2)$ (possible because $p \equiv 2 \pmod 3 \implies (\frac{-3}{p}) = -1$).
3. Inverting from pre-S-box midpoint $Y_\epsilon = M W_{\mathrm{mid}}^{(r+1)} + c^{(\mathrm{last})}$ ($Y' := Y_\epsilon - c^{(\mathrm{last})}$) yields the exact hit test with rate $2/p$ ($\approx p/2 \approx 2^{30}$ expected trials):
   $$s_2 + c_0\bigl(S^{-1}(s_1) - s_1\bigr) \equiv T_\pm \pmod p, \qquad s_1 := (M^{-1} Y')_0,\; s_2 := (M^{-2} Y')_0,\; c_0 := (M^{-1})_{0,0},$$
   where $T_\pm = (M^{-1} c^{(r+1)})_0 \pm \nu_0$.

### 4.2 Cubic-Bijection Reduction ($39 \to 4$ Muls) & Machine-Backed Provenance
Solving dependent squares $z_{0..\ell-1} = b + A z_{\ell..15}$ with $z_{\ell..14} = y_{\ell..14}^2$ shrinks quadratic-residue search to $\le \ell + 1$ integer `jacobi32` calls per $2^{16}$ sign vector block $\epsilon \in \{\pm 1\}^{16}$. Inside the Gray-code loop, because $\gcd(3, p-1) = 1$ and $c_0 \neq 0$, cubing both sides gives an exact bijection equivalence replacing 38-mul $S^{-1}(s_1)$ + 1 mul ($39$ Montgomery muls) with **4 Montgomery multiplications**:
$$\bigl(u + T_\pm\bigr)^3 \equiv c_0^3 s_1 \pmod p, \qquad u := c_0 s_1 - s_2.$$
In a controlled paired inner-loop benchmark (`r03/solvers/gray_bench_compare.c`, `r03/results/gray_benchmark_provenance.json`) over identical 50 blocks (`3,276,800` candidates, `hits_match=true`), runtime dropped from `0.3791s` (`8.643M/s`) to **`0.0350s` (`93.732M/s`, `10.845x`)** on `289_cauchy` and from `0.3289s` (`9.962M/s`) to **`0.0335s` (`97.853M/s`, `9.822x`)** on `289_plonky3`. End-to-end single-core `nice -n 15` searches solved **4/4 concrete witnesses** (`r02/witnesses/collisions_rf2_gray.json`):

| Target | $(R_F, R_P, \ell)$ | MDS | Bits | Block | Mask | Sign | Tested Candidates | C Time (s) | Mean Rate | Digest `hx` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `289_cauchy` | `(2, 8, 9)` (10 rd) | `cauchy` | 279 | 23062 | 47705 | $+1$ | 1,511,445,394 | 225.227 | 6.711M/s | `[873246937, 1424997204, 548479232, 30552218, 2026741249, 2011427448, 720497482, 1663061611, 1904385286]` |
| `298_cauchy` | `(2, 9, 8)` (11 rd) | `cauchy` | 248 | 17503 | 34322 | $-1$ | 1,147,141,091 | 62.326 | 18.405M/s | `[1594056728, 1398952321, 1216143200, 161426139, 1185191765, 897860593, 1143201564, 656329627]` |
| `289_plonky3` | `(2, 8, 9)` (10 rd) | `plonky3` | 279 | 8637 | 28515 | $+1$ | 566,053,444 | 38.919 | 14.544M/s | `[815182786, 240964399, 1383637779, 800737311, 698809529, 2079363854, 1812899961, 1646390383, 341842905]` |
| `298_plonky3` | `(2, 9, 8)` (11 rd) | `plonky3` | 248 | 25328 | 46400 | $-1$ | 1,659,951,489 | 143.056 | 11.604M/s | `[923391989, 1425615637, 1103682312, 1647025269, 466352579, 161173424, 1286266644, 1895138758]` |

---

## 5. Dual-Verifier Cleanroom Reproducibility & Release Package

Every solver, benchmark, and check executes under `./tools/run_guarded.sh` (`1` core, `<= 512 MiB`, `<= 85s` per-invocation cap; cumulative multi-slice Gray-code searches ran `38.92s–225.23s`):
1. **Python Reference Verifier (`verifier/verify_poseidon31.py`)**: `--self-test` + `--verify-witness` across all 6 witness JSONs (`8 + 2 + 2 + 12 + 4 + 6 = 34` witnesses).
2. **Zero-Shared-Code Independent C99 Verifier (`r03/release/indep_verify_c99.c`)**: Independent standard-libc C99 implementation of Cauchy/Plonky3 MDS (with $2\times 2$ minor checks), Grain LFSR, permutation, and compression mode verifies canonical Plonky3/Cauchy/T3 vectors plus **`34/34` positive witnesses and `34/34` perturb-1 (`x[0]+1`) negative controls**.
3. **One-Command Cold Replay (`r03/release/verify_all.py`)**: Replays both verifiers, cold probe/benchmark scripts (`f5_koszul_probe.py`, `dz8_and_rp9_probe.py`, `record_gray_provenance.py`, `krylov_icml_core.py`), schema completeness, and `< 2 MiB` hygiene under `env -i` to produce `r03/lead_audit/cleanroom_replay_r03.json`.
