# PC-141 / YM-R16: Independent Verification and Comparison of the 2D `O(3)` Massive Continuum Limit

**Status:** Independent verification & comparison (`claim_type: "partial_result"`). Does **not** re-prove from scratch every analytic RG/cluster/Whitney estimate across the 122-page `O(3)` and 102-page `O(4)` manuscripts, and does **not** formalize the continuum limit or spectral gap in Lean.

## 1. Executive Verdict

We audited the October 4, 2026 `O(3)` continuum-limit manuscript (`massive-continuum-o3.pdf`, 122 pages), its cited companion `O(4)` manuscript (`[28]`, `o4-paper.pdf`, 102 pages, September 23, 2026), the downstream `o3-particle-pole.pdf` (26 pages, October 4, 2026, scope boundary only), and the Lean formalization descriptor `lean/docs/215.md` alongside `lean/ComparatorChallenges/ClassicalON.lean` and `exp-decay-on.pdf` (20 pages, September 23, 2026), all pinned at `openai/math` commit `25d68c071b4859f800ddbe07a3d51f37830104d2`.

1. **No fatal mathematical defect found in the audited `O(4) -> O(3)` transfers, Theorems 1.1–1.2, Corollary 1.3, or §15.3.** Every one of the **128 unique `\Rref` labels (168 total invocations)** used in the `O(3)` LaTeX body resolves cleanly in `o4-paper.pdf` with exact equation/lemma/theorem numbering and dimension-compatible hypotheses. All `S^3 -> S^2` angular, Bessel, Jacobian, single-spin cumulant, Fisher, stiffness, inclined-blocking, `C_4`, Newton, calibration, doubling, OS-growth, and canonical-uniqueness identities checked analytically and by `python-flint` (80-dps / ~265-bit Arb) + exact `Fraction` arithmetic pass.
2. **Concrete errata identified — all benign / non-fatal:**
   - **Erratum E1 (`reference-locators.tex`):** **13 misnumbered** entries (including `lem:alignment` and `prop:upper`), **1 stale** key (`eq:block-increment`), and **1 omitted** label (`free:schur-energy`, actual `O(4)` Eq. `(4.6)`) relative to compiled `o4-paper.pdf` (confirmed `Lemma 8.10`, `Proposition 10.1`, `(8.41)`, and `(8.42)` are all absent from the compiled PDF). **Impact: zero**, because **0 of these 14 discrepant entries** is invoked via `\Rref` in the `O(3)` body.
   - **Erratum E2 (`preliminary.tex:156–166`):** Minor factor-of-2 slip in the opposite-rotation current extraction (`f = arcsin(h/N)` gives `2 sin f = 2h/N`, so multiplying by `N` extracts `2 h_e` instead of `h_e`; requires `N/2`, absorbed into `C_r`).
   - **Erratum E3 (`free.tex:570–577`, `preliminary.tex:591, 774, 868–882`):** Minor wording/compression slips (coarse vs fine momentum variable name for `Π`, vertex quaternion double-cover branch wording, compressed `XY × Ising` conditioning order, and `C log B` alias for `A_0 log B`). None breaks any stated bound.
3. **Critical Lean scope mismatch (`lean/docs/215.md`):** Although its heading reads `# Canonical O(3) continuum limit and exact O(4) mass asymptotics`, `lean/docs/215.md` and `ClassicalON.lean` formalize **only** `exp-decay-on.pdf`: finite-volume **free-boundary** square-lattice subgraphs with edge strengths `0 <= b_e <= beta` and `n >= 3`, asserting `exists A, m > 0` with `0 <= <sigma_x . sigma_y> <= A exp(-m|x-y|)`. Excluded: periodic boundary conditions, thermodynamic limit, transfer-matrix/Hamiltonian gap, continuum limit, OS axioms, nonzero connected 4-point correlation, and `O(4)` mass bounds/asymptotics.
4. **Relationship to sharp asymptotic-freedom scaling (GitHub issue `#4120`):** The `O(3)` manuscript proves `beta_N = H + (log L)/(2 pi) N + O(log(N+1))` and `L^{-N(beta_k)} xi_{beta_k} -> ell(s) > 0` (Theorem 1.1–1.2, §15.3), which implies `(log xi_2(beta))/beta -> 2 pi` for the periodic continuum limit (rather than re-proving free-boundary `#4120` directly). Because `kappa_infty` is **never evaluated** (`shooting.tex:69–71`), the sharp two-loop `beta^{-1}` prefactor is **not** proved in `massive-continuum-o3.pdf`.
5. **Downstream scope boundary (`o3-particle-pole.pdf`):** Contains **10 `\cite{OpenAI-O3}` sites** (`01-introduction.tex:9, 15, 75`; `02-inputs.tex:20, 34, 86, 92, 95, 96`; `03-transfer.tex:24`) naming **12 results/sections** (`Theorem 1.2`, `Proposition 2.1`, `Propositions 8.1, 8.3`, `Theorem 8.4`, `Section 8.2`, `Propositions 10.1, 10.2, 10.3, 11.3, 11.4`, plus `Proposition 11.5` in uncited prose at `02-inputs.tex:88`, including exact constants `2^{-10}` and `64^{-1} 2^{-2^k}`). It consumes the trajectory construction (`Theorem 1.2`, not canonical `Theorem 1.1`) to isolate a one-particle pole `rho = Z delta_{m_1^2} + rho_rest`, which lies beyond `YM-R16`.

## 2. Primary Sources and Exact Checksums

Repository: `https://github.com/openai/math`, commit `25d68c071b4859f800ddbe07a3d51f37830104d2`.
PDF text extraction used Ghostscript `9.52` (`gs -sDEVICE=txtwrite`), verified against the corresponding LaTeX `build/` trees in the same commit.

| Artifact | Bytes | Pages | SHA-256 | Role |
|---|---:|---:|---|---|
| `massive-continuum-o3.pdf` | 1,036,781 | 122 | `e75bfb353c2d3374503bbb899eb01dc21c94ed49fede6b3eb48f7ffce64527b2` | Primary `O(3)` target |
| `o4-paper.pdf` (`[28]`) | 961,282 | 102 | `e87f407df77777cadabcce10347533a68e7744be365ecd40c9602acc1129baac` | Imported `O(4)` companion |
| `o3-particle-pole.pdf` | 458,223 | 26 | `302c6b61d389fbb901805a139403c61d60aebff745f32641172a55d66788384c` | Downstream scope check only |
| `exp-decay-on.pdf` | 385,951 | 20 | `9c94c692eda095e40eac070fba05a3e5340b023e9afb4ce873cefa4d5a361c66` | Actual target of Lean `215.md` |
| `lean/docs/215.md` | 1,031 | — | `41ed31b3d5b0f9c0ce5df3604527f17b26eec23b225a7a2184f5a9c2d936ac30` | Lean scope doc |
| `lean/ComparatorChallenges/ClassicalON.lean` | 1,961 | — | `c2f5f88455b811eb6b56c1ae80ff91f4e398e18e7c7fbeee6daca8da4122d696` | Lean comparator statement |

**Path note:** `o3-particle-pole.pdf` resides in `preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026/`, not inside the `massive-continuum-o3` directory.

**Overlap check:** Live GitHub issue/PR search (`OpenRSI-Foundation/physics-commons`, open + closed) and local `commons_contributions.json` show **zero** prior solution or PR for `YM-R16` / `massive-continuum-o3` / `o3-particle-pole`. The only related open issue is `#4120` (asking for the sharp `2 pi` correlation-length exponent of 2D classical `O(3)`).

## 3. Audit of Main Statements (Theorems 1.1–1.2, Corollary 1.3, §15.3)

| Statement | Source location | What is asserted | Audit status |
|---|---|---|---|
| **Theorem 1.1** (Canonical continuum limit) | `introduction.tex:61–81`, proof `uniqueness.tex:168–222` | Periodic limit `mu_beta` exists for large `beta`; `0 < chi_beta, xi_beta < infty`, `xi_beta -> infty`; joint convergence in law & all moments of `Psi_beta(f) = (xi_beta sqrt(chi_beta))^{-1} sum_x f(x/xi_beta) . q_x` as `beta -> infty` through all real values; strong `S'((R^2)^n)` convergence; `chi = xi_2 = 1`; coincides with Theorem 1.2 after unique positive length/field rescaling. | Architecture sound. Subsequence argument for non-metrizable strong `S'` topology (`uniqueness.tex:196–202`) is valid (first-countable argument: a sequence staying outside a fixed neighborhood `U` has a subsequence converging in `U`, contradiction). `beta in [vartheta_N, vartheta_{N+1})` gives `s(beta) in [0, 2 gamma] subset I = (-R, R)` for `R > 4(|d| + gamma + 1)`. Full analytic prerequisites are NOT independently re-proved here. |
| **Theorem 1.2** (Trajectory construction & OS/gap/non-Wick) | `introduction.tex:95–131` | Dyadic `L > 1`, `H > 0`, `a_N = L^{-N}`, `beta_N = H + (log L)/(2 pi) N + O(log(N+1))`, `B_N > 0`; joint convergence + `S'` convergence (plane and periodic tori); OS axioms + factorial bound `|S_n(F)| <= C^n n! sup (1+|x|^2)^{2n} |F(x)|`; unique vacuum `Omega`, `Omega^perp != {0}`, `H_phys|_{Omega^perp} >= m I` (`m > 0`); nonzero connected 4-point distribution on strictly time-separated smooth tests. | `O(4) -> O(3)` adaptation, `OS75` linear growth (`s=4, D=2`: `C^n n! <= e^C (n!)^2`), equal-time surface removal (rotation invariance + Tonelli + nonnegative Radon `S_{2n}`), nonzero `Omega^perp` (`1/3 + o_H(1) > 0`), and separated 4-point cumulant (`-2/15 + o_H(1) != 0`) check out. Full RG/cluster/Morrey/Whitney chain is NOT independently re-proved here. |
| **Corollary 1.3** (Canonical physical properties) | `introduction.tex:141–150`, proof `uniqueness.tex:224–249` | Transfers OS axioms, factorial bounds, unique vacuum, `Omega^perp != {0}`, full positive gap `H_can = ell_sh H_phys`, and nonzero separated connected 4-point correlation to the canonical hierarchy. | Valid unitary equivalence under positive dilation `phi_can(f) = (ell_sh sqrt(m_sh))^{-1} phi_sh(f(./ell_sh))` (`fields.tex:724–729`, `uniqueness.tex:212–216`). Positivity of `ell_sh, m_sh` preserves strict time separation and nonzero fourth power of the field factor. |
| **§15.3** (`lem:dense-periods` & uniqueness) | `uniqueness.tex:98–164` | Two scale relations `(G_{s-gamma}, ell(s-gamma)) = (G_s, L^{-1} ell(s))` and `(G_{s+d}, ell(s+d)) = ((O_pm^{-1})_* G_s, 5^{-1} ell(s))` with `2R - |d| > gamma` force `SO(2)` invariance and `s`-independence. | Checked algebraically and rigorously in `verify.py` Suite 3 & Suite 6: `2 cos theta = 6/5 not in Z` (and `2 cos 2 theta = -14/25 not in Z`) proves `theta/pi not in Q` (rational algebraic integer test); `5^{-q} = L^p` impossible for dyadic `L = 2^k`, `q >= 1`, `p in Z` by 5-adic valuation; `R > 4(|d| + gamma + 1)` guarantees `2R - |d| > gamma` and `[0, 2 gamma] subset (-R, R)`. |

## 4. Complete `O(4) -> O(3)` Transfer Dictionary

Every dimension-dependent constant checked between `o4-paper.pdf` (`D=3, n=4, S^3`) and `massive-continuum-o3.pdf` (`D=2, n=3, S^2`):

| Quantity | `O(4)` (`S^3`, `D=3`, `n=4`) | `O(3)` (`S^2`, `D=2`, `n=3`) | Verified? |
|---|---|---|---|
| Normalized single-bond partition `z_D(b)` | `2 e^{-b} I_1(b) / b` (subleading `-3/(8b) - 3/(16b^2) + ...`) | `(1 - e^{-2b})/(2b) = e^{-b} sqrt(pi/(2b)) I_{1/2}(b)` (zero `1/b^k` perturbative terms!) | Arb 80-dps (`b = 1/2, 1, 5, 15, 20, 100`), error `< 10^{-60}` (`Suite 1a–c`) |
| Geodesic Jacobian `J_D(u)` | `(1/(2 pi^2)) (sin|u|/|u|)^2`, `J_3(0) = 1/(2 pi^2)` | `(1/(4 pi)) sin|u|/|u|`, `J_2(0) = 1/(4 pi)` (`rg.tex:318`) | Arb 80-dps (`Suite 1d`) |
| Gaussian completion `kappa_g^{(D)} = (2 pi g^2)^{D/2} J_D(0)` | `sqrt(2/pi) g^3`, det coeff `3/2` | `g^2/2 = 1/(2b)`, det coeff `1` (`rg.tex:391`) | Arb 80-dps (`Suite 1d`) |
| Cap measure (radius `r`) | `S^3`: `(r - sin r cos r)/pi ~ 2 r^3/(3 pi)`; density `c H^{-3/2}` | `S^2`: `sin^2(r/2) ~ r^2/4`; `c' H^{-1}` (`comparison.tex:135`), fill density `C/t^2` (`comparison.tex:326`) | Arb 80-dps (`Suite 1d`) |
| Single-spin moments `E[(U^1)^2], E[(U^1)^4]` | `1/4, 1/8` | `1/3, 1/5` (`os.tex:410–411`) | Exact `Fraction` (`Suite 1e`) |
| Fourth cumulant `kappa_4 = -6/(n^2(n+2))` | `-1/16` | `-2/15` (`os.tex:435`) | Exact `Fraction` + 1D chain (`Suites 1e, 5b`) |
| Nearest-neighbor positivity floor `C_beta(e)` | `>= (beta/16) e^{-7 beta}` | `>= (beta/9) e^{-7 beta}` (`volume.tex:41`) | First Griffiths for all `O(n)` + Arb check on 1D chain (`Suite 1f`) |
| Lie-bracket factor in `D_u s_e` | `SU(2)`: factor `1` (`2 j(uF')`) | `SO(3)`: factor `1/2` (`E_e(u_y-u_x) + (1/2)(u_y+u_x) x s_e`) | Exact `Fraction` over 3 non-trivial rational triples (`Suite 2a`) |
| Variance gain & stiffness constant | `log(ell)/pi`, `pi h + ...` | `log(ell)/(4 pi)`, `4 pi h + C_D sqrt(B log B)` (`preliminary.tex:586–591`) | Arb 80-dps (`Suite 2c`) |
| Initial reduction exponent | `O(4)` scale | `2 pi b u + 4 pi b (1 - 3u/4) = (4 pi - pi u) b`, with `4 pi + 1 < 16` (`preliminary.tex:687`) | Arb 80-dps (`Suite 2c`) |
| Fisher identities (`Y = nabla z`, `z = v . q`) | `S^3`-specific coefficients | `E[(YF)^2] = E[Hess F(Y,Y) - 3zYF]`, `E[zYF] = 1 - 3M` (`preliminary.tex:654–655`) | Arb 80-dps on `F(q) = -b z` at `b = 1/2, 1, 3, 10` (`Suite 2d`) |
| Kinetic drift `D_0 alpha_infty = -3D(D-1) log L / (4 pi)` | `D=3, D_0=9/2 => alpha_infty = -(log L)/pi` | `D=2, D_0=3 => alpha_infty = -(log L)/(2 pi)` (`shooting.tex:62–63`) | Arb 80-dps + exact `T_2^2` Bessel checks (`Suite 4`) |
| `c_log = -kappa_infty / gamma` | `1/(2 pi)` (two-loop universal for `O(n)`) | `1/(2 pi)` (not used/evaluated in `shooting.tex:69–71`) | Algebraic check (`Suite 4d`) |
| Tangent stabilizer & odd RG slots | `O(3)` on `R^3` | `O(2)` on `R^2` forces `P_5 = I_3 = 0` (`rg.tex:32, 846`) | Structural check (`Suite 6e`) |

**`\Rref` Audit Summary:**
- `reference-locators.tex` entries: **358**
- `o4-paper` total `\label`s: **358**
- `\Rref` invocations in `O(3)` body (comments stripped): **168 total, 128 unique**
- Invoked `\Rref` labels missing or misnumbered in compiled `o4-paper.pdf`: **0**

## 5. Independent Analytical and Certified Numerical Checks (`verify.py`)

All checks run deterministically via `sh verify.sh` using Python standard library, exact `Fraction`, and 80-dps (~265-bit) `python-flint` `arb` ball arithmetic (no network calls, no external data files, ~6.3 s total wall time):

1. **Suite 1 — Angular integrals, Jacobians, caps, single-spin moments, positivity floor:**
   - `z_2(1) = 0.432332358382`, `z_3(1) = 0.415820830699`.
   - `z_2` formula vs `I_{1/2}` and sinh series agree to `< 10^{-65}`; `log(2 b z_2(b))` vanishes to `< 10^{-70}` at `b = 100`.
   - `z_3` Bessel vs 128-point periodic trapezoidal integral `(2/pi) int_0^pi e^{-b(1-cos t)} sin^2 t dt` agrees to `< 10^{-60}` at `b = 1/2, 1, 5, 15`; at 120 dps and `b = 100`, `|log(sqrt(pi/2) b^{3/2} z_3(b)) + 3/(8b) + 3/(16b^2)| <= b^{-3}`.
   - Exact `kappa_g^{(2)} = 1/(2b)`, `kappa_g^{(3)} = sqrt(2/pi) g^3`, cap inequalities & small-`r` limits (`1/4` on `S^2`, `2/(3 pi)` on `S^3`), `kappa_4(n) = -6/(n^2(n+2))` (`-2/15` for `O(3)`, `-1/16` for `O(4)`), and 1D nearest-neighbor floors `(b/9) e^{-7b}` / `(b/16) e^{-7b}` at `b = 2`.
2. **Suite 2 — `SO(3)` rotation/Ward/Fisher identities & `XY × Ising`:**
   - Exact `Fraction` proof checks for `D_u s_e = E_e(u_y - u_x) + (1/2)(u_y + u_x) x s_e`, `D_f A`, `D_f^2 A`, `|a^T E_e a| <= 1`, and Ward bracket sign.
   - Direct check of Erratum E2: `N (sin f - sin(-f)) / h = 2` to `< 10^{-70}` for `f = arcsin(h/N)`.
   - Exact `S^2` Fisher identities on `F(q) = -b z` (`Z = 2 sinh(b)/b`, recurrence for `I_k`) verified to `< 10^{-60}` at `b = 1/2, 1, 3, 10`.
   - Discrete `Z^2` log-cutoff Dirichlet energy (computed in Python `float`) times `log(R/2)` at `R = 256` equals `6.20932813` vs `2 pi = 6.28318531` (within `O(1/log R)` discrete error).
   - `XY × Ising` Haar mean `E[alpha] = pi/2 - 1 = 0.5707963268`, log-lattice derivative signs on a `6 × 6` grid in `[0, pi/2]^2`, and `c <= c^{1/3}` on `[0, 1]`.
3. **Suite 3 — Inclined blocking, `C_4` compensation, Newton expansion, 1D Schur recursion:**
   - `O_+ = (1/5)[[3,-4],[4,3]]`, `O_- = O_+^T`, `det = 1`, `O_+^2 = (1/25)[[-7,-24],[24,-7]]`, `2 cos theta = 6/5`, `2 cos 2 theta = -14/25` (non-integer rationals => `theta/pi not in Q`).
   - Boundary avoidance: `5 O_+^T (1/2, 1/2) = (7/2, -1/2)` (half-integral) vs `+- 25 L/2` (integral for even `L`).
   - Support inclusion: `(49/25)(0.14) = 343/1250 = 0.2744 < 1/2`.
   - Deck-group index `det [[3,4],[-4,3]] = 25`; unimodular period changes `3 v_1 - 4 v_2 = (25,0), v_1 - v_2 = (7,1)` (`det = 1`) and `3 u_1 + 4 u_2 = (25,0), -u_1 - u_2 = (-7,1)` (`det = 1`) (`trace.tex:477`, `volume.tex:513–514`).
   - Exact `Fraction` check of `C_4` affine compensation over all `r, s in {-2..2}^2` and `Q_{r,s}(A .) = 0` for a non-symmetric `2 × 2` map `A`, plus exact 2D Newton decomposition (`A_o` odd, `B_o` even, `E_o = 0` for degree `<= 2`, `rg.tex:904–918`).
   - 1D scalar Schur-complement recursion (`L = 4`, `w = [1/8, 3/8, 3/8, 1/8]`): consecutive difference ratio `|K_4 - K_3| / |K_3 - K_2| = 0.077903` (approaching `L^{-2} = 0.0625`), and `|K_1(1/20) - D(1/20)| / |K_1(1/40) - D(1/40)| = 15.968590` (confirming `O(p^4)`).
4. **Suite 4 — Calibration identities `(6.9)–(6.13)` & nonperturbative `T_2^2` Bessel checks:**
   - Exact `Fraction` verification of `(6.9)–(6.13)` on `T_2^2`, giving `O(3)`: `A(2) = 1/8`, `Z_2(2) = 3/128`; `O(4)`: `A(2) = -3/64`, `Z_2(2) = -27/1024`.
   - Exact Arb verification of `(6.9)–(6.12)` on `T_4^2` and `T_8^2` to `< 10^{-60}` (`G_8(0) = 0.3792946866`), plus `A_d(4)` within `1` of `-3 D(D-1)/(4 pi) log 4` for `D = 2`.
   - Independent nonperturbative character-expansion Laplace fit of `log Z_b(2,2)` at `b in {40, 50, 60, 80}` via exact Arb Vandermonde solve:
     - `O(3)`: `A_fit = 0.1249999997` (err `3.11e-10`), `Z2_fit = 0.02343757` (err `7.12e-08`).
     - `O(4)`: `A_fit = -0.0468749991` (err `8.51e-10`), `Z2_fit = -0.02636738` (err `1.95e-07`).
   - Exact check of `gamma_{O(4)} = 2 gamma_{O(3)}`, `c_log = 1/(2 pi)`, and the `|log B_N|` integral upper bound (`sources.tex:522`).
5. **Suite 5 — Transfer-matrix doubling & exact 1D `O(3)`/`O(4)` separated 4-point cumulant:**
   - Exact `Fraction` certification of `prop:trace-doubling` (`trace.tex:230–257`): `Delta_0 = 2^{-10}` satisfies `3 Delta_0 < 1/4`, `64 Delta_0 < 1/2`, `2(4 Delta^2) + 4(3 Delta)^2 = 44 Delta^2 <= 64 Delta^2`, and induction `Delta_k <= 64^{-1} 2^{-2^k}` for `k = 0..5`, yielding `lambda_2(2^k n)/lambda_1(2^k n) <= e^{-(log 2)/n}`.
   - Exact periodic 1D transfer-matrix cumulant on `L = 8` with insertions at `0, 2, 4, 6` (summed over all angular-momentum sectors `m >= 0` in the orthonormal Gegenbauer basis `C_n^{(lam)}`, verifying `dim = 22` vs `dim = 26` agrees to `< 10^{-50}` and checking exact defects `p(4,1) >= 0`, `s_4 <= e^p - 1`):
     - `O(3)`: `k_4(b=1) = -0.0000691328`, `k_4(b=5) = -0.0588044929` (strictly negative, trending toward `-2/15`).
     - `O(4)`: `k_4(b=1) = -0.0000042554`, `k_4(b=5) = -0.0163012202` (strictly negative, trending toward `-1/16`).
6. **Suite 6 — Canonical uniqueness, `OS75` linear growth, exact RG slot & `Delta`-reset identities:**
   - `5^{-q} != L^p` for `L in {2, 4, 8, 64}`, `1 <= q <= 7`, `-10 <= p <= 10`.
   - `R = 4(|d| + gamma + 1) + 0.01` gives `2R - |d| > gamma` and `2 gamma < R`.
   - Unique rescaling `b^2 l^2 m = 1` and `ell / l = 1` (exact `Fraction` test).
   - `OS75` growth `C^n n! <= e^C (n!)^2` (`C in {1, 3, 7}`, `n = 0..20`) and odd-factorial Cauchy–Schwarz `(n-1)!(n+1)! <= 2 (n!)^2` (`fields.tex:355`).
   - Exact `Fraction` verification of negative-log slot sorting (`rg.tex:842–850`) and `Delta`-reset identity (`rg.tex:1217–1219`).
7. **Suite 7 — Errata & locator manifest consistency check** (regression record for the `13 + 1 + 1` `E1` entries and exact source commit/SHA-256 table; note: standalone `verify.py` does not re-parse the external PDFs).
8. **8/8 negative tamper tests (`--tamper-test`):** All rejected cleanly (`T1_swap_z2_with_z3`, `T2_swap_k4_o3_with_o4`, `T3_swap_4pi_with_pi`, `T4_swap_alpha_with_o4`, `T5_zero_G2KG2_in_T2`, `T6_rational_angle_O`, `T7_bad_doubling_threshold`, `T8_corrupt_erratum_table`).

## 6. Certified Errata Table

### E1: `massive-continuum-o3/build/reference-locators.tex` (vs compiled `o4-paper.pdf`)

All 14 discrepant entries + 1 omitted label (**13 misnumbered + 1 stale + 1 omitted**) are **never invoked** via `\Rref` in the `O(3)` text (**zero mathematical impact**):

| Label | `reference-locators.tex` | Actual `o4-paper.pdf` | O(4) `.tex` source | `\Rref`-used? |
|---|---|---|---|---|
| `free:schur-energy` | *(omitted)* | Eq. `(4.6)` | `linear.tex:176` | No |
| `free:isometry` | Eq. `(4.6)` | Eq. `(4.7)` | `linear.tex:204` | No |
| `free:ambient` | Eq. `(4.7)` | Eq. `(4.8)` | `linear.tex:206` | No |
| `free:harmonic` | Eq. `(4.8)` | Eq. `(4.9)` | `linear.tex:208` | No |
| `free:null` | Eq. `(4.9)` | Eq. `(4.10)` | `linear.tex:210` | No |
| `free:Tidentities` | Eq. `(4.10)` | Eq. `(4.11)` | `linear.tex:223` | No |
| `lem:alignment` | Lemma `8.10` *(absent in PDF)* | Lemma `10.1` | `upper.tex:17` | No |
| `cmp:alignment` | Eq. `(8.41)` *(absent in PDF)* | Eq. `(10.1)` | `upper.tex:21` | No |
| `cmp:block-correlation` | Eq. `(8.42)` *(absent in PDF)* | Eq. `(10.2)` | `upper.tex:28` | No |
| `eq:block-increment` | Eq. `(10.1)` *(stale key)* | *(absent in O(4) `.tex`)* | — | No |
| `eq:block-observable` | Eq. `(10.4)` | Eq. `(10.3)` | `upper.tex:57` | No |
| `eq:block-correlation` | Eq. `(10.5)` | Eq. `(10.4)` | `upper.tex:72` | No |
| `eq:actual-slab` | Eq. `(10.2)` | Eq. `(10.5)` | `upper.tex:100` | No |
| `prop:upper` | Proposition `10.1` *(absent in PDF)* | Proposition `10.2` | `upper.tex:115` | No |
| `eq:upper-depth` | Eq. `(10.3)` | Eq. `(10.6)` | `upper.tex:118` | No |

### E2 & E3: Minor Non-Fatal Slips in the `O(3)` Text

- **E2 (`preliminary.tex:156–166`):** Choosing `f = arcsin(h/N)` for two opposite rotations `+- f` produces `sin(f) - sin(-f) = 2 h/N`, so multiplying by `N` extracts `2 h_e` rather than `h_e`. Fix: set `N` with a factor of `2` (or divide by `2`), absorbed into `C_r`. Verified by `verify.py` Suite 2b.
- **E3a (`free.tex:570–577`):** The sinc-power interpolation operator `Pi` on `(25L) Z^2` acts in coarse momentum variables `p` (as clarified at line 580), not fine momentum `k`.
- **E3b (`preliminary.tex:591`):** Writes "Below `C log B`" right after introducing `A_0 log B` at line 579 (harmless constant rename).
- **E3c (`preliminary.tex:774`):** Calls `g_X in S^3` a "vertex quaternion" (valid double cover `S^3 -> SO(3)`; antipodal branch ambiguity `|l| = pi` is enclosed by the compact set `|l| <= pi`).
- **E3d (`preliminary.tex:868–882`):** Compressed phrasing of `XY × Ising` quantitative localization; the cleanest reading conditions first on `(alpha, z_XY)` to integrate out `w` (or applies `eq:pre:11-3` to the XY signs plus the associated-variable bound for `w`, using `0 <= c^2_{ij} <= (c^2_{ij})^{1/3}`).

## 7. Lean `215.md` Scope Gap and `o3-particle-pole.pdf` Boundary

| Document | Actual scope | Covers `YM-R16`? |
|---|---|---|
| `lean/docs/215.md` + `ClassicalON.lean` | Formalizes `exp-decay-on.pdf`: `∀ n >= 3, ∀ beta > 0, ∃ A, m > 0` such that on every finite free-boundary square-lattice subgraph with `0 <= b_e <= beta`, `0 <= <sigma_x . sigma_y> <= A exp(-m|x-y|)` (`theorem main` currently ends with `sorry` in the challenge stub). | **No.** Excludes periodic BCs, thermodynamic limit, transfer/Hamiltonian gap, continuum limit, OS axioms, nonzero 4-point cumulant, and `O(4)` mass bounds/asymptotics (despite the misleading heading of `215.md`). |
| `o3-particle-pole.pdf` (26 pp.) | Consumes `massive-continuum-o3.pdf` via 10 `\cite` sites naming 12 results/sections (`Theorem 1.2`, `Prop. 2.1`, `Props. 8.1, 8.3`, `Thm. 8.4`, `Sec. 8.2`, `Props. 10.1–10.3, 11.3–11.4`, plus `Prop. 11.5` in uncited prose) to prove an isolated one-particle pole in the two-point Källén–Lehmann measure `rho`. | Downstream of `YM-R16` (all 10 `\cite` sites match `massive-continuum-o3.pdf` exactly). |
| GitHub issue `#4120` | Open problem asking for the sharp `2 pi` asymptotic-freedom exponent of 2D classical `O(3)`. | Partial overlap only: `(log xi_2(beta))/beta -> 2 pi` follows from `massive-continuum-o3.pdf`; the sharp `beta^{-1}` prefactor does **not** (`kappa_infty` is never evaluated). |

## 8. Honest Limits

1. **Not an end-to-end re-proof of all 122 + 102 pages.** We independently verified all explicit algebraic/angular/Jacobian/moment/Fisher/blocking/calibration/doubling/OS-growth/uniqueness identities and cross-checked all 128 invoked `\Rref` transfers line-by-line, but we did **not** independently re-derive from scratch the full multiscale analytic RG, cluster-expansion, Morrey/Whitney, large-gradient filling, or `k = 8` chain-rule bounds inside `massive-continuum-o3.pdf` and `o4-paper.pdf` (including Supplements A–D).
2. **Not a Lean formalization.** No continuum-limit, OS-reconstruction, or spectral-gap statement is formalized in Lean.
3. **Standalone verifier boundary.** `verify.py` is fully self-contained (zero network calls, zero external files) and certifies exact `Fraction` / 265-bit `flint.arb` identities and tamper rejection; Suite 7 records the verified errata/hash manifest rather than re-parsing the external PDFs at runtime.
4. **No sharp two-loop prefactor.** `kappa_infty` is uncomputed in `massive-continuum-o3.pdf`, so the sharp `beta^{-1}` prefactor in `xi_2(beta) ~ C beta^{-1} e^{2 pi beta}` is not established here.
