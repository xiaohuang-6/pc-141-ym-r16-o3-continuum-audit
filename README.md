# PC-141 / YM-R16: 2D `O(3)` Sigma Model Massive Continuum Limit Comparison

Self-contained independent verification and comparison of the October 4, 2026 `O(3)` massive continuum-limit manuscript (`massive-continuum-o3.pdf`, 122 pp.), its imported September 23, 2026 `O(4)` companion (`o4-paper.pdf`, `[28]`, 102 pp.), the downstream `o3-particle-pole.pdf` scope boundary (26 pp.), and the Lean `215.md` formalization scope (`ClassicalON.lean` / `exp-decay-on.pdf`).

**Verdict (`partial_result`):** No fatal mathematical error found in the audited `O(4) -> O(3)` transfers, Theorems 1.1–1.2, Corollary 1.3, or §15.3. All **128 unique `\Rref` labels (168 total uses)** match compiled `o4-paper.pdf`. Three benign errata (`E1–E3`) and one major documentation scope mismatch (`lean/docs/215.md`) are documented and certified.

## Headline Findings

| Check | Result |
|---|---|
| `O(4) -> O(3)` `\Rref` audit | **128 unique / 168 total** invoked labels verified against `o4-paper.pdf`: **0 errors**. |
| Erratum **E1** (`reference-locators.tex`) | **13 misnumbered + 1 stale (`eq:block-increment`) + 1 omitted (`free:schur-energy`)** entries (`Lemma 8.10`, `Proposition 10.1`, `(8.41)`, `(8.42)` all absent in `o4-paper.pdf`); **0 invoked** in `O(3)` body (zero mathematical impact). |
| Erratum **E2** (`preliminary.tex:156–166`) | Factor-of-2 slip in `f = arcsin(h/N)` opposite-rotation current extraction (harmless constant in `C_r`). |
| Erratum **E3** (minor wording) | 4 small wording/compression slips (`free.tex:570–577`, `preliminary.tex:591, 774, 868–882`); none breaks a bound. |
| Lean `215.md` scope mismatch | Heading cites canonical `O(3)` continuum limit & exact `O(4)` asymptotics, **but** `ClassicalON.lean` / `215.md` cover only finite-volume free-boundary exponential decay (`exp-decay-on.pdf`, `n >= 3`). |
| `o3-particle-pole.pdf` boundary | Downstream consumer via **10 `\cite` sites** naming **12 results/sections** (`Proposition 11.5` in uncited prose at `02-inputs.tex:88`); isolated particle pole is beyond `YM-R16`. |
| `verify.py` (80-dps `flint.arb` + `Fraction`, float in Suite 2e) | **7/7 suites PASS**, **8/8 tamper tests PASS**, deterministic byte-exact output (`~6.3 s`). |

## Key Numerical Checks (from `check_output.txt`)

- Single-spin fourth cumulant: `O(3)` `kappa_4 = -2/15`, `O(4)` `kappa_4 = -1/16`; `z_2(1) = 0.432332358382`, `z_3(1) = 0.415820830699`.
- `Z^2` log-cutoff Dirichlet energy (Python `float`): `E(256) log(256/2) = 6.20932813` vs `2 pi = 6.28318531`; `E_Haar[alpha] = 0.5707963268`.
- Inclined blocking: `2 cos theta = 6/5`, support bound `343/1250 = 0.2744 < 1/2`, 1D Schur ratio `0.077903` (→ `1/16`), `p^4` scaling ratio `15.968590`.
- Nonperturbative `T_2^2` Bessel Laplace fit: `O(3)` `A = 1/8` (err `3.11e-10`), `Z_2 = 3/128` (err `7.12e-08`); `O(4)` `A = -3/64` (err `8.51e-10`), `Z_2 = -27/1024` (err `1.95e-07`); `G_8(0) = 0.3792946866`.
- Exact 1D `L = 8, sep = 2` separated 4-point cumulant: `O(3)` `k_4(b=5) = -0.0588044929`, `O(4)` `k_4(b=5) = -0.0163012202`.

## Quick Start

Requires Python 3 with `python-flint` (`0.9.0+`).

```sh
sh verify.sh
```

Expected exit code: `0`, output byte-identical to `check_output.txt`.

## Files

- `README.md` — overview and headline findings
- `proof.md` — technical audit, `O(4) -> O(3)` transfer dictionary, errata `E1–E3`, Lean/particle-pole scope comparison, honest limits
- `verify.py` — self-contained verifier (exact `Fraction` + 80-dps / ~265-bit `flint.arb`, 7 suites + 8 tamper tests)
- `verify.sh` — deterministic single-threaded runner
- `check_output.txt` — retained deterministic output of `sh verify.sh`
- `log.md` — chronology of overlap checks, source retrieval, debugging, and verification
- `candidate.json` — structured metadata

## Honest Limits

- Does not independently re-prove from scratch every multiscale RG, cluster, Morrey/Whitney, filling, or `k = 8` chain-rule estimate across the 122 + 102 pages (including `O(4)` Supplements A–D).
- Does not formalize the continuum limit, OS reconstruction, or mass gap in Lean.
- Does not establish the sharp two-loop `beta^{-1}` prefactor (`kappa_infty` is uncomputed in `massive-continuum-o3.pdf`).
- Standalone `verify.py` checks certified identities and errata manifest consistency without re-parsing external PDFs.
