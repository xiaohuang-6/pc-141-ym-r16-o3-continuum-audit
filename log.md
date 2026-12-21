# PC-141 / YM-R16 Audit Log

## 1. Environment & Overlap Check

- Loaded environment via the round8 `env.sh` (Python 3.13, `python-flint 0.9.0`, Ghostscript 9.52, `gh`).
- Live GitHub check against `OpenRSI-Foundation/physics-commons` (`--state all` for issues and PRs): zero overlap for `YM-R16`, `O(3)`, `o3-particle-pole`, or `PC-141` (`massive-continuum-o3` returned only open issue `#4120`, requesting the sharp `2 pi` correlation-length exponent of 2D classical `O(3)`).
- Local `commons_contributions.json` grep for `YM-R16`, `massive-continuum-o3`, `O(3)`, `sigma model`, `o3-particle`: only unrelated `SO(3)` / Thomson-sphere / GR entries; zero `YM-R16` overlap.

## 2. Primary Source Retrieval & Text Extraction

- Retrieved via sparse clone of `openai/math` at commit `25d68c071b4859f800ddbe07a3d51f37830104d2` into separate scratch directory (not packaged):
  - `massive-continuum-o3.pdf` (1,036,781 B, 122 pp.)
  - `o4-paper.pdf` (961,282 B, 102 pp.)
  - `o3-particle-pole.pdf` (458,223 B, 26 pp.; located in `preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026/`, resolving an initial 14-byte 404 stub from the wrong folder)
  - `exp-decay-on.pdf` (385,951 B, 20 pp.)
  - `lean/docs/215.md` (1,031 B) and `lean/ComparatorChallenges/ClassicalON.lean` (1,961 B)
  - Full LaTeX `build/` trees for all four papers (including `O(4)` Supplements A–D).
- Extracted plain text via `gs -sDEVICE=txtwrite` and stripped control/NUL bytes (Ghostscript emitted 37 / 16 NUL bytes in the raw dumps).

## 3. Line-by-Line Audit & False-Positive Elimination

- Checked all 358 entries in `reference-locators.tex` against all 358 `\label`s in `o4-paper` `.tex` and compiled `o4-paper.clean.txt`.
- Verified **168 total `\Rref` invocations (128 unique labels)** in the `O(3)` body (comments stripped): **0 missing, 0 misnumbered**.
- Cross-checking naive `\begin{align}` regex counts against compiled `o4-paper.clean.txt` eliminated false positives in `O(4)` §5 `(5.1)–(5.43)` and §8 `(8.20)–(8.40)`, isolating the genuine **Erratum E1 (`13 + 1 + 1`)**: `free:schur-energy` omitted (`linear.tex:176`, actual `(4.6)`), 5 shifted `§4` labels (`(4.6)–(4.10)` vs actual `(4.7)–(4.11)`), `lem:alignment` (`Lemma 8.10` vs actual `Lemma 10.1`, `upper.tex:17`), 2 moved `§8 -> §10` equation labels (`(8.41)` and `(8.42)` both confirmed absent from compiled PDF), 1 stale key (`eq:block-increment`), `prop:upper` (`Proposition 10.1` vs actual `Proposition 10.2`, `upper.tex:115`), and 4 permuted `§10` equation labels (`upper.tex:57, 72, 100, 118`). None of these 14 discrepant entries is invoked via `\Rref`.
- Audited all core `O(3)` `.tex` sections (`introduction`, `preliminary`, `setup`, `free`, `rg`, `shooting`, `comparison`, `trace`, `sources`, `continuum`, `os`, `trajectories`, `volume`, `fields`, `uniqueness`), identifying benign errata `E2` (`preliminary.tex:156–166`) and `E3` (`free.tex:570–577`, `preliminary.tex:591, 774, 868–882`).
- Checked all **10 `\cite{OpenAI-O3}` sites** (naming **12 results/sections**, with `Proposition 11.5` in uncited prose at `02-inputs.tex:88`) in `o3-particle-pole` (`01-introduction.tex:9, 15, 75`; `02-inputs.tex:20, 34, 86, 92, 95, 96`; `03-transfer.tex:24`): all match `massive-continuum-o3.pdf`, including constants `2^{-10}` and `64^{-1} 2^{-2^k}`.
- Compared `lean/docs/215.md` and `ClassicalON.lean` against `exp-decay-on/build/main.tex`: confirmed the Lean challenge covers only finite-volume free-boundary exponential decay (`n >= 3`), not the continuum limit, gap, OS axioms, or `O(4)` mass asymptotics.

## 4. Verifier Development & Bug Fixes (`verify.py`)

- Fixed `flint.workdps(120)` -> `flint.ctx.workdps(120)` for `python-flint 0.9.0`.
- Fixed `Z = (2 * b).sinh() / b` -> `Z = 2 * b.sinh() / b` in Suite 2d Fisher identity test (caught immediately by the `< 10^{-60}` Arb check).
- Fixed `.abs()` -> `abs(...)` on `flint.arb` in Suite 3i.
- Fixed `orig_const_part` in Suite 6e (`F20 + F40 + F4m1 / b`, confirming `rg.tex:842–850` exactness).
- Strengthened Suite 4c to assert torus Green identities `(6.9)–(6.12)` directly on `T_4^2` and `T_8^2` in 80-dps Arb (`< 10^{-60}`).
- Strengthened Suite 5b to sum all angular-momentum sectors without unstated early break and verify `dim = 22` vs `dim = 26` agreement to `< 10^{-50}`.
- Strengthened Suite 6c to test `b^2 l^2 m == 1` non-trivially in exact `Fraction`.
- Cleaned unused helpers/comments and fixed `volume.tex:513–514` line citation.

## 5. Final Verification, Audit Fix & Hygiene

- Post-audit delta fix: added the 2 previously omitted misnumbered `E1` entries (`lem:alignment`, `prop:upper`) bringing `E1` to **13 misnumbered + 1 stale + 1 omitted** (verified exhaustively across all 358 `reference-locators.tex` entries against `o4-paper.clean.txt`), clarified `(8.42)` absence and `o3-particle-pole.pdf` `10 \cite` sites / `12` named items, switched Suite 4b Vandermonde nodes to exact `arb(1)/bv`, documented Suite 1b trapezoidal aliasing (`< 1e-105`), renamed `T5_zero_G2KG2_in_T2`, aligned the Suite 5a `< 1/2` message, and noted Python `float` in Suite 2e.
- `sh verify.sh` executed twice from different working directories (`PC-141-YM-R16/` and `/`): exit code `0`, ~6.3 s per run, **7/7 suites PASS**, **8/8 tamper tests PASS**, byte-exact deterministic match (`cmp -s`).
- Final privacy, CRLF, trailing-whitespace, and SHA-256 checks recorded in submission audit message.
