# PC-1471 — Field-Theory Criterion for Fractal Operators After Multipole Charge Condensation

Partial result building on accepted Physics Commons submission [`#6619`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6619) (Q. Qian, 24 Dec 2026) and addressing the three open problems stated in Gromov, *Phys. Rev. X* **9**, 031035 (2019) [`arXiv:1812.05104v1`], Sec. V.B (p. 16), together with the torus degeneracy and effective-field-theory framework of Casasola, Delfino, You, Bienzobaz, and Gomes, *Phys. Rev. B* **110**, 195105 (2024) [`arXiv:2406.19275v2`], and Bulmash and Barkeshli [`arXiv:1806.01855v1`].

## Contents

- `proof.md` — Complete self-contained proofs of Theorems 1–5 and summary of the primary-source audit.
- `scripts/_guard.py` — Runtime guard refusing `-O` / `PYTHONOPTIMIZE` (`exit 2`), canonical JSON writer, exact affine-span utilities.
- `scripts/prove_theorem_1.py` — Theorem 1: $\mathrm{GL}(D,\mathbb{Z})$-UFD principal-ideal fractal criterion, Gromov's full coprime $(n,m)$ family under both forward and centered finite differences, scale-factor ($\ell_1, \ell_2, \ell_3$) decoupling, and composite $\mathbb{Z}_N$ CRT criterion.
- `scripts/prove_theorem_2.py` — Theorem 2: Exact collapse and complete prime-$p$ trichotomy of Gromov's 3D $U(1)$ Haah code (including the non-reduced 2D planon degeneration at $p = 3$ with explicit cofactors and closed-form torus GSD across all primes $p$), contrasted with the shifted naive code $(1+X+Y+Z,\,1+XY+YZ+ZX)$ at $p = 3$.
- `scripts/prove_theorem_3.py` — Theorem 3: General $D\times D$ linear-multipole SNF / pigeonhole criterion, refutation of Bulmash–Barkeshli Eq. (12) at $p = 2$ (2D planon) and $p = 13$ (codim-2 strict fractal, weight $91^k$), sign-flipped $\det = 28$ companion, and exact hybrid mobility of the Sierpinski prism model.
- `scripts/prove_theorem_4.py` — Theorem 4: Length-2 Koszul/Bianchi exactness topological-order criterion (2x2 phase matrix separating SPT/SSB fractals, topologically ordered planons/lineons, and Type-II strict fractals) and exhaustive $[2,64]^2$ audit of `arXiv:2406.19275v2` Table I (pinpointing the missing additive CRT sum $\Phi_3 + \Phi_7$ at $21\times 21$ and $42\times 42$, with explicit 8-vector basis on $21\times 21$).
- `scripts/prove_theorem_5.py` — Theorem 5: Exact Lucas/multinomial operator-weight laws ($W_k(p) = \binom{p+1}{2}^k$, $W_k^{\mathrm{tet}}(p) = \binom{p+2}{3}^k$), analytic strict-monotonicity proofs, and 80-dps `python-flint` Arb + `mpmath` certificates connecting discrete $\mathbb{Z}_p$ fractals to the $U(1)$ membrane/volume limits.
- `scripts/audit_literature.py` — Dynamic primary-source audit split strictly into `checked_by_calculation` (10 entries, 5 programmatically flagged, zero hardcoded booleans) and `manual_reading_only` (7 entries).
- `cpp/verify_pc1471.cpp` — Independent zero-dependency ISO C++17 cross-check (`-std=c++17 -O2 -Wall -Wextra -Werror`).
- `scripts/compare_cpp.py` — Verifies exact agreement between ISO C++17 and SymPy/FLINT/Arb.
- `tests/test_adversarial.py` — 30 adversarial math, logic, optimization-guard, and SHA-256 manifest tamper tests.
- `scripts/build_manifest.py` / `manifest.json` — Deterministic SHA-256 integrity manifest.
- `trace/events.jsonl` / `log.md` — Redacted `pc-trace/1` provenance log and chronological bug-catch notes.
- `verify.sh` — Full end-to-end verification script.

## Reproduction

```bash
./verify.sh
```

No copyrighted PDFs, `.tex` sources, or external data files are redistributed.
All original results are released under CC BY 4.0 (text and data) and Apache-2.0 (code).
