# Affine maps on joins of cycles that collapse no orbit

AI-generated, directed and checked by Lee. December 2026.

Let Z/r act on the cycle C_{2r} by rotating it through two vertices. Frick
([arXiv:1702.05466](https://arxiv.org/abs/1702.05466), §4) and Blagojević, Frick and Sadovek
([arXiv:2612.02152](https://arxiv.org/abs/2612.02152), §9.1) show that for prime r every continuous
map C_{2r}^{*k} → R^d collapses a Z/r-orbit once 2k − 1 ≥ (r − 1)d. Both ask whether the affine
conclusion holds when r has at least two distinct prime divisors.

**Result.** For every r divisible by 2p for some odd prime p ≤ 61, every d ≥ 1 and every k with
⌈((r − 1)d + 1)/2⌉ ≤ k ≤ rd/2, there is an affine map C_{2r}^{*k} → R^d with integer vertex labels
that collapses no Z/r-orbit. So the affine analogue fails for all r divisible by 2p for some odd prime p ≤ 61.

The base cases are explicit: r = 6, d = 1, k = 3 (36 small integers), r = 10, d = 1, k = 5
(100 integers, |label| ≤ 100) and r = 14, d = 1, k = 7 (three seed cycles given by 30 integer
numerators for the Fourier coefficients, with common denominator 10^6, plus four cosine cycles). The general case follows from a Fourier lift and a
coordinate join. The cases r = 2p for 11 ≤ p ≤ 61 use three seed cycles of the same form as
r = 14. The cases r = 2p for primes p ≥ 67 and r = pq for distinct odd primes (for example
r = 134 and r = 15) are left unresolved.

Two further sections record partial results. For odd r, any non-collapsing pair of cycles in two
Fourier planes has face cones covering those planes (N >= 1), so three cycles sharing two Fourier planes
always collapse; a quantitative two-plane covering bound is proved in a restricted (monotone) model, and
the full covering inequality is posed as a question. For r = 2p, seeds of
the real-leading steep class are shown to fail for all large p, which is why the certified seeds lie
outside that class.

## Files

- `paper.tex`, `paper.pdf`, `sec_odd.tex`, `sec_steep.tex`: the paper (19 pages).
- `verify.py`: exact check of the r = 6 base case. Pure Python, no dependencies, under a second.
- `verify2p.py` and `cert22.json` … `cert122.json`: the same rigorous check for the r = 2p seeds, 11 ≤ p ≤ 61 prime (three seed cycles each; cosine cycles h = 3..p-1). Run `python verify2p.py` (about 10 s).
- `verify14.py`, `cert14.json`: rigorous check of the r = 14 seed. Pure Python, no
  dependencies, under a second.
- `verify10.py`: exact check of the r = 10 base case. Pure Python, no dependencies; about
  10 seconds on 6 cores (optional argument: number of worker processes).

```
python verify.py
python verify10.py
python verify14.py
python verify2p.py
```

For each of the 1728 maximal faces of C_12 * C_12 * C_12, the script builds the 5 × 6 integer
matrix of Fourier coordinates of the face's vertices. It checks that the signed maximal minors
have both strict signs, so 0 is not in the convex hull of the columns. It checks the small table
from the paper and a larger certificate found earlier by randomised search, plus three random
labellings as negative controls, which must fail somewhere. Expected output ends with `PASS`.

`verify10.py` does the same for r = 10 directly on the difference vectors D(v) in Z^9 (9 × 10
matrices). Rotating all edges together is a symmetry, so it checks the 2 · 20^4 = 320,000 faces
whose first edge starts at 0 or 1, plus one random labelling as a negative control.

`verify14.py` checks the three seed cycles of the r = 14 example; the four cosine cycles are handled
by the splitting lemma in the paper. For each of the 2 · 28^2 = 1568 seed faces whose first edge
starts at 0 or 1, `cert14.json` gives an integer vector y with ⟨y, v⟩ > 0 at all six vertices
(Fourier coordinates in E_1 ⊕ E_2 ⊕ L_7). Using exact rational arithmetic, the script constructs integers T such that
T / 10^26 differs from the corresponding cosine or sine by less than 2 · 10^-26, and each check
must beat the resulting error bound. A control with one coefficient's sign flipped must fail.

## AI disclosure

The constructions, the proofs and the computer checks were developed with the assistance of AI
models (Claude, Anthropic; Codex, OpenAI), and the computations were checked by independent
AI-assisted reimplementations. The author has reviewed the final text and takes responsibility
for it.

## Licence

Paper (paper.tex, paper.pdf): CC BY 4.0. Code (verify.py, verify10.py, verify14.py, verify2p.py) and cert*.json: MIT.
