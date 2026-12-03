# Affine maps on joins of cycles that collapse no orbit

Lee Marshall, December 2026.

Let Z/r act on the cycle C_{2r} by rotating it through two vertices. Frick
([arXiv:1702.05466](https://arxiv.org/abs/1702.05466), §4) and Blagojević, Frick and Sadovek
([arXiv:2612.02152](https://arxiv.org/abs/2612.02152), §9.1) show that for prime r every continuous
map C_{2r}^{*k} → R^d collapses a Z/r-orbit once 2k − 1 ≥ (r − 1)d. Both ask whether the affine
conclusion holds when r has at least two distinct prime divisors.

**Result.** For every r divisible by 6, every d ≥ 1 and every k with
⌈((r − 1)d + 1)/2⌉ ≤ k ≤ rd/2, there is an affine map C_{2r}^{*k} → R^d with integer vertex labels
that collapses no Z/r-orbit. So the affine analogue fails for all r divisible by 6.

The base case r = 6, d = 1, k = 3 is an explicit table of 36 small integers. The general case
follows from a Fourier lift and a coordinate join. This construction leaves the cases r = 2p for
primes p ≥ 5 and r = pq for distinct odd primes (for example r = 10 and r = 15) unresolved.

## Files

- `paper.tex`, `paper.pdf`: the note (4 pages).
- `verify.py`: exact check of the base case. Pure Python, no dependencies, under a second.

```
python verify.py
```

For each of the 1728 maximal faces of C_12 * C_12 * C_12, the script builds the 5 × 6 integer
matrix of Fourier coordinates of the face's vertices. It checks that the signed maximal minors
have both strict signs, so 0 is not in the convex hull of the columns. It checks the small table
from the paper and a larger certificate found earlier by randomised search, plus three random
labellings as negative controls, which must fail somewhere. Expected output ends with `PASS`.

## AI disclosure

The constructions, the proofs and the computer checks were developed with the assistance of AI
models (Claude, Anthropic; Codex, OpenAI), and the computations were checked by independent
AI-assisted reimplementations. The author has reviewed the final text and takes responsibility
for it.

## Licence

Paper (paper.tex, paper.pdf): CC BY 4.0. Code (verify.py): MIT.
