"""Rigorous check of the r = 14 seed (Theorem 'fourteen' of paper.tex). Pure Python, no dependencies.

Run:  python verify14.py        (reads cert14.json from this directory; a few seconds)

The seed has three cycles C_28 with real labels
    a_c(j) = A cos(2 pi q/14) + B sin(2 pi q/14) + C cos(4 pi q/14) + D sin(4 pi q/14) + E (-1)^q,
    q = floor(j/2),
where (A, B, C, D, E) = coefficients[c][j mod 2] / 10^6 (integers in cert14.json). Its centred orbit vectors lie in
E_1 + E_2 + L_7, and in the coordinates
    v(c, j) = (A cos t + B sin t, -A sin t + B cos t, C cos 2t + D sin 2t, -C sin 2t + D cos 2t, E (-1)^q),  t = 2 pi q/14,
(a fixed linear isomorphism of that subspace onto R^5) a seed face {two consecutive vertices on each cycle} carries
a collapsed orbit iff 0 lies in the convex hull of its six vectors. For every seed face whose first edge starts at
j in {0, 1} (rotating all edges together is a symmetry: 2 * 28^2 = 1568 representatives) cert14.json gives an
integer vector y; the script checks y . v > 0 for all six vertices, which puts 0 outside the hull.

Rigour: cos and sin are replaced by integers T = floor(SCALE * (rational Taylor approximation)), computed with
exact rational arithmetic (Machin's formula for pi and Taylor series with explicit remainder bounds), so that
T / SCALE differs from the true cosine or sine by less than 2 / SCALE. The resulting error in y . v is at most |y|_1 * 2 * max_c,e (|A|+|B|+|C|+|D|) (in units of 1/SCALE),
and the check requires the computed y . v to exceed that bound. A control flips one coefficient and must fail.
"""
from fractions import Fraction
import json, os, sys

SCALE = 10**26


def arctan_inverse(n):
    return sum((Fraction((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(40)), Fraction(0))


def trig_table(r):
    """Integers T with |T/SCALE - cos(pi j/r)| < 2/SCALE (and likewise for sin), for j in Z_{2r}."""
    pi = 16*arctan_inverse(5) - 4*arctan_inverse(239)
    work = 100*SCALE
    pi = Fraction((pi*work).__floor__(), work)      # |pi - true pi| < 2/work
    table = []
    for j in range(2*r):
        x = (j if j <= r else j - 2*r)*pi/r            # |x| <= pi < 4; Taylor remainder < 4^80/80! < 1/work
        sq = x*x
        ct, st = Fraction(1), x
        c, s = ct, st
        for n in range(1, 40):
            ct *= -sq/((2*n-1)*(2*n)); st *= -sq/((2*n)*(2*n+1))
            c += ct; s += st
        table.append(((c*SCALE).__floor__(), (s*SCALE).__floor__()))
    return table


def check(cert):
    r, (h1, h2) = cert['r'], cert['planes']
    co, seps = cert['coefficients'], cert['separators']
    T = trig_table(r)
    amp = max(1, *(sum(map(abs, a[:4])) for circ in co for a in circ))
    err = 2*amp
    verts = []
    for circ in co:
        row = []
        for j in range(2*r):
            A, B, C, D, E = circ[j % 2]
            q = j//2
            c1, s1 = T[(2*h1*q) % (2*r)]
            c2, s2 = T[(2*h2*q) % (2*r)]
            row.append((A*c1 + B*s1, -A*s1 + B*c1, C*c2 + D*s2, -C*s2 + D*c2, (-1)**q*E*SCALE))
        verts.append(row)
    starts = [(e1, e2, e3) for e1 in range(2) for e2 in range(2*r) for e3 in range(2*r)]
    if len(seps) != len(starts):
        return False, 'wrong number of separators'
    worst = None
    for st, y in zip(starts, seps):
        norm = sum(map(abs, y))
        if norm == 0:
            return False, f'zero separator at {st}'
        dmin = min(sum(a*b for a, b in zip(y, verts[c][(j+o) % (2*r)])) for c, j in enumerate(st) for o in (0, 1))
        if dmin <= err*norm:
            return False, f'face {st} not separated'
        m = Fraction(dmin - err*norm, norm)
        worst = m if worst is None else min(worst, m)
    return True, f'{len(starts)} seed faces separated; min margin {float(worst)/SCALE:.3g} (scaled coefficients)'


if __name__ == '__main__':
    cert = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert14.json')))
    ok, msg = check(cert)
    print('r = 14 seed:', msg)
    bad = json.loads(json.dumps(cert))
    bad['coefficients'][1][0][4] *= -1
    ok2, msg2 = check(bad)
    print('control (one sign coefficient flipped):', msg2, '(expected to fail)')
    good = ok and not ok2
    print('PASS' if good else 'FAIL')
    sys.exit(0 if good else 1)
