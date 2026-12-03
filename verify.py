"""Exact verification of the r = 6, d = 1, k = 3 example (Theorem 2 of paper.tex).

Pure Python, integer arithmetic only, no dependencies.  Run:  python verify.py

For each of the 12^3 = 1728 maximal faces of the join C_12 * C_12 * C_12 (one edge from
each cycle, no symmetry reduction) it builds the 5 x 6 integer matrix M whose columns are
the Fourier coordinates c(v) of the six vertices, computes the signed maximal minors
kappa_i = (-1)^i det M^(i), and checks that kappa has entries of both strict signs.
Then ker M is the line spanned by kappa, which contains no nonzero nonnegative vector,
so 0 is not in the convex hull of the c(v) and (by the face criterion) the face carries
no collapsed orbit.

It also checks the larger 36-label certificate found first by a randomised search, and
three negative controls (random labellings at r = 6), which must fail the test somewhere,
so the test is not vacuous.
"""
import random
import sys

R = 6          # the group Z/r
N = 2 * R      # vertices per cycle
K = 3          # number of cycles

# Labels a_c(j), j in Z_12, for the three cycles (the table in the paper).
SMALL = [
    [0, 0, 0, 2, 0, 0, 0, 0, 0, 3, 5, 0],
    [0, 0, 0, 0, 4, 0, 1, 3, 0, -2, 0, 0],
    [0, 0, -1, 0, 1, 4, 0, 0, 2, 4, -3, -2],
]

# The first certificate, found by randomised search (same layout, cycle c = labels[12c:12c+12]).
LARGE_FLAT = [0, 0, 1281, 1116, -191, -551, -1217, -822, 324, 2048, 2032, 228,
              0, 0, -443, -14, 2013, 277, 955, 1987, 389, -1549, -337, 19,
              0, 0, -1252, -750, 315, 1619, 125, -241, 1068, 1752, -1396, -1426]
LARGE = [LARGE_FLAT[12 * c:12 * c + 12] for c in range(K)]

# Integer real-Fourier basis of the mean-zero vectors in R^{Z_6}:
# scaled cos and sin of frequency 1, cos and sin of frequency 2, and the sign character.
ROWS = [
    (2, 1, -1, -2, -1, 1),
    (0, 1, 1, 0, -1, -1),
    (2, -1, -1, 2, -1, -1),
    (0, 1, -1, 0, 1, -1),
    (1, -1, 1, -1, 1, -1),
]


def det(m):
    """Exact integer determinant (Bareiss fraction-free elimination)."""
    m = [list(r) for r in m]
    n = len(m)
    sign, prev = 1, 1
    for i in range(n - 1):
        if m[i][i] == 0:
            for p in range(i + 1, n):
                if m[p][i] != 0:
                    m[i], m[p] = m[p], m[i]
                    sign = -sign
                    break
            else:
                return 0
        for a in range(i + 1, n):
            for b in range(i + 1, n):
                m[a][b] = (m[a][b] * m[i][i] - m[a][i] * m[i][b]) // prev
        prev = m[i][i]
    return sign * m[n - 1][n - 1]


def coords(labels, c, j):
    """Fourier coordinates of vertex (c, j): ROWS applied to the orbit vector O(v)_m = a_c(j + 2m)."""
    orbit = [labels[c][(j + 2 * m) % N] for m in range(R)]
    return [sum(r[m] * orbit[m] for m in range(R)) for r in ROWS]


def face_ok(labels, edges):
    """True iff 0 is certified NOT to lie in conv{c(v) : v in face} (mixed-sign kernel of rank-5 M)."""
    cols = []
    for c, j in enumerate(edges):
        cols.append(coords(labels, c, j))
        cols.append(coords(labels, c, (j + 1) % N))
    kappa = []
    for i in range(len(cols)):
        minor = [[cols[q][p] for q in range(len(cols)) if q != i] for p in range(len(ROWS))]
        kappa.append((-1) ** i * det(minor))
    return any(x > 0 for x in kappa) and any(x < 0 for x in kappa)


def check(labels):
    bad = 0
    for e1 in range(N):
        for e2 in range(N):
            for e3 in range(N):
                if not face_ok(labels, (e1, e2, e3)):
                    bad += 1
    return bad


def main():
    # The five rows together with the all-ones row are linearly independent, and every row
    # sums to zero, so they are injective on mean-zero vectors of R^6.
    full = [list(r) for r in ROWS] + [[1] * R]
    assert det(full) != 0 and all(sum(r) == 0 for r in ROWS), 'Fourier rows are not a basis'

    total = N ** K
    ok = True
    for name, labels in (('small seed (paper table)', SMALL), ('larger search certificate', LARGE)):
        bad = check(labels)
        print(f'{name}: {total - bad}/{total} faces certified (0 not in hull), {bad} not certified')
        ok &= bad == 0

    # Negative controls: random labellings at r = 6 are not certified on some faces.
    rng = random.Random(0)
    for t in range(3):
        labels = [[rng.randint(-5, 5) for _ in range(N)] for _ in range(K)]
        bad = check(labels)
        print(f'control {t}: random labels, {bad}/{total} faces not certified (expected > 0)')
        ok &= bad > 0

    print('PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
