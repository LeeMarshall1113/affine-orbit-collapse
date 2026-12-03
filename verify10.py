"""Exact verification of the r = 10, d = 1, k = 5 example (Theorem 3 of paper.tex).

Pure Python, integer arithmetic only, no dependencies.  Run:  python verify10.py [workers]
(workers defaults to the number of CPUs; single-threaded it takes roughly half an hour).

Vertex j in Z_20 of cycle c carries the integer label TABLE[c][j]. For a vertex v = (c, j) put
D(v) = (a_c(j + 2m) - a_c(j))_{m=1..9} in Z^9. A maximal face has one edge from each of the 5 cycles,
hence 10 vertices; by the face criterion it carries a collapsed orbit iff 0 lies in the convex hull of
its 10 vectors D(v). The script builds the 9 x 10 integer matrix of these vectors and checks that its
signed maximal minors (Cramer) have entries of both strict signs: then the kernel is the line they span,
which contains no nonzero nonnegative vector, so 0 is not in the hull. Rotating all edges together by
t (j -> j + 2) preserves the criterion, so faces whose first edge starts at 0 or 1 suffice:
2 * 20^4 = 320000 representatives. A random labelling is checked as a negative control.
"""
import itertools, json, sys
from multiprocessing import Pool


def det(m):
    m = [list(r) for r in m]; n = len(m); sign, prev = 1, 1
    for i in range(n - 1):
        if m[i][i] == 0:
            for q in range(i + 1, n):
                if m[q][i] != 0:
                    m[i], m[q] = m[q], m[i]; sign = -sign; break
            else:
                return 0
        mi = m[i]; pv = mi[i]
        for a in range(i + 1, n):
            ma = m[a]; f = ma[i]
            for b in range(i + 1, n):
                ma[b] = (ma[b] * pv - f * mi[b]) // prev
        prev = pv
    return sign * m[n - 1][n - 1]


def setup(spec):
    global R, N2, D
    R = spec['r'] if 'r' in spec else 2 * spec['p']
    N2 = 2 * R
    D = [[[c[(j + 2 * m) % N2] - c[j] for m in range(1, R)] for j in range(N2)] for c in spec['labels']]


def check_first(first_two):
    e1, e2 = first_two
    k = len(D); bad = []
    for rest in itertools.product(range(N2), repeat=k - 2):
        edges = (e1, e2) + rest
        cols = [D[c][(e + o) % N2] for c, e in enumerate(edges) for o in (0, 1)]
        pos = neg = False
        for i in range(len(cols)):
            sub = [[cols[q][row] for q in range(len(cols)) if q != i] for row in range(R - 1)]
            v = (-1) ** i * det(sub)
            pos |= v > 0; neg |= v < 0
            if pos and neg: break
        if not (pos and neg):
            bad.append(edges)
            if len(bad) > 5: break
    return bad



TABLE = [
    [-6, -2, -14, 0, -8, 19, 4, -22, -13, -28, -23, -31, -18, 24, 18, 28, 34, 27, 27, -16],
    [-10, -6, -20, -2, 9, -20, 19, 6, 28, 15, -2, 33, -7, 2, -14, -6, 5, -22, -8, 1],
    [-4, -13, -6, -5, 8, 34, -8, -5, 14, 6, 13, -8, 27, 36, -5, 7, -11, -1, -29, -50],
    [100, 59, -31, -95, -81, 0, 81, 95, 31, -59, -100, -59, 31, 95, 81, 0, -81, -95, -31, 59],
    [100, 31, -81, -81, 31, 100, 31, -81, -81, 31, 100, 31, -81, -81, 31, 100, 31, -81, -81, 31],
]

if __name__ == '__main__':
    import os, random
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else (os.cpu_count() or 1)
    ok = True
    rng = random.Random(0)
    control = [[rng.randint(-5, 5) for _ in range(20)] for _ in range(5)]
    for name, labels, want_pass in (('paper table', TABLE, True), ('random control', control, False)):
        spec = {'r': 10, 'labels': labels}
        setup(spec)
        jobs = [(e1, e2) for e1 in range(2) for e2 in range(N2)]
        with Pool(workers, initializer=setup, initargs=(spec,)) as pool:
            res = pool.map(check_first, jobs)
        bad = [b for r in res for b in r]
        if want_pass:
            print(f'{name}: 320000 face representatives, {len(bad)} not certified')
            ok &= not bad
        else:
            print(f'{name}: not certified on some faces (expected): {bool(bad)}')
            ok &= bool(bad)
    print('PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)
