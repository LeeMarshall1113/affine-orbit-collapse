"""Rigorous check of the r = 2p seeds, 11 <= p <= 61 (same seed format and check as verify14.py). Pure Python.

Run:  python verify2p.py     (reads cert{r}.json for r = 22..122; a few minutes)

Each seed has three cycles C_{2r} with labels in E_1 + E_2 + L_{r/2}, given by integer coefficients exactly as in
cert14.json. For each seed face with first edge start in {0, 1} the certificate gives an integer separator y; verify14.check
confirms y . v > 0 for all six vertices with rigorous trig error bounds. A control flips one sign coefficient and must fail.
"""
import json, os, sys
from verify14 import check

here = os.path.dirname(os.path.abspath(__file__))
good = True
for r in (22, 26, 34, 38, 46, 58, 62, 74, 82, 86, 94, 106, 118, 122):
    cert = json.load(open(os.path.join(here, f'cert{r}.json')))
    ok, msg = check(cert)
    bad = json.loads(json.dumps(cert)); bad['coefficients'][1][0][4] *= -1
    ok2, msg2 = check(bad)
    print(f'r = {r} seed:', msg, '| control:', msg2, '(expected to fail)')
    good = good and ok and not ok2
print('PASS' if good else 'FAIL')
sys.exit(0 if good else 1)
