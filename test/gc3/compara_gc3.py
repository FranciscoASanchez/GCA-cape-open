#!/usr/bin/env python3
"""Compares two datter.dat files of GC3 (or of its port), point by point.

Usage: compara_gc3.py new_datter.dat reference_datter.dat

datter.dat has one line per phase of each converged point (tab separated):
  phase type, Z, P (atm), T (K), phase fraction, H (J/mol), x_1..x_N, point number, ln phi_1..ln phi_N
and a blank line between points. The phases of a point are matched by sorting them by
Z (the order in which GC3 finds the phases depends on the path). Reported: number of
points, points with a different number of phases, and the largest differences in
Z, phase fraction, x (relative to max(|ref|, 1e-6)) and ln phi (absolute).
"""
import sys


def read(name):
    points, cur = [], []
    for line in open(name, encoding='latin-1'):
        f = line.rstrip('\n').split('\t')
        if len(f) < 8:
            if cur:
                points.append(cur)
                cur = []
            continue
        try:
            vals = [float(v) for v in f if v.strip() != '']
        except ValueError:
            continue                      # header lines
        n = (len(vals) - 7)//2
        cur.append({'typ': int(vals[0]), 'Z': vals[1], 'P': vals[2], 'T': vals[3], 'beta': vals[4],
                    'H': vals[5], 'x': vals[6:6+n], 'lnphi': vals[7+n:7+2*n]})
    if cur:
        points.append(cur)
    return points


new, ref = read(sys.argv[1]), read(sys.argv[2])
worst = {'Z': 0.0, 'beta': 0.0, 'x': 0.0, 'lnphi': 0.0}
nphases = 0
for a, b in zip(new, ref):
    if len(a) != len(b):
        nphases += 1
        continue
    a = sorted(a, key=lambda p: p['Z']); b = sorted(b, key=lambda p: p['Z'])
    for p, q in zip(a, b):
        worst['Z'] = max(worst['Z'], abs(p['Z'] - q['Z'])/max(abs(q['Z']), 1e-12))
        worst['beta'] = max(worst['beta'], abs(p['beta'] - q['beta'])/max(abs(q['beta']), 1e-6))
        for u, v in zip(p['x'], q['x']):
            worst['x'] = max(worst['x'], abs(u - v)/max(abs(v), 1e-6))
        for u, v in zip(p['lnphi'], q['lnphi']):
            worst['lnphi'] = max(worst['lnphi'], abs(u - v))
print(f"points new/ref {len(new):4d}/{len(ref):4d}  different number of phases {nphases:3d}  "
      + "  ".join(f"{k} {v:8.1e}" for k, v in worst.items()))
