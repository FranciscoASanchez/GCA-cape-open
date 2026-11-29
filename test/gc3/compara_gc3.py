#!/usr/bin/env python3
"""Compares two datter.dat files of GC3 (or of its port), point by point.

Usage: compara_gc3.py new_datter.dat reference_datter.dat [--strict exceptions.txt]

datter.dat has one line per phase of each converged point (tab separated):
  phase type, Z, P (atm), T (K), phase fraction, H (J/mol), x_1..x_N, point number, ln phi_1..ln phi_N
and a blank line between points. The phases of a point are matched by sorting them by
Z (the order in which GC3 finds the phases depends on the path). Reported: number of
points, points with a different number of phases, and the largest differences in
Z, phase fraction, x (relative to max(|ref|, 1e-6)), ln phi (absolute) and H (absolute, J/mol).

--strict: every printed value must equal the reference within one unit of its last printed
digit (formats of GC3: Z F11.7, fraction E11.4, H F12.3, ln phi E12.5), with floors for the
convergence of GC3: x within 1e-6 (see X_TOL), H within max(1e-3, 1e-6 |H|) (consistent with x:
partial molar enthalpies of 1e4-1e5 J/mol), ln phi within 1e-8 absolute; the phase type
is not compared: the new program labels supercritical fluids 0 and solids 2), and the number of
phases must be the same, except in the points listed in the exceptions file (input name, point
number or *, reason). Exit status 1 if a value or a point fails.
"""
import math
import os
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
strict = len(sys.argv) > 4 and sys.argv[3] == '--strict'
excepted = set()
if strict:
    name = os.path.basename(sys.argv[2]).replace('.datter.txt', '')
    for line in open(sys.argv[4]):
        f = line.split()
        if line.startswith('#') or len(f) < 2 or f[0] != name:
            continue
        excepted.add('*' if f[1] == '*' else int(f[1]))


# Composition: the split of GC3 and of the new program converge to GLIM = 1e-16 on the sum of
# squares of z_i (mu_ij - mu_iM): compositions to ~1e-8 in general and ~1e-7 where the Hessian is
# small (small or near-critical phases), below the printing precision of x (F10.8)
X_TOL = 1e-6


def unit_e(v, digits):
    """One unit of the last digit of v printed as 0.ddd...E+xx with the given digits."""
    if v == 0:
        return 0.0
    e = math.floor(math.log10(abs(v))) + 1
    return 10.0**(e - digits)


failures = []


def check(ip, what, a, b, tol):
    if abs(a - b) > 1.01*tol:
        failures.append(f'point {ip}: {what} new {a:.10g} ref {b:.10g}')

worst = {'Z': 0.0, 'beta': 0.0, 'x': 0.0, 'lnphi': 0.0, 'H': 0.0}
nphases = 0
for ip, (a, b) in enumerate(zip(new, ref), start=1):
    exc = '*' in excepted or ip in excepted
    if len(a) != len(b):
        nphases += 1
        if strict and not exc:
            failures.append(f'point {ip}: {len(a)} phases, reference {len(b)}')
        continue
    a = sorted(a, key=lambda p: p['Z']); b = sorted(b, key=lambda p: p['Z'])
    for p, q in zip(a, b):
        if strict and not exc:
            check(ip, 'Z', p['Z'], q['Z'], 1e-7)
            check(ip, 'fraction', p['beta'], q['beta'], max(unit_e(p['beta'], 4), unit_e(q['beta'], 4)))
            check(ip, 'H', p['H'], q['H'], max(1e-3, X_TOL*abs(q['H'])))
            for u, v in zip(p['x'], q['x']):
                check(ip, 'x', u, v, X_TOL)
            for u, v in zip(p['lnphi'], q['lnphi']):
                check(ip, 'ln phi', u, v, max(unit_e(u, 5), unit_e(v, 5), 1e-8))
        worst['Z'] = max(worst['Z'], abs(p['Z'] - q['Z'])/max(abs(q['Z']), 1e-12))
        worst['beta'] = max(worst['beta'], abs(p['beta'] - q['beta'])/max(abs(q['beta']), 1e-6))
        worst['H'] = max(worst['H'], abs(p['H'] - q['H']))
        for u, v in zip(p['x'], q['x']):
            worst['x'] = max(worst['x'], abs(u - v)/max(abs(v), 1e-6))
        for u, v in zip(p['lnphi'], q['lnphi']):
            worst['lnphi'] = max(worst['lnphi'], abs(u - v))
print(f"points new/ref {len(new):4d}/{len(ref):4d}  different number of phases {nphases:3d}  "
      + "  ".join(f"{k} {v:8.1e}" for k, v in worst.items()))
if strict:
    if len(new) != len(ref):
        failures.append(f'number of points {len(new)}, reference {len(ref)}')
    print(f"    strict: {'OK' if not failures else 'FAILS'} ({len(failures)} values or points beyond the tolerances"
          + (f", excepted: {'all' if '*' in excepted else sorted(excepted)}" if excepted else '') + ')')
    for f in failures[:5]:
        print('      ' + f)
    sys.exit(1 if failures else 0)
