"""Passut-Danner coefficients fitted to the ideal-gas Cp of reference equations of state (Cp0 of their
ideal-gas part), for compounds that P&D do not cover. Writes pure-properties/ideal_gas_reference.csv.

Usage (from the project root): python tools/refeq_to_pd.py

Cp = B + 2C T + 3D T^2 + 4E T^3 + 5F T^4 [BTU/(lb R)], T in R, least squares on 200-1000 K (as for Burcat);
A = 0; G from S(298.15 K, 1 atm) of the Burcat database (pure-properties/ideal_gas_burcat.csv), since only Cp
is taken from the reference equation (the zero of S only matters with reactions).
"""
import csv, math, os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PP = os.path.join(ROOT, 'pure-properties')
R = 8.314462618
BTU_LB, K_TO_R = 2.326, 1.8


def penoncello_r23(T):
    """R-23 (CHF3): Penoncello, Lemmon, Shan, Jacobsen (2003), J. Phys. Chem. Ref. Data 32, 1473, Eq. (8) and
    Table 3 [J/(mol K)]; valid 15-1500 K"""
    s = 3.999
    for N, u in ((2.371, 744.0), (3.237, 1459.0), (2.610, 2135.0), (0.8274, 4911.0)):
        x = u / T
        s += N * x * x * math.exp(x) / (math.exp(x) - 1) ** 2
    return R * s


REFS = [('75-46-7', 'TRIFLUOROMETHANE', 70.0138, penoncello_r23,
         'Penoncello, Lemmon, Shan, Jacobsen (2003), J. Phys. Chem. Ref. Data 32, 1473, Eq. 8 (Cp0)')]


def solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] -= f * M[k][j]
    x = [0.0] * n
    for k in range(n - 1, -1, -1):
        x[k] = (M[k][n] - sum(M[k][j] * x[j] for j in range(k + 1, n))) / M[k][k]
    return x


def fit(cp, MW):
    """B..F of Cp(T) [J/(mol K)] on 200-1000 K; the polynomial in t = TR/1000 for the conditioning"""
    Ts = [200 + 4 * k for k in range(201)]
    rows, ys = [], []
    for T in Ts:
        t = T * K_TO_R / 1000
        rows.append([1, 2 * t, 3 * t ** 2, 4 * t ** 3, 5 * t ** 4])
        ys.append(cp(T) / (MW * BTU_LB * K_TO_R))
    A = [[sum(r[i] * r[j] for r in rows) for j in range(5)] for i in range(5)]
    b = [sum(r[i] * y for r, y in zip(rows, ys)) for i in range(5)]
    x = solve(A, b)
    coef = [x[0], x[1] / 1e3, x[2] / 1e6, x[3] / 1e9, x[4] / 1e12]          # back to TR
    err = max(abs(pd_cp(coef, T, MW) / cp(T) - 1) for T in Ts)
    return coef, err


def pd_cp(c, T, MW):
    TR = T * K_TO_R
    return (c[0] + TR * (2 * c[1] + TR * (3 * c[2] + TR * (4 * c[3] + TR * 5 * c[4])))) * MW * BTU_LB * K_TO_R


def pd_s(c, G, T):
    TR = T * K_TO_R
    return c[0] * math.log(TR) + 2 * c[1] * TR + 1.5 * c[2] * TR ** 2 + 4 / 3 * c[3] * TR ** 3 + 1.25 * c[4] * TR ** 4 + G


def main():
    burcat = {}
    with open(os.path.join(PP, 'ideal_gas_burcat.csv'), encoding='utf-8') as f:
        for r in csv.DictReader(line for line in f if not line.startswith('#')):
            burcat[r['CAS']] = r
    with open(os.path.join(PP, 'ideal_gas_reference.csv'), 'w', encoding='utf-8', newline='') as fo:
        fo.write('# Passut-Danner coefficients (A..G, units of the input files of TPF/GC3) fitted by tools/refeq_to_pd.py\n'
                 '# to the ideal-gas Cp of reference equations of state, 200-1000 K; G from S(298.15 K, 1 atm) of Burcat.\n')
        w = csv.writer(fo)
        w.writerow(['CAS', 'name', 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'dCp_max', 'source'])
        for cas, name, MW, cp, src in REFS:
            c, err = fit(cp, MW)
            b = burcat[cas]
            cb = [float(b[k]) for k in 'BCDEF']
            G = pd_s(cb, float(b['G']), 298.15) - pd_s(c, 0.0, 298.15)
            w.writerow([cas, name, 0] + ['%.10g' % x for x in c] + ['%.10g' % G, '%.1e' % err, src])
            print('%s: Cp max. relative error of the polynomial %.1e (200-1000 K)' % (name, err))


if __name__ == '__main__':
    main()
