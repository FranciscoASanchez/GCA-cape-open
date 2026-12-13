"""Passut-Danner coefficients fitted to the ideal-gas NASA polynomials of the Burcat database, for the
compounds of the compound database (by CAS number).

Usage (from the project root):
    python tools/burcat_to_pd.py BURCAT.THR pure-properties/compounds.csv pure-properties/ideal_gas_burcat.csv

Source: E. Goos, A. Burcat, B. Ruscic, "Extended Third Millennium Ideal Gas and Condensed Phase
Thermochemical Database for Combustion with Updates from Active Thermochemical Tables"
(https://burcat.technion.ac.il/; file BURCAT.THR, local, not in git). Free of charge with proper
quotation; its sale is forbidden.

Passut-Danner form (CLAUDE.md, src/ideal_gas.f90), T in degrees Rankine, per lb:
    H = A + B T + C T^2 + D T^3 + E T^4 + F T^5   [BTU/lb]
    S = B ln T + 2 C T + 3/2 D T^2 + 4/3 E T^3 + 5/4 F T^4 + G   [BTU/(lb R)], at 1 atm
Fit: Cp = dH/dT (4th degree in T) by least squares on the relative error, at points of the NASA polynomials
in [T_MIN, T_MAX] (within their range of validity). A = 0 (zero of H of each compound: only matters with
reactions, which need the formation properties anyway). G from the absolute entropy of the NASA polynomials
at 298.15 K, from 1 bar (their standard state) to 1 atm.
In 200-1000 K the NASA polynomial (Cp/R of 4th degree in T) has the Passut-Danner form: the conversion is
exact there (dCp_max ~ 1e-12); above 1000 K, the polynomial of the low range is extrapolated.
Output columns: CAS, name, A..G (units of the input files: C..F not scaled), T range [K], maximum relative
deviation of Cp and of S in the range, the Burcat label of the species, method ('data': compiled from
experimental data; 'calc': quantum-chemical calculation or estimate, see CALC), its references and the
source.
"""
import csv, math, re, sys

R = 8.314462618          # J/(mol K)
BTU_LB = 2.326           # J/g per BTU/lb (exact)
K_TO_R = 1.8
T_MIN, T_MAX, NPTS = 200.0, 1000.0, 60
T_REF = 298.15
SOURCE = ('Fitted to the NASA polynomials of Goos, Burcat, Ruscic, Extended Third Millennium Ideal Gas '
          'Thermochemical Database (burcat.technion.ac.il, 2023)')

cas_re = re.compile(r'^\d{2,7}-\d\d-\d(\s|$)')


def fnum(s):
    return float(s.replace('D', 'E'))


# Species whose comment names a quantum-chemical calculation or an estimate: their Cp comes from the
# calculation (statistical mechanics with rigid rotor and hindered rotors), which for flexible molecules is
# several percent low (e.g. 1-pentanol 118 J/(mol K) at 298 K, 133 by Constantinou-Gani, 1-butanol 108).
# Estimates of Benson type (NIST 94, Thergas) are included. The rest are compiled from spectroscopic and
# calorimetric data (Chao et al., Chen et al., TRC tables, Stull-Westrum-Sinke, JANAF, Gurvich, ...).
# Osmont et al. (2007) are DFT calculations.
CALC = re.compile(r'G3B3|G3|G4|B3LYP|QCISD|CBS|MP2|BAC|Benson|Thergas|NIST ?94|Estimat|Dewar|Osmont', re.I)


def read_burcat(path):
    """CAS -> list of gas species (label, Tlow, Thigh, a_low[7], a_high[7], method, comment), method 'data' or
    'calc' (from the comment that precedes the species)"""
    L = open(path, encoding='latin-1').read().split('\n')
    out, cur, txt = {}, [], []
    for i, ln in enumerate(L):
        if cas_re.match(ln):
            cur, txt = ln.split(), []
            continue
        if not (len(ln) >= 80 and ln[79] == '1' and i + 3 < len(L) and L[i + 3][79:80] == '4'):
            txt.append(ln.strip())
            continue
        if ln[44] == 'G':
            try:
                nums = []
                for k in (1, 2, 3):
                    s = L[i + k]
                    nums += [fnum(s[15 * j:15 * j + 15]) for j in range(5) if s[15 * j:15 * j + 15].strip()]
                tlo, thi = float(ln[45:55]), float(ln[55:65])
            except ValueError:   # fields with N/A
                continue
            high, low = nums[0:7], nums[7:14]
            comment = ' '.join(t for t in txt if t)
            method = 'calc' if CALC.search(comment) else 'data'
            for c in cur:
                out.setdefault(c, []).append((ln[:24].strip(), tlo, thi, low, high, method, comment))
        txt = []
    return out


def refs(comment):
    """the references named in the comment of a species (REF=...), short"""
    r = [x.strip(' ;,.') for x in re.findall(r'REF\s*=\s*([^{}]*?)(?=\s+HF|\s+REF|\s+Max|\s+MAX|[{}]|$)', comment)]
    return '; '.join(dict.fromkeys(x for x in r if x))[:200]


def nasa(a, T):
    """Cp/R and S/R (1 bar) of one NASA range"""
    cp = a[0] + T * (a[1] + T * (a[2] + T * (a[3] + T * a[4])))
    s = a[0] * math.log(T) + T * (a[1] + T * (a[2] / 2 + T * (a[3] / 3 + T * a[4] / 4))) + a[6]
    return cp, s


def nasa_sp(sp, T):
    return nasa(sp[3] if T <= 1000.0 else sp[4], T)


def solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for k in range(n):
        p = max(range(k, n), key=lambda r: abs(M[r][k]))
        M[k], M[p] = M[p], M[k]
        for r in range(k + 1, n):
            f = M[r][k] / M[k][k]
            for c in range(k, n + 1):
                M[r][c] -= f * M[k][c]
    x = [0.0] * n
    for k in range(n - 1, -1, -1):
        x[k] = (M[k][n] - sum(M[k][c] * x[c] for c in range(k + 1, n))) / M[k][k]
    return x


def fit(sp, MW):
    t0, t1 = max(T_MIN, sp[1]), min(T_MAX, sp[2])
    Ts = [t0 + (t1 - t0) * i / (NPTS - 1) for i in range(NPTS)]
    # Cp [BTU/(lb R)] at T [R]; fit in x = T_R/1000 (conditioning), weights 1/Cp (relative error)
    pts = [(T * K_TO_R, nasa_sp(sp, T)[0] * R / MW / BTU_LB / K_TO_R) for T in Ts]
    N = [[0.0] * 5 for _ in range(5)]
    v = [0.0] * 5
    for TR, cp in pts:
        x = TR / 1000.0
        w = 1.0 / cp ** 2
        ph = [x ** j for j in range(5)]
        for j in range(5):
            v[j] += w * ph[j] * cp
            for k in range(5):
                N[j][k] += w * ph[j] * ph[k]
    c = solve(N, v)
    a = [c[j] / 1000.0 ** j for j in range(5)]     # Cp = a0 + a1 TR + ... + a4 TR^4
    B, C, D, E, F = a[0], a[1] / 2, a[2] / 3, a[3] / 4, a[4] / 5
    cpf = lambda TR: B + 2 * C * TR + 3 * D * TR ** 2 + 4 * E * TR ** 3 + 5 * F * TR ** 4
    sf = lambda TR: B * math.log(TR) + 2 * C * TR + 1.5 * D * TR ** 2 + 4 / 3 * E * TR ** 3 + 1.25 * F * TR ** 4
    s_si = lambda T: (nasa_sp(sp, T)[1] * R - R * math.log(1.01325)) / MW / BTU_LB / K_TO_R   # 1 atm
    G = s_si(T_REF) - sf(T_REF * K_TO_R)
    dcp = max(abs(cpf(TR) / cp - 1) for TR, cp in pts)
    ds = max(abs((sf(T * K_TO_R) + G) / s_si(T) - 1) for T in Ts)
    return [0.0, B, C, D, E, F, G], t0, t1, dcp, ds


def main():
    thr, db, out = sys.argv[1:4]
    bur = read_burcat(thr)
    rows = [r for r in csv.DictReader(l for l in open(db, encoding='utf-8') if not l.startswith('#'))]
    n = 0
    with open(out, 'w', newline='', encoding='utf-8') as f:
        f.write('# Passut-Danner coefficients (A..G, units of the input files of TPF/GC3) fitted by tools/burcat_to_pd.py\n')
        f.write('# to the NASA polynomials of Goos, Burcat, Ruscic (Extended Third Millennium Ideal Gas Thermochemical\n')
        f.write('# Database, burcat.technion.ac.il). A = 0; G from S(298.15 K) at 1 atm. dCp_max, dS_max: relative.\n')
        w = csv.writer(f)
        w.writerow(['CAS', 'name', 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'Tmin_K', 'Tmax_K', 'dCp_max', 'dS_max',
                    'burcat_label', 'method', 'burcat_ref', 'source'])
        for r in rows:
            sps = bur.get(r['CAS'])
            if not sps:
                continue
            sp = sps[0]
            if len(sps) > 1:   # several gas entries with the same CAS: the one with the widest low range
                sp = min(sps, key=lambda s: s[1])
            coef, t0, t1, dcp, ds = fit(sp, float(r['MW']))
            w.writerow([r['CAS'], r['name']] + ['%.10g' % x for x in coef] +
                       ['%g' % t0, '%g' % t1, '%.2e' % dcp, '%.2e' % ds, sp[0], sp[5], refs(sp[6]), SOURCE])
            n += 1
    print('%d compounds fitted' % n)


if __name__ == '__main__':
    main()
