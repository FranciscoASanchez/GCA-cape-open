"""Pair (d_c, T_c) of d(T) from two saturation points, for compounds of low vapor pressure (criterion of the
author, 2026-12-16): if 0.5 Tc > 300 K, d(T) must reproduce the vapor pressure at 300 K and at the NBP, not only
at the NBP. d at each temperature is fitted to its saturation pressure (tools/fit_dc, with any Tc: d(T) at that
T is what matters), and the pair (d_c, T_c) of

    d(T) = 1.065655 d_c [1 - 0.12 exp(-2 T_c / (3 T))]

that gives both d(300 K) and d(NBP) is solved; T_c is then a reference temperature of d(T) and the critical
point goes to Tc_crit_K, Pc_crit_atm.

Saturation pressure at 300 K (DIPPR 801, used only as fitting datum, never stored; local files in
"Nueva carpeta/", not in git):
  - liquid at 300 K (triple point <= 300 K): vapor-pressure equation (DIPPR_vp.csv);
  - solid at 300 K: sublimation pressure (DIPPR_svp.csv) taken to the subcooled liquid with the enthalpy of
    fusion, ln(pL/pS) = (dH_fus/R)(1/T - 1/T_t);
  - solid without sublimation pressure: pending (d(300 K) from Espinosa et al. 2002 with R_vdW of Pereda,
    from the liquid volume at 298 K, needs the solid density; until then, the NBP alone).
"""
import csv, math, os, re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DIPPR_DIR = os.path.join(ROOT, 'Nueva carpeta')
T_LOW = 300.0
R = 8.314462618
ATM = 101325.0


def _float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def cas_valid(c):
    """form and check digit of a CAS number"""
    m = re.match(r'^(\d{2,7})-(\d\d)-(\d)$', c)
    if not m:
        return False
    digits = (m.group(1) + m.group(2))[::-1]
    return sum((k + 1) * int(d) for k, d in enumerate(digits)) % 10 == int(m.group(3))


def norm_cas(s):
    """CAS number; some came converted to a date by the spreadsheet: 0872-05-09 for 872-05-9, and with a
    four-digit year 1998-06-06 for 98-06-6 (the check digit decides)"""
    m = re.match(r'^\s*(\d{1,2})/(\d{1,2})/(\d{4,7})\s*$', s)       # month/day/year: 9/3/7642 for 7642-09-3
    if m:
        for mo, dd in ((m.group(1), m.group(2)), (m.group(2), m.group(1))):
            cas = '%s-%02d-%s' % (m.group(3), int(mo), dd)
            if len(dd) == 1 and cas_valid(cas):
                return cas
        return s.strip()
    m = re.match(r'^\s*0*(\d+)-(\d\d)-0*(\d)\s*$', s)
    if not m:
        return s.strip()
    a, b, c = m.groups()
    cas = '%s-%s-%s' % (a, b, c)
    if not cas_valid(cas) and len(a) == 4 and a[:2] in ('19', '20') and cas_valid('%s-%s-%s' % (a[2:], b, c)):
        cas = '%s-%s-%s' % (a[2:], b, c)
    return cas


def tables():
    """{CAS: dict(TPT, HFUS [J/kmol], vp, svp)} from the local DIPPR files; {} if they are not there"""
    path = os.path.join(DIPPR_DIR, 'DIPPR_Prop consT.csv')
    if not os.path.exists(path):
        return {}
    def eqs(name):
        out = {}
        with open(os.path.join(DIPPR_DIR, name), encoding='utf-8', errors='replace') as f:
            for r in csv.DictReader(f):
                if r.get('EqnID') == '101' and _float(r.get('A')) is not None:
                    out[r['ChemID']] = r
        return out
    vp, svp = eqs('DIPPR_vp.csv'), eqs('DIPPR_svp.csv')
    out = {}
    with open(path, encoding='utf-8', errors='replace') as f:
        for r in csv.DictReader(f):
            cas = norm_cas(r.get('CASN') or '')
            if cas:
                out[cas] = dict(TPT=_float(r.get('TPT')), HFUS=_float(r.get('HFUS')), vp=vp.get(r['ChemID']),
                                svp=svp.get(r['ChemID']))
    return out


def eq101(r, T):
    """DIPPR equation 101 [Pa]"""
    A, B, C, D = (_float(r[k]) or 0.0 for k in 'ABCD')
    E = _float(r['E']) or 0.0
    return math.exp(A + B / T + C * math.log(T) + D * T ** E)


def p_low(cas, tab):
    """(saturation pressure of the liquid at 300 K [atm] or None, route, note)"""
    d = tab.get(cas)
    if d is None or d['vp'] is None:
        return None, 'nbp', 'no DIPPR vapor-pressure equation: d_c fitted to the NBP only'
    Tt = d['TPT'] or 0.0
    if Tt <= T_LOW:
        vp = d['vp']
        note = ''
        if T_LOW < (_float(vp['Min_T']) or 0) - 1e-6:
            note = ' (equation extrapolated below its Min_T = %.1f K)' % float(vp['Min_T'])
        return eq101(vp, T_LOW) / ATM, 'liquid', note
    if d['svp'] is not None and d['HFUS']:
        pS = eq101(d['svp'], T_LOW)
        pL = pS * math.exp(d['HFUS'] / 1000 / R * (1 / T_LOW - 1 / Tt))
        return pL / ATM, 'solid', ' (solid at 300 K, T_t = %.1f K: sublimation pressure to the subcooled liquid)' % Tt
    return None, 'pending', ('solid at 300 K (T_t = %.1f K) without sublimation pressure: d_c fitted to the NBP '
                             'only (d(300 K) from the solid density pending)' % Tt)


def d_of_T(dc, Tc, T):
    return 1.065655 * dc * (1 - 0.12 * math.exp(-2 * Tc / (3 * T)))


RATIO_MAX = 1.05   # largest d(300 K)/d(NBP) accepted (author, 2026-12-16): beyond what d(T) allows, the closest pair


def solve_pair(d_low, d_nbp, T_nbp, Tc_guess):
    """(Tc, dc, kind) with d(300 K) = d_low and d(T_nbp) = d_nbp: kind 'exact', the root nearest to Tc_guess (in
    ln Tc). If the ratio d_low/d_nbp is above the largest one the form of d(T) allows (~1.02-1.04) but not above
    RATIO_MAX, kind 'closest': the Tc of that maximum and the geometric mean of the d_c of both points (the
    deviation is shared). None otherwise (ratio < 1 or > RATIO_MAX)."""
    ratio = d_low / d_nbp
    g = lambda Tc, T: 1.065655 * (1 - 0.12 * math.exp(-2 * Tc / (3 * T)))
    f = lambda Tc: g(Tc, T_LOW) / g(Tc, T_nbp) - ratio
    grid = [10 ** (1 + 4 * k / 4000) for k in range(4001)]          # 10 K to 1e5 K
    roots = []
    for a, b in zip(grid, grid[1:]):
        fa, fb = f(a), f(b)
        if fa == 0:
            roots.append(a)
        elif fa * fb < 0:
            for _ in range(200):
                m = math.sqrt(a * b)
                if f(a) * f(m) <= 0:
                    b = m
                else:
                    a = m
            roots.append(math.sqrt(a * b))
    if roots:
        Tc = min(roots, key=lambda x: abs(math.log(x / Tc_guess)))
        return Tc, d_low / g(Tc, T_LOW), 'exact'
    if not (1 < ratio <= RATIO_MAX):
        return None
    lo, hi = 10.0, 1e5                                                  # maximum of the ratio (golden section)
    for _ in range(200):
        m1, m2 = lo + 0.382 * (hi - lo), hi - 0.382 * (hi - lo)
        if f(m1) < f(m2):
            lo = m1
        else:
            hi = m2
    Tc = (lo + hi) / 2
    return Tc, math.sqrt(d_low / g(Tc, T_LOW) * d_nbp / g(Tc, T_nbp)), 'closest'
