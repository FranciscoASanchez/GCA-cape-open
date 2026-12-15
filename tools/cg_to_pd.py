"""Ideal-gas Cp of the compounds of the database by the Constantinou-Gani method, from their GCA groups,
as Passut-Danner coefficients.

Usage (from the project root):
    python tools/cg_to_pd.py pure-properties/compounds.csv pure-properties/ideal_gas_cg.csv [reference.csv ...]

The GCA groups of each compound (column 'groups', ids of FOR010.DAT) are translated to first-order groups
of Constantinou-Gani (GCA_TO_CG), plus the second-order groups that the GCA groups identify without the
structure: ring of the size of the cyclic groups (one ring), CHOH and COH of secondary and tertiary
alcohols. The quaternary carbons that some GCA groups leave implicit ((B)CH3, (B)CH2: groups bonded to a
quaternary carbon) come from the formula: the assignment is accepted only if its atoms match the formula
of the compound, after adding as many C groups as carbons without hydrogen are missing.
Cp = a + b theta + c theta^2 (theta = (T - 298)/700) is exactly a Passut-Danner polynomial (E = F = 0);
A = 0 and G = 0 (the zeros of H and S of each compound; no formation properties).
Optional reference files (CSV with CAS and A..G, e.g. ideal_gas_burcat.csv, or compounds.csv with PD_A..):
the Cp of the method is compared with them at 300, 500 and 800 K (validation printed, not stored).
"""
import csv, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PP = os.path.join(os.path.dirname(HERE), 'pure-properties')
BTU_LB = 2.326
K_TO_R = 1.8

# GCA group id (FOR010.DAT) -> (first-order CG groups, second-order CG groups). The quaternary carbon of the
# groups with C(B) (CH3OC(B), CH2OC(B), C(B)COOH, CH3COOC(B), ACC(B)) is left out, like that of (B)CH3 and
# (B)CH2: it comes from the formula (in the database these groups are also used for an O or a COOH bonded to
# another functional group, e.g. methoxyacetic and malonic acids, without a quaternary carbon).
GCA_TO_CG = {
    1: (['CH3'], []), 2: (['CH2'], []), 3: (['CH', 'CH3'], []), 4: (['CH'], []),   # 4: CH (was CHCH2 until 2026-12-14)
    5: (['CH3'], []), 6: (['CH2'], []), 7: (['CH'], []), 8: (['C'], []),   # (B)CH and C (2026-12-14)
    17: (['CH=CH'], []), 18: (['CH2=CH'], []), 19: (['CH2=C'], []), 20: (['CH=C'], []),
    23: (['CH2', 'OH'], []), 24: (['CH', 'OH'], ['CHOH']), 25: (['C', 'OH'], ['COH']),
    26: (['CH2', 'OH'], []), 27: (['CH', 'OH'], ['CHOH']),
    30: (['CH3O', 'CH2'], []), 31: (['CH3O', 'CH'], []), 32: (['CH3O'], []),
    33: (['CH2O', 'CH2'], []), 34: (['CH2O', 'CH'], []), 35: (['CH2O'], []), 36: (['CH-O', 'CH'], []),
    39: (['CHO'], []), 40: (['CH3CO'], []), 41: (['CH2CO'], []),
    45: (['CH3', 'COOH'], []), 46: (['CH2', 'COOH'], []), 47: (['CH', 'COOH'], []), 48: (['COOH'], []),
    49: (['CH3COO', 'CH3'], []), 50: (['CH3COO', 'CH2'], []), 51: (['CH3COO', 'CH'], []),
    52: (['CH3COO'], []), 53: (['CH2COO', 'CH3'], []), 54: (['CH2COO', 'CH2'], []),
    55: (['CH2COO', 'CH'], []), 57: (['CH', 'COO', 'CH3'], []), 58: (['CH', 'COO', 'CH2'], []),
    68: (['CH2NH2'], []), 69: (['CHNH2'], []), 71: (['CH3NH'], []), 72: (['CH2NH'], []),
    75: (['CH3N'], []), 76: (['CH2N'], []),
    88: (['CH2SH'], []), 91: (['CH3S'], []), 92: (['CH2S'], []),
    119: (['CH2'], ['ring3']), 120: (['CH2'], ['ring4']), 121: (['CH2'], ['ring5']), 122: (['CH2'], ['ring6']),
    123: (['CH2'], ['ring7']), 124: (['CH2'], []),
    125: (['CH', 'CH3'], ['ring5']), 126: (['CH', 'CH3'], ['ring6']),
    127: (['CH', 'CH2'], ['ring5']), 128: (['CH', 'CH2'], ['ring6']),
    137: (['CH', 'CH2'], []), 140: (['CH', 'OH'], ['ring6']),
    163: (['ACH'], []), 164: (['AC'], []), 165: (['AC'], []), 166: (['ACCH3'], []), 167: (['ACCH2'], []),
    168: (['ACCH'], []), 169: (['AC'], []), 170: (['ACOH'], []), 171: (['AC', 'CH3O'], []),
    143: (['CH2O', 'CH2'], []), 144: (['CH2O', 'CH'], []), 145: (['CH-O', 'CH'], []),   # cyclic ethers (no ring term)
    146: (['CH2O', 'CH2'], []), 147: (['CH2O', 'CH'], []), 148: (['CH-O', 'CH'], []),
    210: (['CH2O', 'CH2'], []), 211: (['CH2O', 'CH'], []), 212: (['CH-O', 'CH'], []),
    213: (['CH2O', 'CH2'], []), 214: (['CH2O', 'CH'], []), 215: (['CH-O', 'CH'], []),
    172: (['AC', 'CH2O'], []), 173: (['AC', 'CH-O'], []), 185: (['ACCl'], []),
}


def atoms(s):
    out = {}
    for el, n in re.findall(r'([A-Z][a-z]?)(\d*)', s):
        out[el] = out.get(el, 0) + (int(n) if n else 1)
    return out


def read_cg(path):
    first, second = {}, {}
    with open(path, encoding='utf-8') as f:
        for r in csv.DictReader(l for l in f if not l.startswith('#')):
            v = (float(r['A']), float(r['B']), float(r['C']), atoms(r['atoms']))
            (first if r['order'] == '1' else second)[r['group']] = v
    return first, second


def assign(groups, formula, first):
    """CG groups {name: count} (first order, second order) of a compound, or None"""
    g1, g2, rings = {}, {}, set()
    for tok in groups.split():
        gid, n = (int(x) for x in tok.split(':'))
        if gid not in GCA_TO_CG:
            return None
        f1, f2 = GCA_TO_CG[gid]
        for g in f1:
            g1[g] = g1.get(g, 0) + n
        for g in f2:
            if g.startswith('ring'):
                rings.add(g)
            else:
                g2[g] = g2.get(g, 0) + n
    if len(rings) == 1:                  # one ring of known size (several sizes: no ring correction)
        g2[rings.pop()] = 1
    have = {}
    for g, n in g1.items():
        for el, k in first[g][3].items():
            have[el] = have.get(el, 0) + k * n
    want = atoms(formula)
    miss = {el: want.get(el, 0) - have.get(el, 0) for el in set(want) | set(have)}
    nC = miss.get('C', 0)
    if nC > 0 and all(v == 0 for el, v in miss.items() if el != 'C'):
        g1['C'] = g1.get('C', 0) + nC    # implicit quaternary carbons
    elif any(miss.values()):
        return None
    return g1, g2


def cp_coef(g1, g2, first, second):
    """a, b, c of Cp = a + b theta + c theta^2 [J/(mol K)]"""
    a = sum(first[g][0] * n for g, n in g1.items()) + sum(second[g][0] * n for g, n in g2.items()) - 19.7779
    b = sum(first[g][1] * n for g, n in g1.items()) + sum(second[g][1] * n for g, n in g2.items()) + 22.5981
    c = sum(first[g][2] * n for g, n in g1.items()) + sum(second[g][2] * n for g, n in g2.items()) - 10.7983
    return a, b, c


def to_pd(a, b, c, MW):
    """Passut-Danner A..G (BTU/lb, T in R) of Cp = a + b theta + c theta^2"""
    # Cp(T) = p0 + p1 T + p2 T^2 [J/(mol K)], T in K
    p0 = a - b * 298 / 700 + c * (298 / 700) ** 2
    p1 = b / 700 - 2 * c * 298 / 700 ** 2
    p2 = c / 700 ** 2
    k = 1 / (MW * BTU_LB * K_TO_R)       # J/(mol K) -> BTU/(lb R)
    q0, q1, q2 = p0 * k, p1 * k / K_TO_R, p2 * k / K_TO_R ** 2   # Cp in BTU/(lb R) with T in R
    return [0.0, q0, q1 / 2, q2 / 3, 0.0, 0.0, 0.0]


def pd_cp(c, T, MW):
    TR = T * K_TO_R
    B, C, D, E, F = c[1:6]
    return (B + 2 * C * TR + 3 * D * TR ** 2 + 4 * E * TR ** 3 + 5 * F * TR ** 4) * MW * BTU_LB * K_TO_R


def main():
    db, out = sys.argv[1:3]
    first, second = read_cg(os.path.join(PP, 'constantinou_gani_cp.csv'))
    rows = [r for r in csv.DictReader(l for l in open(db, encoding='utf-8') if not l.startswith('#'))]
    res = {}
    with open(out, 'w', newline='', encoding='utf-8') as f:
        f.write('# Passut-Danner coefficients (A..G, units of the input files of TPF/GC3) from the ideal-gas Cp of the\n')
        f.write('# Constantinou-Gani method (pure-properties/constantinou_gani_cp.csv), by tools/cg_to_pd.py from the\n')
        f.write('# GCA groups of each compound. A = 0, G = 0. cg_groups: the groups used (second order after "|").\n')
        w = csv.writer(f)
        w.writerow(['CAS', 'name', 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'cg_groups', 'source'])
        for r in rows:
            g = assign(r['groups'], r['formula'], first)
            if g is None:
                continue
            coef = to_pd(*cp_coef(g[0], g[1], first, second), float(r['MW']))
            res[r['CAS']] = (r, coef)
            desc = ' '.join('%s:%d' % x for x in g[0].items()) + ' | ' + ' '.join('%s:%d' % x for x in g[1].items())
            w.writerow([r['CAS'], r['name']] + ['%.10g' % x for x in coef] +
                       [desc.strip(' |'), 'Constantinou-Gani (1994), Cp parameters of Poling et al. (2001)'])
    print('%d of %d compounds with Constantinou-Gani groups' % (len(res), len(rows)))
    # validation against references
    for ref in sys.argv[3:]:
        errs = []
        for r in csv.DictReader(l for l in open(ref, encoding='utf-8') if not l.startswith('#')):
            key = 'PD_A' if 'PD_A' in r else 'A'
            if not r.get(key) or r['CAS'] not in res:
                continue
            cr = [float(r[key[:-1] + k]) for k in 'ABCDEFG']
            row, cc = res[r['CAS']]
            MW = float(row['MW'])
            e = [pd_cp(cc, T, MW) / pd_cp(cr, T, MW) - 1 for T in (300, 500, 800)]
            errs.append((max(abs(x) for x in e), row['name'], e))
        errs.sort()
        if errs:
            m = [x[0] for x in errs]
            print('%s: %d compounds; max |dCp| median %.3f, p90 %.3f, max %.3f' %
                  (os.path.basename(ref), len(m), m[len(m) // 2], m[int(0.9 * len(m))], m[-1]))
            for x in errs[-8:]:
                print('   %-34s %s' % (x[1][:34], ' '.join('%+.3f' % v for v in x[2])))


if __name__ == '__main__':
    main()
