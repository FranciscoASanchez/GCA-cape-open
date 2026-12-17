"""Builds the compound database pure-properties/compounds.csv (src/gca_database.f90) from the author's
spreadsheets, without redistributing DIPPR data.

Usage (from the project root; the spreadsheets are local and not in git):
  python tools/build_compounds.py prepare   -> pure-properties/build/fit_db.csv  (private: has the NBP)
  tools/fit_dc pure-properties/build/fit_db.csv data/ pure-properties/build/fit_out.tsv
  python tools/build_compounds.py merge     -> pure-properties/compounds.csv     (public)
(`make -C tools compounds` runs the three steps.)

Sources (pure-properties/):
  CAS, GC & dc+Tc+NBP.xlsx, sheet "Base datos Mari": CAS, name, formula, family, group configuration
      (attractive and associating) and d_c. Its TC and NBP are DIPPR values: TC is not used and NBP is
      only the datum to which d_c is fitted (it is not written to compounds.csv).
  same file, sheet "Hoja1": pure-compound properties predicted with the GCA-EOS (columns C:K: Tc, Pc,
      vc, Zc, Tb, ...); Tc and Pc are used for the compounds without an experimental source.
  Tc_cobertura_completa.ods: the author's notes per compound (column GCA_groups = "x": the group
      configuration is not valid, the compound is left out; notes such as "que lo ingrese el usuario":
      left out; references to the author's papers: kept in the notes, to be transcribed).
  critical_data.csv (tools/critical/make_critical.py, in git): experimental Tc and Pc with their reference.
  own_pairs.csv (in git): (Tc, d_c) pairs of the author's publications; they replace everything else.
  ../data/FOR010.DAT: T* of each attractive group; for a compound that is a single molecular group,
      Tc = T* (the critical temperature used in the original parameterization).

Choice of Tc, the parameter of d(T) (decisions of the author, 2026-12-12):
  1. molecular compounds (one attractive group, count 1, T* != 600): T* of the group, except the inorganic
     ones that Mathews (1972) gives (critical_data.csv);
  2. critical_data.csv (articles of critical properties), if present;
  3. Tc predicted with the GCA-EOS (Hoja1);
  published (Tc, d_c) pairs (see apply_published) are kept as they are.
Compounds left out: groups marked not valid in the ODS, notes of the author, groups without parameters
or unpublished ((B)CCOO*: aromatic esters), acrylates and methacrylates, unsaturated acids.
d_c is then fitted with that Tc to the normal boiling point (DIPPR 801 used as fitting datum, not
redistributed); without NBP, the d_c of the sheet is kept. Pc (also for molecular compounds and published
pairs): critical_data.csv, else the GCA
prediction (Hoja1), else 7.337449944 Tc/d_c^3 (the estimate of d_c from Tc and Pc, inverted). omega:
computed with the model (Psat at 0.7 Tc and Pc). MW: from the formula (IUPAC standard atomic weights).
"""
import sys, os, re, csv, zipfile, xml.etree.ElementTree as ET
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cg_to_pd   # noqa: E402  (Constantinou-Gani ideal-gas Cp from the GCA groups)
import dc_two_point   # noqa: E402  (pair (d_c, T_c) from the saturation pressures at 300 K and at the NBP)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PP = os.path.join(ROOT, 'pure-properties')
BUILD = os.path.join(PP, 'build')
XLSX = os.path.join(PP, 'CAS, GC & dc+Tc+NBP.xlsx')
ODS = os.path.join(PP, 'Tc_cobertura_completa.ods')
CRIT = os.path.join(PP, 'critical_data.csv')
EXTRA_CSV = os.path.join(PP, 'extra_compounds.csv')   # compounds that are not in the sheet
FOR010 = os.path.join(ROOT, 'data', 'FOR010.DAT')
FOR014 = os.path.join(ROOT, 'data', 'FOR014.DAT')

# Conventional standard atomic weights (IUPAC 2021, abridged to what the formulas use)
AW = {'H': 1.008, 'D': 2.014, 'He': 4.0026, 'Li': 6.94, 'Be': 9.0122, 'B': 10.81, 'C': 12.011, 'N': 14.007,
      'O': 15.999, 'F': 18.998, 'Ne': 20.180, 'Na': 22.990, 'Mg': 24.305, 'Al': 26.982, 'Si': 28.085,
      'P': 30.974, 'S': 32.06, 'Cl': 35.45, 'Ar': 39.95, 'K': 39.098, 'Ca': 40.078, 'Ti': 47.867,
      'V': 50.942, 'Cr': 51.996, 'Fe': 55.845, 'Cu': 63.546, 'Zn': 65.38, 'Ga': 69.723, 'Ge': 72.630,
      'As': 74.922, 'Se': 78.971, 'Br': 79.904, 'Kr': 83.798, 'Ag': 107.87, 'Sb': 121.76, 'I': 126.90,
      'Xe': 131.29, 'Ba': 137.33, 'Hg': 200.59, 'Pb': 207.2, 'Bi': 208.98}

# Notes of the ODS that leave a compound out (to be entered by the user, or without valid groups)
EXCLUDE_NOTES = ('usuario', 'no hay grupo', 'no tenemos', 'revisar', 'no, ', 'insaturados aún no',
                 'gran desafío', 'mejor no incluirlo')

PUBLIC_COLUMNS = ['CAS', 'name', 'formula', 'family', 'MW', 'Tc_K', 'Tc_source', 'Pc_atm', 'Pc_source', 'Tc_crit_K',
                  'Pc_crit_atm', 'crit_source',
                  'omega', 'omega_source', 'dc', 'dc_source', 'Tsat_K', 'Psat_atm', 'c_Peneloux', 'groups',
                  'assoc_groups', 'PD_A', 'PD_B', 'PD_C', 'PD_D', 'PD_E', 'PD_F', 'PD_G', 'Cp_source',
                  'status', 'notes']


def num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def molar_mass(formula):
    if not re.fullmatch(r'([A-Z][a-z]?\d*)+', formula or ''):
        return None
    mw = 0.0
    for el, k in re.findall(r'([A-Z][a-z]?)(\d*)', formula):
        if el not in AW:
            return None
        mw += AW[el] * (int(k) if k else 1)
    return round(mw, 4)


def pairs(row, start, stop):
    """(id, count) pairs: the numbers from column `start` (before column `stop`) up to the terminator of
    the sheet ('60*0', or '#REF!' where the terminator formula broke), read two by two; empty cells and
    (0, 0) are skipped. Returns (pairs, text): text is a note written among the groups ('OJO REVISAR!!',
    a group name) or 'incomplete pair'."""
    def term(x):
        return isinstance(x, str) and ('*' in x or '#REF' in x)
    cells = list(row[start:stop])
    while cells and (term(cells[0]) or cells[0] is None):   # a terminator spilled from the previous block
        if not term(cells[0]):
            break
        cells.pop(0)
    nums = []
    for x in cells:
        if term(x):
            break
        if isinstance(x, str):
            return [], x
        if x is not None:
            nums.append(x)
    while nums and nums[-1] == 0:   # zero padding of the sheet
        nums.pop()
    if len(nums) % 2:
        return [], 'incomplete pair'
    out = [(int(nums[k]), int(nums[k + 1])) for k in range(0, len(nums), 2) if (nums[k], nums[k + 1]) != (0, 0)]
    return out, ''


def cas_ok(c):
    p = c.split('-')
    if len(p) != 3 or not all(x.isdigit() for x in p) or not (2 <= len(p[0]) <= 7) or len(p[1]) != 2 or len(p[2]) != 1:
        return False
    d = p[0] + p[1]
    return sum(int(x) * (i + 1) for i, x in enumerate(reversed(d))) % 10 == int(p[2])


def fix_cas(x):
    """CAS of the sheet; numbers that Excel turned into dates (serial 2097470 = 7642-09-03) are recovered."""
    if x is None:
        return ''
    s = str(x).strip()
    if cas_ok(s):
        return s
    if re.fullmatch(r'\d+(\.0)?', s):
        import datetime
        try:
            d = datetime.date(1899, 12, 30) + datetime.timedelta(days=int(float(s)))
        except OverflowError:
            return ''
        c = '%d-%02d-%d' % (d.year, d.month, d.day)
        if d.day < 10 and cas_ok(c):
            return c
    return ''


# Compounds left out by decision of the author
EXCLUDE_NAMES = {'MALEIC ACID': 'unsaturated acids not modeled yet',
}

# Errors of the sheet in the group configuration (checked by hand; the published (Tc, d_c) pair of each
# compound reproduces its saturation point with the corrected configuration)
GROUP_FIX = {
    'TRIETHYLENETETRAMINE': {'assoc': [(23, 2), (24, 2)]},             # sheet: 4:2 (sec. alcohol) for -NH-
    # sheet: 2 CH3NH (secondary amine); symmetric tertiary configuration 4 CH3 + 2 CH2N (thesis pair: NBP +0.7 %)
    'TETRAMETHYLETHYLENEDIAMINE': {'groups': [(1, 4), (76, 2)], 'assoc': [(25, 2)]},
    # sheet: 2 CH3 + CH2 + CHCH3 + CH3N (branched); 3 CH3 + 2 CH2 + CH2N (thesis pair: NBP +0.3 %)
    'N,N-DIMETHYL-N-BUTYLAMINE': {'groups': [(1, 3), (2, 2), (76, 1)]},
    # 3-methylfuran: a(CHOCH) + aCH + aCCH3 (Gonzalez Prieto et al. 2015); sheet: that of 2-methylfuran
    '3-METHYLFURAN': {'groups': [(163, 1), (166, 1), (175, 1)]},
    # one aCH too many in the sheet (7 and 6 carbon atoms)
    '2,3-DIMETHYLFURAN': {'groups': [(1, 1), (163, 1), (166, 1), (176, 1)]},
    'FURFURYL ALCOHOL': {'groups': [(23, 1), (163, 2), (176, 1)]},
    # Corrections of the author (2026-12-13) after the check of the groups against the formula (atoms of the
    # Constantinou-Gani translation, tools/cg_to_pd.py): CH2 too many in the n-alkanoic acids (the GCA acid group
    # CH2COOH has its CH2), aromatic and branched groups, CH3OCH for a secondary carbon, ACCH2 for ACCH3
    # (2-phenylethanol), NH counts of the amines. The quaternary C of METHYL t-BUTYL SULFIDE (no area) is implicit.
    '2,5-DIMETHYL-2,4-HEXADIENE': {'groups': [(1, 4), (20, 2)]},
    'p-TERPHENYL': {'groups': [(163, 14), (165, 4)]},
    'm-TERPHENYL': {'groups': [(163, 14), (165, 4)]},
    'o-TERPHENYL': {'groups': [(163, 14), (165, 4)]},
    'METHACROLEIN': {'groups': [(1, 1), (19, 1), (39, 1)]},
    'ACETOPHENONE': {'groups': [(40, 1), (163, 5), (165, 1)]},
    'PROPIONIC ACID': {'groups': [(1, 1), (46, 1)]},
    'n-UNDECANOIC ACID': {'groups': [(1, 1), (2, 8), (46, 1)]},
    'n-DODECANOIC ACID': {'groups': [(1, 1), (2, 9), (46, 1)]},
    'n-TRIDECANOIC ACID': {'groups': [(1, 1), (2, 10), (46, 1)]},
    'n-TETRADECANOIC ACID': {'groups': [(1, 1), (2, 11), (46, 1)]},
    'PENTADECANOIC ACID': {'groups': [(1, 1), (2, 12), (46, 1)]},
    'n-HEXADECANOIC ACID': {'groups': [(1, 1), (2, 13), (46, 1)]},
    'STEARIC ACID': {'groups': [(1, 1), (2, 15), (46, 1)]},
    'NONADECANOIC ACID': {'groups': [(1, 1), (2, 16), (46, 1)]},
    'n-EICOSANIC ACID': {'groups': [(1, 1), (2, 17), (46, 1)]},
    'LINOLEIC ACID': {'groups': [(1, 1), (2, 11), (17, 2), (46, 1)]},
    '1-METHYL-3-(METHYLETHOXY)BENZENE': {'groups': [(1, 2), (163, 4), (166, 1), (173, 1)]},
    'DIISOBUTYLAMINE': {'groups': [(1, 2), (2, 1), (3, 2), (72, 1)]},
    'METHYL t-BUTYL SULFIDE': {'groups': [(5, 3), (91, 1)]},
    '2-PHENYLETHANOL': {'groups': [(23, 1), (163, 5), (167, 1)]},
    'PENTAETHYLENE HEXAMINE': {'groups': [(2, 4), (68, 2), (72, 4)]},
    '2-METHOXY PROPANOL-1': {'groups': [(1, 1), (23, 1), (31, 1)]},
    'DI(2-ETHYLHEXYL)ADIPATE': {'groups': [(1, 4), (2, 8), (4, 2), (54, 2)]},
    'DIMETHYLETHANOLAMINE': {'groups': [(1, 1), (2, 1), (23, 1), (75, 1)]},
    'TETRAETHYLENEPENTAMINE': {'groups': [(2, 3), (68, 2), (72, 3)], 'assoc': [(23, 2), (24, 3)]},
    'ACENAPHTHENE': {'groups': [(121, 2), (163, 6), (165, 4)]},   # rough: an ACH-cyCH2 group would be needed
    'NONYLPHENOL': {'groups': [(1, 2), (2, 2), (3, 2), (163, 4), (168, 1), (170, 1)]},
    'DIISOPROPANOLAMINE': {'groups': [(1, 2), (2, 1), (24, 2), (72, 1)], 'assoc': [(4, 2), (24, 1)]},   # sec. amine
    '3-METHYLUNDECANE': {'groups': [(1, 2), (2, 8), (3, 1)]},
    # Highly branched alkanes (author, 2026-12-14): group 7 becomes (B)CH (a CH bonded to a quaternary carbon) and
    # group 8 the quaternary carbon C (q = 0: no attraction, but it counts for the size); the sheet used
    # (B)CHCH3/(B)CHCH2, which never had parameters. Explicit C in these; other (B) compounds still leave it implicit.
    # Molecular groups of FOR010 without a configuration in the sheet (2026-12-15); H2S and CHF3 have
    # associating groups (33, 46) but no association parameter other than 0 or missing: left out
    'CARBON MONOXIDE': {'groups': [(191, 1)]},
    # propane with its molecular group C3H8 (199), not 2 CH3 + CH2 as in Gonzalez Prieto et al. (2015) (author,
    # 2026-12-16); its pair in own_pairs.csv
    'PROPANE': {'groups': [(199, 1)], 'assoc': []},
    'HELIUM-4': {'groups': [(186, 1)]},
    'HYDROGEN SULFIDE': {'groups': [(203, 1)]},
    'CARBON DISULFIDE': {'groups': [(205, 1)]},
    'TRIFLUOROMETHANE': {'groups': [(206, 1)]},
    # Epoxides (author, 2026-12-14): the sheet used the cycloacetal groups (149-151); ring of 3 c(CH2OCH)-(C3)
    # (211) and the cycloether associating group cO (12), which cross-associates with -OH
    '2,3-EPOXY-1-PROPANOL': {'groups': [(23, 1), (211, 1)], 'assoc': [(3, 1), (12, 1)]},
    '1,2-EPOXY-3-PHENOXYPROPANE': {'groups': [(163, 5), (172, 1), (211, 1)], 'assoc': [(12, 1), (17, 1)]},
    '2,2,3-TRIMETHYLBUTANE': {'groups': [(1, 2), (5, 3), (7, 1), (8, 1)]},
    '2,2,3-TRIMETHYLPENTANE': {'groups': [(1, 2), (2, 1), (5, 3), (7, 1), (8, 1)]},
    '2,3,3-TRIMETHYLPENTANE': {'groups': [(1, 3), (5, 2), (6, 1), (7, 1), (8, 1)]},
    '2,2,3,4-TETRAMETHYLPENTANE': {'groups': [(1, 2), (3, 1), (5, 3), (7, 1), (8, 1)]},
    '2,3,3,4-TETRAMETHYLPENTANE': {'groups': [(1, 4), (5, 2), (7, 2), (8, 1)]},
    '3-METHYL-3-ETHYLPENTANE': {'groups': [(1, 3), (5, 1), (6, 3), (8, 1)]},
    '3,3-DIETHYLPENTANE': {'groups': [(1, 4), (6, 4), (8, 1)]},
    '2,2-DIMETHYL-3-ETHYLPENTANE': {'groups': [(1, 2), (2, 2), (5, 3), (7, 1), (8, 1)]},
}

GROUP_FIX = {k.upper(): v for k, v in GROUP_FIX.items()}   # looked up by the upper-case name
GLYCOL_GROUP = {26: 23, 27: 24, 28: 25}   # gCH2OH, gCHOH, gCOH -> CH2OH, CHOH, COH (see build)

# Compounds whose own-paper source does not apply to the current group databases: d_c fitted to the NBP
# Own pairs whose d_c no longer applies to the current groups: the published Tc is kept and d_c is fitted again
OWN_REFIT = {
    # the published d_c (5.5715) reproduces the NBP exactly with the configuration 1:2 2:3 4:1 of the old group
    # CHCH2; with CH + CH2 (2026-12-14) Psat(NBP) is 17 % low (author, 2026-12-14: refit d_c)
    '104-76-7': 'd_c of Gonzalez Prieto et al. (2018), 5.5715, fitted with the old group CHCH2; refitted with CH + CH2',
}

OWN_NOT_APPLICABLE = {
    # Eq. (2.73) of Sanchez (2013), g_c = 0.09927761 R^2 Tc^2/(q^2 Pc) with Mathews Tc and Pc: 980214 with the
    # q of Fornari, 1028812 with that of Wolff; the g* of Fornari (+10 %) is closer than Wolff's (+17 %). Both
    # are GC-EOS parameterizations; in the GCA-EOS, NH3 only cross-associates (no self-association)
    '7664-41-7': 'NH3 attractive group parameters of Fornari (2007), Fluid Phase Equilib. 262, 187 (GC-EOS; '
                 'q 1.004, g* 1081000); the Wolff et al. (1992) pair (Tc 405.65 K, d_c 3.216) belongs to their own '
                 'GC-EOS parameters (q 0.980, g* 1207000)',
}

# Compounds of the sheet without formula or CAS ("EXTRA NUESTROS")
EXTRA = {'2-METHYLFURAN': ('C5H6O', '534-22-5'), '3-METHYLFURAN': ('C5H6O', '930-27-8'),
         '2,5-DIMETHYLFURAN': ('C6H8O', '625-86-5'), '2,3-DIMETHYLFURAN': ('C6H8O', '14920-89-9'),
         'HYDROXYMETHYLFURFURAL': ('C6H6O3', '67-47-0')}


def group_table(path):
    t = {}
    with open(path, encoding='latin-1') as fh:
        for k, line in enumerate(fh, 1):
            f = line.split()
            if f:
                t[k] = f
    return t


def ods_rows(path):
    T = '{urn:oasis:names:tc:opendocument:xmlns:table:1.0}'
    P = '{urn:oasis:names:tc:opendocument:xmlns:text:1.0}p'
    root = ET.fromstring(zipfile.ZipFile(path).read('content.xml'))
    rows = []
    for row in root.iter(T + 'table-row'):
        cells = []
        for c in row:
            r = int(c.get(T + 'number-columns-repeated', '1'))
            cells += [' / '.join(''.join(p.itertext()) for p in c.iter(P))] * min(r, 50)
        while cells and cells[-1] == '':
            cells.pop()
        if cells:
            rows.append(cells)
    hdr = rows[0]
    return [dict(zip(hdr[1:], r[1:] + [''] * (len(hdr) - len(r)))) for r in rows[1:]]


def read_critical():
    out = {}
    if not os.path.exists(CRIT):
        return out
    with open(CRIT, encoding='utf-8') as f:
        for r in csv.DictReader(line for line in f if not line.startswith('#')):
            key = r['CAS'].strip() or r['name'].strip().upper()
            out[key] = r
    return out


def compounds():
    import openpyxl
    wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
    mari = [r for r in wb['Base datos Mari'].iter_rows(min_row=2, values_only=True) if r[5]]
    hoja1 = {str(r[0]).strip().upper(): r for r in wb['Hoja1'].iter_rows(min_row=5, max_row=5000, values_only=True)
             if r[0] and num(r[2])}
    notes = {}
    for r in ods_rows(ODS):
        notes[r.get('name', '').strip().upper()] = r
    crit = read_critical()
    g10, g14 = group_table(FOR010), group_table(FOR014)
    out, skipped = [], []
    for r in mari:
        name = str(r[5]).strip()
        key = name.upper()
        cas = fix_cas(r[9])
        formula = r[8]
        if key in EXTRA:
            formula, cas = formula or EXTRA[key][0], cas or EXTRA[key][1]
        grp, txt1 = pairs(r, 11, 25)
        asg, txt2 = pairs(r, 25, len(r))
        if key in GROUP_FIX:
            grp, asg = GROUP_FIX[key].get('groups', grp), GROUP_FIX[key].get('assoc', asg)
        if g10[4][-1] == 'CH':   # also the configurations of GROUP_FIX, written with CHCH2
            # group 4 was CHCH2 (q of CHCH3 changed by the author, never published) and is CH again (2026-12-14):
            # CHCH2 = CH + CH2
            d = dict(grp)
            if 4 in d:
                d[2] = d.get(2, 0) + d[4]
                grp = list(d.items())
        # glycol groups gCH2OH, gCHOH, gCOH (26-28) -> common alcohol groups CH2OH, CHOH, COH (23-25) (author,
        # 2026-12-16): gCHxOH appear only in Gonzalez Prieto et al. (2017); all other work of the author on glycols,
        # glycerol and derivatives uses the common alcohol groups. The association groups are the same.
        d = {}
        for g, n in grp:
            g = GLYCOL_GROUP.get(g, g)
            d[g] = d.get(g, 0) + n
        grp = list(d.items())
        grp, asg = sorted(grp), sorted(asg)   # the reader of the group databases needs ascending ids
        nt = notes.get(key, {})
        note = ' / '.join(x for x in (nt.get('by', '') if nt.get('by', '') not in ('CAS', 'name') else '',
                                      nt.get('articles', '')) if x)
        why = None
        if not grp:
            why = 'no group configuration'
        elif txt1 or txt2:
            why = 'note among the groups: ' + (txt1 or txt2)
        elif nt.get('GCA_groups') == 'x':
            why = 'groups not valid (ODS: x) ' + nt.get('by', '')
        elif any(s in nt.get('by', '').lower() for s in EXCLUDE_NOTES):
            why = 'ODS note: ' + nt.get('by', '')
        elif any(g not in g10 for g, _ in grp) or any(g not in g14 for g, _ in asg):
            why = 'group id not in FOR010/FOR014'
        elif any(float(g10[g][2]) == 0 for g, _ in grp):   # unparameterized (T* = q = g* = 0, e.g. ACNH2)
            why = 'group without parameters in FOR010 (g* = 0)'
        elif any(g10[g][-1].startswith('(B)CCOO') for g, _ in grp):
            why = 'unpublished group (aromatic ester) ' + ' '.join(g10[g][-1] for g, _ in grp if g10[g][-1].startswith('(B)CCOO'))
        elif 'ACRYLATE' in key:
            why = 'acrylate: no group for the ester bonded to C=C'
        elif key in EXCLUDE_NAMES:
            why = EXCLUDE_NAMES[key]
        mw = molar_mass(str(formula or ''))
        if why is None and mw is None:
            why = 'formula not parsed: %s' % formula
        if why:
            skipped.append((cas, name, why))
            continue
        c = dict(CAS=cas, name=name, formula=formula, family=r[7] or '', MW=mw, notes=note,
                 groups=' '.join('%d:%d' % p for p in grp), assoc_groups=' '.join('%d:%d' % p for p in asg))
        h = hoja1.get(key)
        ck = crit.get(cas) or crit.get(key)
        status = []
        molecular = len(grp) == 1 and grp[0][1] == 1 and float(g10[grp[0][0]][1]) != 600
        inorganic_ref = ck is not None and ck['source'].startswith('Mathews')
        if molecular and not inorganic_ref:
            # organic molecular groups (CH4, MeOH, ...) and inorganics not in Mathews: T* of the group
            g = g10[grp[0][0]]
            c['Tc_K'], c['Tc_source'] = float(g[1]), 'GCA group parameter T* (FOR010.DAT, %s)' % g[-1]
        elif ck and ck.get('Tc_K'):
            c['Tc_K'], c['Tc_source'] = float(ck['Tc_K']), ck['source']
        elif h:
            c['Tc_K'], c['Tc_source'] = float(h[2]), 'GCA-EOS prediction'
        else:
            skipped.append((cas, name, 'no Tc source (experimental value pending)'))
            continue
        if nt.get('covered') == 'yes' and not (ck and ck.get('Tc_K')) and not molecular:
            status.append('Tc_article_pending')
        if cas in OWN_NOT_APPLICABLE:
            c['notes'] = OWN_NOT_APPLICABLE[cas] + ('. ' + note if note else '')
        elif nt.get('articles') and nt.get('covered') != 'yes':
            status.append('own_paper_pending')
        if ck and ck.get('Pc_MPa'):
            c['Pc_atm'], c['Pc_source'] = float(ck['Pc_MPa']) / 0.101325, ck['source']
        elif h and num(h[3]):
            c['Pc_atm'], c['Pc_source'] = h[3] / 101325.0, 'GCA-EOS prediction'
        dc0 = r[4] if num(r[4]) and r[4] > 0 else (h[10] if h and num(h[10]) and h[10] > 0 else 0)
        if 'Pc_atm' not in c:
            if dc0 <= 0:
                skipped.append((cas, name, 'no Pc and no d_c'))
                continue
            c['Pc_atm'], c['Pc_source'] = 7.337449944 * c['Tc_K'] / dc0 ** 3, 'estimated from Tc and d_c'
        c['dc0'] = dc0
        c['Tc_sheet'], c['dc_sheet'] = r[1], (r[4] if num(r[4]) else 0)
        if num(r[2]) and r[2] > 0:
            c['NBP'], c['PNBP'] = r[2], (r[3] if num(r[3]) else 1)
            c['dc_source'] = 'fitted to the normal boiling point (DIPPR 801 as fitting datum) with this Tc'
            if 'groups' in GROUP_FIX.get(key, {}):
                # the d_c of the sheet belongs to the old groups (from it the saturation point may not exist):
                # the fit starts from the d_c estimated from Tc and Pc
                c['dc0'] = 0
        else:
            if dc0 <= 0:
                skipped.append((cas, name, 'no NBP and no d_c'))
                continue
            c['dc_source'] = 'Base datos Mari (GCA parameter)'
        c['status'] = ' '.join(status)
        out.append(c)
    out += extra_compounds(set(c['CAS'] for c in out if c['CAS']))
    return out, skipped


def extra_compounds(have):
    """compounds of extra_compounds.csv (not in the sheet), with their own data and sources"""
    out = []
    if not os.path.exists(EXTRA_CSV):
        return out
    with open(EXTRA_CSV, encoding='utf-8') as f:
        for r in csv.DictReader(line for line in f if not line.startswith('#')):
            if r['CAS'] in have:
                print('extra_compounds.csv: %s is already in the sheet (ignored)' % r['name'])
                continue
            c = dict(CAS=r['CAS'], name=r['name'], formula=r['formula'], family=r['family'],
                     MW=molar_mass(r['formula']), notes=r['notes'], groups=r['groups'],
                     assoc_groups=r['assoc_groups'], status='', Tc_sheet=None, dc_sheet=0)
            c['Tc_K'], c['Tc_source'] = float(r['Tc_K']), r['source']
            c['dc0'], c['dc_source'] = float(r['dc']), r['source']
            if r['Pc_atm']:
                c['Pc_atm'], c['Pc_source'] = float(r['Pc_atm']), r['source']
            else:
                c['Pc_atm'], c['Pc_source'] = 7.337449944 * c['Tc_K'] / c['dc0'] ** 3, 'estimated from Tc and d_c'
            if r['Tc_crit_K']:
                c['Tc_crit_K'], c['Pc_crit_atm'], c['crit_source'] = r['Tc_crit_K'], r['Pc_crit_atm'], r['crit_source']
            if r['c_Peneloux']:
                c['c_Peneloux'] = r['c_Peneloux']
            out.append(c)
    return out


def check():
    """Private: d_c fitted to the NBP with the Tc of the sheet, for the compounds that have a d_c in the
    sheet (to tell a published pair from a d_c fitted to the NBP)."""
    os.makedirs(BUILD, exist_ok=True)
    comps, _ = compounds()
    with open(os.path.join(BUILD, 'fit_check.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['name', 'MW', 'Tc_K', 'Pc_atm', 'omega', 'dc', 'Tsat_K', 'Psat_atm', 'groups', 'assoc_groups'])
        for c in comps:
            if c['dc_sheet'] > 0 and 'NBP' in c and num(c['Tc_sheet']):
                w.writerow([c['name'], c['MW'], repr(float(c['Tc_sheet'])), repr(c['Pc_atm']), 0, c['dc_sheet'],
                            c['NBP'], c['PNBP'], c['groups'], c['assoc_groups']])


def apply_published(comps):
    """A d_c of the sheet that is not the one fitted to the NBP (with the Tc of the sheet) is a published
    (Tc, d_c) pair, fitted to a vapor-pressure curve, if it still reproduces the NBP within PAIR_TOL with
    the current group parameters: it is kept as it is. If not, it belongs to an older parameterization
    (e.g. water 2.7944: Psat(NBP) = 2.8 atm) and d_c is fitted to the NBP like the rest."""
    fitted = {}
    for line in open(os.path.join(BUILD, 'fit_check.tsv'), encoding='utf-8'):
        f = line.rstrip('\n').split('\t')
        if f[1] == '0':
            fitted[f[0].upper()] = (float(f[2]), float(f[5]))
    for c in comps:
        f = fitted.get(c['name'].upper())
        if f is None or abs(f[0] - c['dc_sheet']) <= 2e-4 * c['dc_sheet']:
            continue
        if c['CAS'] in NOT_A_PAIR:
            c['notes'] = NOT_A_PAIR[c['CAS']] + ('. ' + c['notes'] if c['notes'] else '')
            continue
        dev = f[1]
        if abs(dev) <= PAIR_TOL:
            c['Tc_K'], c['Tc_source'] = float(c['Tc_sheet']), 'published GCA parameterization (reference pending)'
            c['dc0'], c['dc_source'] = c['dc_sheet'], ('published GCA parameterization (reference pending); '
                                                        'Psat(NBP) %+.1f %%' % (100 * dev))
            c.pop('NBP', None)
            c['status'] = 'published_pair_pending'
        else:
            c['notes'] = ('d_c of the sheet (%s, Tc %s) does not reproduce the NBP with the current groups '
                          '(Psat %+.0f %%): refitted. ' % (c['dc_sheet'], c['Tc_sheet'], 100 * dev)) + c['notes']


PAIR_TOL = 0.05

# d_c of the sheet that reproduces the NBP but is not kept as a pair (author's decision): the Tc of the pair
# is not a measured one, so Tc comes from the articles and d_c is fitted to the NBP like the rest
NOT_A_PAIR = {
    '109-86-4': 'sheet pair 564.0 K / 4.3524 not used: 564 K is the DIPPR value, an estimate (Univ. Wisconsin '
                'Coll. Eng. Exp. Stn. Rep. 3, 1955); Tc measured by Wilson et al. (1991), recommended by '
                'Kudchadker et al. (2001); traditional alcohol group CH2OH, like the other alkoxyalcohols',
}

OWN = os.path.join(PP, 'own_pairs.csv')


def apply_own(comps):
    """(Tc, d_c) pairs of the author's publications (own_pairs.csv): they replace everything else."""
    if not os.path.exists(OWN):
        return
    own = {}
    with open(OWN, encoding='utf-8') as f:
        for r in csv.DictReader(line for line in f if not line.startswith('#')):
            own[r['CAS'].strip() or r['name'].strip().upper()] = r
    for c in comps:
        r = own.get(c['CAS']) or own.get(c['name'].upper())
        if r is None:
            continue
        c['Tc_K'], c['Tc_source'] = float(r['Tc_K']), r['source']
        c['status'] = ''
        if c['CAS'] in OWN_REFIT and 'NBP' in c:   # published Tc, d_c fitted to the NBP (from the published one)
            c['dc0'] = float(r['dc'])
            c['dc_source'] = 'fitted to the normal boiling point (DIPPR 801 as fitting datum) with this Tc'
            c['notes'] = OWN_REFIT[c['CAS']] + ('. ' + c['notes'] if c['notes'] else '')
            continue
        c['dc0'], c['dc_source'] = float(r['dc']), r['source']
        c['notes'] = re.sub(r"^d_c of the sheet \([^)]*\) does not reproduce the NBP[^:]*: refitted\. ", '', c['notes'])
        c.pop('NBP', None)


def prepare():
    os.makedirs(BUILD, exist_ok=True)
    comps, skipped = compounds()
    apply_published(comps)
    apply_own(comps)
    keys = set()
    with open(os.path.join(BUILD, 'fit_db.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['CAS', 'name', 'MW', 'Tc_K', 'Pc_atm', 'omega', 'dc', 'Tsat_K', 'Psat_atm', 'groups', 'assoc_groups',
                    'Tc_crit_K', 'Pc_crit_atm'])
        for c in comps:
            k = c['CAS'] or c['name']
            if k in keys:   # duplicated CAS (ortho/para hydrogen): keep the first
                c['CAS'] = ''
            keys.add(k)
            w.writerow([c['CAS'], c['name'], c['MW'], repr(c['Tc_K']), repr(c['Pc_atm']), 0, c['dc0'],
                        c.get('NBP', ''), c.get('PNBP', ''), c['groups'], c['assoc_groups'],
                        c.get('Tc_crit_K', ''), c.get('Pc_crit_atm', '')])
    with open(os.path.join(BUILD, 'skipped.tsv'), 'w', encoding='utf-8') as f:
        for s in skipped:
            f.write('\t'.join(s) + '\n')
    print('compounds: %d, left out: %d (pure-properties/build/skipped.tsv)' % (len(comps), len(skipped)))
    # second saturation point (300 K) for the compounds of low vapor pressure (dc_two_point.py)
    tab = dc_two_point.tables()
    n = {}
    with open(os.path.join(BUILD, 'fit_db300.csv'), 'w', newline='', encoding='utf-8') as f, \
            open(os.path.join(BUILD, 'route300.tsv'), 'w', encoding='utf-8') as fr:
        w = csv.writer(f)
        w.writerow(['CAS', 'name', 'MW', 'Tc_K', 'Pc_atm', 'omega', 'dc', 'Tsat_K', 'Psat_atm', 'groups', 'assoc_groups'])
        for c in comps:
            if 'NBP' not in c or 0.5 * c['Tc_K'] <= dc_two_point.T_LOW:
                continue
            p, route, note = dc_two_point.p_low(c['CAS'], tab)
            n[route] = n.get(route, 0) + 1
            fr.write('%s\t%s\t%s\t%s\n' % (c['name'], route, '' if p is None else repr(p), note))
            if p is not None:
                w.writerow([c['CAS'], c['name'], c['MW'], repr(c['Tc_K']), repr(c['Pc_atm']), 0, c['dc0'],
                            dc_two_point.T_LOW, repr(p), c['groups'], c['assoc_groups']])
    print('0.5 Tc > 300 K: ' + ', '.join('%s %d' % x for x in sorted(n.items())) + ' (route300.tsv)')


def pair():
    """(d_c, T_c) from the fits at the NBP (fit_out.tsv) and at 300 K (fit_out300.tsv); writes pair.tsv and, to check
    the pairs with fit_dc, fit_pair.csv (saturation point: the NBP) and fit_pair300.csv (300 K): fit_dc reports the
    deviation of the pair's Psat at each point (it refits d_c there, but that is not used)"""
    comps, _ = compounds()
    apply_published(comps)
    apply_own(comps)
    fit, fit300, route = read_build('fit_out.tsv'), read_build('fit_out300.tsv'), read_build('route300.tsv')
    n = {}
    header = ['CAS', 'name', 'MW', 'Tc_K', 'Pc_atm', 'omega', 'dc', 'Tsat_K', 'Psat_atm', 'groups', 'assoc_groups',
              'Tc_crit_K', 'Pc_crit_atm']
    with open(os.path.join(BUILD, 'fit_pair.csv'), 'w', newline='', encoding='utf-8') as f1,             open(os.path.join(BUILD, 'fit_pair300.csv'), 'w', newline='', encoding='utf-8') as f2,             open(os.path.join(BUILD, 'pair.tsv'), 'w', encoding='utf-8') as fp:
        w1, w2 = csv.writer(f1), csv.writer(f2)
        w1.writerow(header)
        w2.writerow(header)
        for c in comps:
            key = c['name'].upper()
            a, b = fit.get(key), fit300.get(key)
            if not (a and b and a[1] == '0' and b[1] == '0'):
                continue
            Tc0 = c['Tc_K']
            d_nbp = dc_two_point.d_of_T(float(a[2]), Tc0, c['NBP'])
            d_low = dc_two_point.d_of_T(float(b[2]), Tc0, dc_two_point.T_LOW)
            s = dc_two_point.solve_pair(d_low, d_nbp, c['NBP'], Tc0)
            kind = s[2] if s else 'none'
            n[kind] = n.get(kind, 0) + 1
            fp.write('%s\t%s\t%s\t%s\t%.6g\t%.6g\t%.5f\n' % (c['name'], kind, repr(s[0]) if s else '',
                                                          repr(s[1]) if s else '', d_low, d_nbp, d_low / d_nbp))
            if s:
                row = [c['CAS'], c['name'], c['MW'], repr(s[0]), repr(c['Pc_atm']), 0, repr(s[1]), c['NBP'], c['PNBP'],
                       c['groups'], c['assoc_groups'], repr(Tc0), repr(c['Pc_atm'])]
                w1.writerow(row)
                row[7], row[8] = dc_two_point.T_LOW, route[key][2]
                w2.writerow(row)
    print('pairs (d_c, T_c) from 300 K and the NBP: ' + ', '.join('%s %d' % x for x in sorted(n.items())) +
          ' (pair.tsv; ratio d(300 K)/d(NBP) accepted up to %.2f)' % dc_two_point.RATIO_MAX)


def read_build(name):
    """{name in capitals: fields} of a tab-separated file of BUILD whose first field is the name ({} if missing)"""
    out = {}
    path = os.path.join(BUILD, name)
    if os.path.exists(path):
        for line in open(path, encoding='utf-8'):
            f = line.rstrip('\n').split('\t')
            out[f[0].upper()] = f
    return out


def apply_pairs(comps):
    """the pairs of pair() (checked by fit_dc in fit_pair_out.tsv and fit_pair300_out.tsv) replace the d_c fitted to
    the NBP; Tc_K becomes the reference of d(T) and the critical point goes to Tc_crit_K, Pc_crit_atm. Returns
    {name: fit_dc line} with the omega of the pair."""
    route, pairs = read_build('route300.tsv'), read_build('pair.tsv')
    chk, chk300 = read_build('fit_pair_out.tsv'), read_build('fit_pair300_out.tsv')
    nbp = read_build('fit_out.tsv')
    out, review = {}, []
    for c in comps:
        key = c['name'].upper()
        r = route.get(key)
        if r is None:
            continue
        p, k, k3 = pairs.get(key), chk.get(key), chk300.get(key)
        # review table (dc_review.tsv): every compound with 0.5 Tc > 300 K, with what was done to it
        row = {'name': c['name'], 'CAS': c['CAS'], 'route': r[1], 'Tc_K': c['Tc_K'],
               'dc_NBP': nbp[key][2].strip() if key in nbp else ''}
        if p:
            row.update(result=p[1], ratio=p[6])
            if p[1] in ('exact', 'closest'):
                row.update(Tc_pair=p[2], dc_pair=p[3])
        else:
            row['result'] = r[1] if r[1] in ('nbp', 'pending') else 'fit300 failed'
        if k and k3 and k[1] == '0' and k3[1] == '0':
            row.update(dev300='%+.2f' % (100 * float(k3[5])), devNBP='%+.2f' % (100 * float(k[5])))
        review.append(row)
        ok = p and p[1] in ('exact', 'closest') and k and k3 and k[1] == '0' and k3[1] == '0'
        if ok and p[1] == 'exact':
            ok = abs(float(k[5])) < 1e-6 and abs(float(k3[5])) < 1e-6
        if ok:
            c['Tc_crit_K'], c['Pc_crit_atm'], c['crit_source'] = repr(c['Tc_K']), '%.6g' % c['Pc_atm'],                 'critical point (Tc: %s; Pc: %s)' % (c['Tc_source'], c.get('Pc_source', ''))
            c['Tc_K'], c['dc0'] = float(p[2]), float(p[3])
            txt = 'pair (d_c, T_c) of d(T) fitted to the vapor pressure at 300 K and at the NBP (DIPPR 801 as fitting data)'
            if p[1] == 'closest':
                txt += ('; d(300 K)/d(NBP) = %s is beyond the form of d(T): closest pair, Psat %+.1f %% at 300 K and '
                        '%+.1f %% at the NBP' % (p[6], 100 * float(k3[5]), 100 * float(k[5])))
            c['Tc_source'] = c['dc_source'] = txt + r[3]
            out[key] = k
        else:
            if r[1] in ('nbp', 'pending'):
                why = r[3]
            elif p and p[1] == 'none':
                why = 'd(300 K)/d(NBP) = %s cannot be reproduced by d(T): d_c fitted to the NBP only' % p[6]
            else:
                why = 'the fit at 300 K failed: d_c fitted to the NBP only'
            c['notes'] = ('0.5 Tc > 300 K: ' + why + ('. ' + c['notes'] if c['notes'] else '')).strip()
            review[-1]['result'] += ' (rejected: d_c fitted to the NBP)' if review[-1]['result'] in ('exact', 'closest') else ''
            review[-1]['note'] = why
    cols = ['name', 'CAS', 'route', 'result', 'ratio', 'Tc_K', 'Tc_pair', 'dc_NBP', 'dc_pair', 'dev300', 'devNBP', 'note']
    order = {'exact': 0, 'closest': 1}
    path = os.path.join(BUILD, 'dc_review.tsv')
    try:
        open(path, 'a').close()
    except PermissionError:   # open in a spreadsheet (Windows locks it): written next to it
        path = os.path.join(BUILD, 'dc_review_new.tsv')
        print('dc_review.tsv is locked (open in another program?): review table written to ' + path)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        f.write('# 0.5 Tc > 300 K: pair (d_c, T_c) from Psat at 300 K and at the NBP (tools/build_compounds.py merge).\n'
                '# result: exact / closest (pair used) / none (ratio d(300 K)/d(NBP) beyond 1.05 or below 1: d_c fitted '
                'to the NBP) / nbp (no DIPPR equation) / pending (solid at 300 K, no sublimation data) / fit300 failed.\n'
                '# dev300, devNBP: Psat of the model with the pair, % from DIPPR. Tc_K: Tc of the database (critical).\n')
        f.write('\t'.join(cols) + '\n')
        for row in sorted(review, key=lambda x: (order.get(x['result'], 2), x['result'], x['name'])):
            f.write('\t'.join(str(row.get(k, '')) for k in cols) + '\n')
    return out


def merge():
    comps, _ = compounds()
    apply_published(comps)
    apply_own(comps)
    fit = {}
    for line in open(os.path.join(BUILD, 'fit_out.tsv'), encoding='utf-8'):
        f = line.rstrip('\n').split('\t')
        fit[f[0].upper()] = f
    for key, k in apply_pairs(comps).items():
        k = list(k)
        fit[key] = k
    npair = sum(1 for c in comps if 'pair (d_c, T_c)' in c.get('dc_source', ''))
    pd = pd_table()
    burcat = burcat_table()
    cg = cg_to_pd.read_cg(os.path.join(PP, 'constantinou_gani_cp.csv'))
    kmiss = missing_interactions()
    kext = extrapolated_interactions()
    ncp = {}
    n = nfail = nmiss = next_ = 0
    with open(os.path.join(PP, 'compounds.csv'), 'w', newline='', encoding='utf-8') as fo:
        fo.write('# GCA-EOS compound database (format: src/gca_database.f90). Built by tools/build_compounds.py.\n')
        fo.write('# Tc_K is the Tc of d(T) (pair with dc); sources per value. No DIPPR data is included.\n')
        w = csv.DictWriter(fo, PUBLIC_COLUMNS, extrasaction='ignore')
        w.writeheader()
        for c in comps:
            f = fit.get(c['name'].upper())
            if f is None or f[1] != '0':
                nfail += 1
                print('fit failed:', c['name'], f[1] if f else 'missing')
                continue
            c['dc'] = '%.10g' % (c['dc0'] if 'pair (d_c, T_c)' in c.get('dc_source', '') else float(f[2]))
            c['omega'], c['omega_source'] = '%.6f' % float(f[3]), 'GCA-EOS (Psat at 0.7 Tc and this Pc)'
            if c.get('Tc_crit_K') and c.get('Pc_crit_atm'):
                c['omega_source'] = 'GCA-EOS (Psat at 0.7 Tc_crit and Pc_crit)'
            elif c.get('Tc_crit_K'):
                c['omega'], c['omega_source'] = '0', 'not computed (Tc_K is only the reference of d(T)); 0 as in the input files'
            c['Tc_K'] = repr(c['Tc_K'])
            c['Pc_atm'] = '%.6g' % c['Pc_atm']
            miss = kmiss(c['groups'])
            if miss:   # the reader uses k* = 1, k' = 0, alpha = 0 (and says so in its output file)
                txt = ('no interaction parameters in FOR011-FOR013 for groups ' + ', '.join('%d-%d' % x for x in miss) +
                       " (k* = 1, k' = 0, alpha = 0 used)")
                c['notes'] = txt + ('. ' + c['notes'] if c['notes'] else '')
                nmiss += 1
            ext = kext(c['groups'])
            if ext:
                txt = 'extrapolated interaction parameters (GCA-EoS.ods) for groups ' + ', '.join('%d-%d' % x for x in ext)
                c['notes'] = txt + ('. ' + c['notes'] if c['notes'] else '')
                next_ += 1
            p, src = cp_choice(c, pd, burcat, cg)
            if p:
                for k in 'ABCDEFG':
                    c['PD_' + k] = p[k]
                c['Cp_source'] = src
                ncp[src.split(' (')[0].split(';')[0]] = ncp.get(src.split(' (')[0].split(';')[0], 0) + 1
            w.writerow(c)
            n += 1
    print('compounds.csv: %d compounds, %d fits failed; pairs (d_c, T_c) from 300 K and the NBP: %d' % (n, nfail, npair))
    print('ideal-gas Cp: ' + ', '.join('%s %d' % x for x in sorted(ncp.items())) + ', none %d' % (n - sum(ncp.values())))
    print('compounds with group pairs without interaction parameters: %d (noted)' % nmiss)
    print('compounds with extrapolated interaction parameters: %d (noted)' % next_)


def extrapolated_interactions():
    """function groups -> list of the pairs of attractive groups (i < j) marked as extrapolated in the spreadsheet
    (data/extrapolated_pairs.tsv, written by tools/ods_to_for.py)"""
    path = os.path.join(ROOT, 'data', 'extrapolated_pairs.tsv')
    ext = set()
    if os.path.exists(path):
        for line in open(path, encoding='latin-1').read().splitlines()[1:]:
            f = line.split('\t')
            ext.add((int(f[0]), int(f[1])))
    no_area = {g for g, r in group_table(FOR010).items() if float(r[0]) == 0}
    def f(groups):
        g = sorted(int(t.split(':')[0]) for t in groups.split() if int(t.split(':')[0]) not in no_area)
        return [(i, j) for a, i in enumerate(g) for j in g[a + 1:] if (i, j) in ext]
    return f


def missing_interactions():
    """function groups -> list of the pairs of attractive groups (i < j) without k* in FOR011.DAT (88.888)"""
    num = re.compile(r'-?\d+\.\d+')
    k = [float(m.group()) for m in num.finditer(open(os.path.join(ROOT, 'data', 'FOR011.DAT'), encoding='latin-1').read())]
    N = round((-1 + (1 + 8 * len(k)) ** 0.5) / 2)    # upper triangle by rows, with the diagonal
    no_area = {g for g, r in group_table(FOR010).items() if float(r[0]) == 0}   # q = 0 (C): interactions do not enter
    start = [0] * (N + 1)
    for i in range(1, N):
        start[i + 1] = start[i] + N - i + 1
    def f(groups):
        g = sorted(int(t.split(':')[0]) for t in groups.split() if int(t.split(':')[0]) not in no_area)
        return [(i, j) for a, i in enumerate(g) for j in g[a + 1:] if abs(k[start[i] + j - i] - 88.888) < 1e-6]
    return f


def burcat_table():
    """Passut-Danner coefficients fitted to the Burcat database (tools/burcat_to_pd.py), by CAS"""
    path = os.path.join(PP, 'ideal_gas_burcat.csv')
    if not os.path.exists(path):
        print('warning: %s not found (tools/burcat_to_pd.py)' % path)
        return {}
    with open(path, encoding='utf-8') as f:
        return {r['CAS']: r for r in csv.DictReader(line for line in f if not line.startswith('#'))}


def reference_table():
    """Passut-Danner coefficients fitted to the ideal-gas Cp of reference equations of state, by CAS"""
    path = os.path.join(PP, 'ideal_gas_reference.csv')
    if not os.path.exists(path):
        return {}
    with open(path, encoding='utf-8') as f:
        return {r['CAS']: r for r in csv.DictReader(line for line in f if not line.startswith('#'))}


def cp_choice(c, pd, burcat, cg):
    """Ideal-gas Cp of a compound (Passut-Danner coefficients and source), by priority: (1) Passut and Danner
    (1972); (2) Burcat database, species compiled from experimental data; (3) Constantinou-Gani from the GCA
    groups (tools/cg_to_pd.py); (4) Burcat, species from quantum-chemical calculations (several percent low
    for flexible molecules: only if there are no Constantinou-Gani groups). (None, '') if none."""
    p = pd.get(c['CAS']) or pd.get(c['name'].upper())
    if p:
        return p, 'Passut and Danner (1972)'
    r = reference_table().get(c['CAS'])
    if r:
        return r, 'reference equation of state, fitted (tools/refeq_to_pd.py): %s' % r['source']
    b = burcat.get(c['CAS'])
    if b and b['method'] == 'data':
        return b, 'Burcat database (Goos, Burcat, Ruscic), fitted: %s' % b['burcat_ref']
    g = cg_to_pd.assign(c['groups'], c['formula'], cg[0])
    if g:
        coef = cg_to_pd.to_pd(*cg_to_pd.cp_coef(g[0], g[1], *cg), float(c['MW']))
        return ({k: '%.10g' % x for k, x in zip('ABCDEFG', coef)},
                'Constantinou-Gani (1994) from the GCA groups (Cp parameters of Poling et al. 2001)')
    if b:
        return b, 'Burcat database (Goos, Burcat, Ruscic), fitted; quantum-chemical: %s' % b['burcat_ref']
    return None, ''


def pd_table():
    """Passut-Danner coefficients by CAS or name, in the units of the input files (C..F as printed)."""
    path = os.path.join(PP, 'passut_danner_1972.csv')
    cols = [('A', 'A', 1), ('B', 'B', 1), ('C', 'C(10^3)', 1e-3), ('D', 'D(10^6)', 1e-6),
            ('E', 'E(10^10)', 1e-10), ('F', 'F(10^14)', 1e-14), ('G', 'G', 1)]
    out = {}
    with open(path, encoding='utf-8-sig') as f:
        rd = csv.DictReader((line for line in f if not line.startswith('#')), delimiter='\t')
        for r in rd:
            vals = {k: '%.10g' % (float(r[c]) * s) for k, c, s in cols}
            nm = r['Compound'].strip().upper()
            out[PD_ALIAS.get(nm, nm)] = vals
    return out


# Names of the Passut-Danner table that differ from those of the database
PD_ALIAS = {'2-METHYLPROPANE': 'ISOBUTANE', '2-METHYLBUTANE': 'ISOPENTANE', '2,2-DIMETHYLPROPANE': 'NEOPENTANE',
            'ETHENE': 'ETHYLENE', 'PROPENE': 'PROPYLENE', '2-METHYLPROPENE': 'ISOBUTENE', 'PROPYNE': 'METHYLACETYLENE',
            '1-BUTYNE': 'ETHYLACETYLENE', 'METHYLBENZENE': 'TOLUENE', '1,2-DIMETHYLBENZENE': 'O-XYLENE',
            '1,3-DIMETHYLBENZENE': 'M-XYLENE', '1,4-DIMETHYLBENZENE': 'P-XYLENE', 'ISOPROPYLBENZENE': 'CUMENE',
            '1-METHYL-2-ETHYLBENZENE': 'O-ETHYLTOLUENE', '1-METHYL-3-ETHYLBENZENE': 'M-ETHYLTOLUENE',
            '1-METHYL-4-ETHYLBENZENE': 'P-ETHYLTOLUENE', '1,3,5-TRIMETHYLBENZENE': 'MESITYLENE'}


if __name__ == '__main__':
    {'check': check, 'prepare': prepare, 'pair': pair, 'merge': merge}[sys.argv[1]]()
