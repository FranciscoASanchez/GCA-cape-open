# Recommended critical constants from the "Vapor-Liquid Critical Properties of Elements and Compounds"
# reviews. Two sources in each review: (1) the compound sections ("NAME (alias): ...; CASRN nnn") with a
# line "recommended values Tc [unc] pc [unc] ..."; (2) Table 1 (recommended values by name), mapped to
# the CAS numbers with the names of the section headers. pc in MPa.
# Module used by make_critical.py; the texts of two extractors are parsed and the first accepted parse wins.
import re, sys, os

REVIEWS = [  # (file, year, citation), newest first
    ('2015 - Ambrose et al.', 2015, 'Ambrose et al. (2015), J. Chem. Eng. Data 60, doi:10.1021/acs.jced.5b00571 (part 12)'),
    ('2009 - Ambrose, Tsonopoulos, Nikitin', 2009, 'Ambrose, Tsonopoulos, Nikitin (2009), J. Chem. Eng. Data 54, 669 (part 11)'),
    ('2007 - Marsh et al. - Vapor-liquid', 2007, 'Marsh et al. (2007), J. Chem. Eng. Data 52, 1509 (part 10)'),
    ('2006 - Marsh et al. - Vapor', 2006, 'Marsh et al. (2006), J. Chem. Eng. Data 51, 305 (part 9)'),
    ('2001 - Tsonopoulos, Ambrose', 2001, 'Tsonopoulos, Ambrose (2001), J. Chem. Eng. Data 46, 480 (part 8)'),
    ('2001 - Kudchadker', 2001, 'Kudchadker, Ambrose, Tsonopoulos (2001), J. Chem. Eng. Data 46, 457 (part 7)'),
    ('1996 - Tsonopoulos, Ambrose', 1996, 'Tsonopoulos, Ambrose (1996), J. Chem. Eng. Data 41, 645 (part 6)'),
    ('1996 - Daubert', 1996, 'Daubert (1996), J. Chem. Eng. Data 41, 365 (part 5)'),
    ('1995 - Gude, Teja', 1995, 'Gude, Teja (1995), J. Chem. Eng. Data 40, 1025 (part 4)'),
    ('1995 - Ambrose, Tsonopoulos', 1995, 'Ambrose, Tsonopoulos (1995), J. Chem. Eng. Data 40, 531 (part 2)'),
]
# Names of Table 1 whose CAS number the section headers do not give (misprints in the article, headers
# mixed by the two-column layout, names that differ from the header)
MANUAL = {
    '2015 - Ambrose et al.': {'(1,1-dimethylethyl)benzene': '98-06-6',          # header prints CASRN 98-06-06
                'heptybenzene': '1078-71-3',                       # misprint in Table 1
                'bis(2-ethylhexyl)-1,2-benzenedicarboxylate': '117-81-7',
                '(Z)-9-methyl 2-octadecenoate': '112-62-9'},      # methyl oleate
    '2009 - Ambrose, Tsonopoulos, Nikitin': {'2-aminoethanol': '141-43-5', '2-(2-aminoethoxy)-ethanol': '929-06-6',
                '2,2′-imino-bis-ethanol': '111-42-2', '2-[(2-aminoethyl)amino]ethanol': '111-41-1',
                'N-methyldiethanolamine': '105-59-9', '2,2′,2′′-nitrilo-tris-ethanol': '102-71-6'},
    '2001 - Kudchadker': {'1,1-dimethylpropyl ethyl ether': '919-94-8'},
}
cas_re = re.compile(r'CASRN\s*\)?\s*(\d{2,7})\s*-\s*(\d\d)\s*-\s*(\d)')
row_re = re.compile(r'^(.+?)\s+(\d{1,3}\.\d{2,5})\s+(\d.*)$')


def cas_ok(c):
    d = c.replace('-', '')
    return sum((i + 1) * int(x) for i, x in enumerate(reversed(d[:-1]))) % 10 == int(d[-1])


def norm(n):
    n = n.lower().replace('(()-', '').replace('(±)-', '').replace('(()', '')
    return re.sub(r'[^a-z0-9,()-]', '', n)


def parse_rec(s):
    """Tc, dTc, pc, dpc from the text after 'recommended values'. Uncertainty markers vary with the
    typesetting and the OCR: ±, (, ((, i, f, ?C, xk, &. A long word means the line is mixed with other
    text: None. A second value below 0.6 is the critical density (no pc given)."""
    s = re.sub(r'(\d)\(', r'\1 ( ', s.replace('±', ' ± '))
    toks = []
    for t in re.findall(r'[A-Za-z]{3,}|\d+(?:\.\d+)?|\S', s):
        if re.fullmatch(r'\d+(?:\.\d+)?', t):
            toks.append(float(t))
        elif re.fullmatch(r'[A-Za-z]{3,}', t) and t != 'xk':
            return None
        elif toks and toks[-1] != '±':
            toks.append('±')
    vals = []
    i = 0
    while i < len(toks) and len(vals) < 3:
        if toks[i] == '±':
            i += 1
            continue
        v, u = toks[i], None
        if i + 2 < len(toks) and toks[i + 1] == '±' and toks[i + 2] != '±':
            u = toks[i + 2]; i += 3
        else:
            i += 1
        vals.append((v, u))
    if not vals:
        return None
    Tc = vals[0]
    pc = vals[1] if len(vals) > 1 and vals[1][0] >= 0.45 else (None, None)
    return Tc[0], Tc[1], pc[0], pc[1]


def parse_sections(lines):
    res, rej = {}, []
    cur = name = None
    for ln in lines:
        m = cas_re.search(ln)
        if m:
            c = '-'.join(m.groups())
            cur = c if cas_ok(c) else None
            name = ln[:ln.find(':')] if ':' in ln else ln[:40]
            continue
        if cur and 'recommended value' in ln.lower():
            t = ln[ln.lower().find('recommended value'):]
            t = t[t.find(' ', 15):]
            r = parse_rec(t)
            if r is None or not r[0] or r[0] < 20:
                rej.append((cur, ln.strip()))
            elif cur not in res:
                res[cur] = (name.strip(),) + r + (ln.strip(),)
            cur = None
    return res, rej


def header_names(lines):
    """normalized name (and the alias in parentheses) -> CAS, from the section headers"""
    m = {}
    for ln in lines:
        c = cas_re.search(ln)
        if not c or ':' not in ln:
            continue
        cas = '-'.join(c.groups())
        if not cas_ok(cas):
            continue
        head = ln[:ln.find(':')].strip()
        names = [head]
        k = head.rfind('(')
        if head.endswith(')') and k > 0:
            names += [head[:k], head[k + 1:-1]]
        for n in names:
            m.setdefault(norm(n), cas)
    return m


def parse_table1(lines, names):
    """rows 'name M Tc (u) pc (u) ...' of Table 1, from its heading up to Table 2 or the first section"""
    res = {}
    on = False
    for ln in lines:
        if ln.startswith('Table 1'):
            on = True
            continue
        if ln.startswith('Table 2') or cas_re.search(ln):
            on = False
            continue
        if not on:
            continue
        m = row_re.match(ln.strip())
        if not m or re.search(r'[A-Za-z]', m.group(3)):
            continue
        v = [float(x.strip('()')) for x in re.findall(r'\(?\d+(?:\.\d+)?\)?', m.group(3))]
        Tc = v[0]
        dTc = v[1] if len(v) > 1 else None
        pc = v[2] if len(v) > 2 and 0.45 <= v[2] < 30 else None
        dpc = v[3] if pc and len(v) > 3 else None
        cas = names.get(norm(m.group(1)))
        if cas and Tc > 20:
            res.setdefault(cas, (m.group(1), Tc, dTc, pc, dpc, 'Table 1: ' + ln.strip()))
    return res


def parse_reviews(texts_of):
    """texts_of(prefix) -> list of texts (lists of lines) of that review, one per extractor.
    Returns {CAS: (name, Tc, dTc, pc, dpc, line, citation)}, newest review first, and the rejected lines."""
    out, rejected_all = {}, []
    for fn, year, cite in REVIEWS:
        texts = texts_of(fn)
        got, rejected, names = {}, {}, {}
        for lines in texts:
            res, rej = parse_sections(lines)
            for c, v in res.items():
                got.setdefault(c, v)
            for c, ln in rej:
                rejected.setdefault(c, ln)
            for k, v in header_names(lines).items():
                names.setdefault(k, v)
        for k, v in MANUAL.get(fn, {}).items():
            names[norm(k)] = v
        for lines in texts:
            for c, v in parse_table1(lines, names).items():
                got.setdefault(c, v)
        for c, v in got.items():
            if c not in out:
                out[c] = v + (cite,)
        rejected_all += [(fn, c, ln) for c, ln in rejected.items() if c not in got]
    return out, rejected_all
