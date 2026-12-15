"""Group databases of the GCA-EOS (FOR010.DAT ... FOR015.DAT) from the author's spreadsheet GCA-EoS.ods.

Usage (from the project root):
    python tools/ods_to_for.py GCA-EoS.ods outdir

Replaces copying the sheets by hand and the program impresion2 (Dropbox/Fortran): reads the cached values of
the spreadsheet (never writes it) and writes, with the formats of the current files:
  - sheet "g" (q, T*, g*, g', g'', No., group)                     -> FOR010.DAT
  - sheet "list attractive parameters" (i, j, k*, k', a_ij, a_ji)   -> FOR011.DAT (k*), FOR012.DAT (k') by rows
    of the upper triangle with the diagonal (k* = 1, k' = 0), FOR013.DAT (alpha, full matrix, diagonal 0),
    10 values per line, as impresion2
  - column J of that sheet (comments): pairs marked "Extrapolated"/"Extrapolado" -> extrapolated_pairs.tsv
  - sheet "M", from B6 down to the first row without Mi (Mi, group, k, description) -> FOR014.DAT (blanks of
    the names as _)
  - sheet "list association parameters" (eps, kappa, k, i, l, j, ...) -> FOR015.DAT: every pair of sites in the
    order of the reader, each found by its numbers (rows can be added anywhere); pairs not listed: 88.888
Sheet "g2" (project on d(T)) is ignored. Text in Latin-1 with LF line ends, like the current files.
"""
import os, sys, zipfile, xml.etree.ElementTree as ET
from decimal import Decimal, ROUND_HALF_UP

NS_T = '{urn:oasis:names:tc:opendocument:xmlns:table:1.0}'
NS_O = '{urn:oasis:names:tc:opendocument:xmlns:office:1.0}'
NS_X = '{urn:oasis:names:tc:opendocument:xmlns:text:1.0}'
NCOL = 16          # columns read from each row


def read_sheets(path, names):
    """{sheet: list of rows (lists of NCOL cell values: float, str or None)}, with the repeated rows expanded
    (only the first 5000 repetitions: trailing empty rows are repeated thousands of times)"""
    root = ET.fromstring(zipfile.ZipFile(path).read('content.xml'))
    out = {}
    for t in root.iter(NS_T + 'table'):
        name = t.get(NS_T + 'name')
        if name not in names:
            continue
        rows = []
        for r in t.iter(NS_T + 'table-row'):
            vals = []
            for c in r:
                if c.tag not in (NS_T + 'table-cell', NS_T + 'covered-table-cell'):
                    continue
                rep = int(c.get(NS_T + 'number-columns-repeated', '1'))
                v = c.get(NS_O + 'value')
                if v is not None:
                    v = float(v)
                else:
                    v = '\n'.join(''.join(p.itertext()) for p in c.findall(NS_X + 'p')) or None
                vals += [v] * min(rep, NCOL - len(vals))
                if len(vals) >= NCOL:
                    break
            vals += [None] * (NCOL - len(vals))
            rows += [vals] * min(int(r.get(NS_T + 'number-rows-repeated', '1')), 5000)
        out[name] = rows
    missing = set(names) - set(out)
    if missing:
        sys.exit('sheets not found: %s' % ', '.join(sorted(missing)))
    return out


def groups_table(rows):
    """{No.: (q, T*, g*, g', g'', name)} from sheet g"""
    g = {}
    for row in rows:
        if isinstance(row[5], float) and all(isinstance(x, float) for x in row[:5]):
            g[int(row[5])] = tuple(row[:5]) + ((row[6] or '').strip(),)
    return g


def write_for010(g, path):
    with open(path, 'w', encoding='latin-1', newline='\n') as f:
        for n in sorted(g):
            q, T, gs, g1, g2, name = g[n]
            f.write('%.4f\t%06.2f\t%06d\t%s\t%s\t%d\t%s\n' % (rnd(q, 4), rnd(T, 2), rnd(gs, 0), dec45(g1), dec45(g2), n, name))


def attractive(rows, N):
    """k*, k' (upper triangle) and alpha (full) N x N matrices from sheet "list attractive parameters"; a pair
    that is not listed is missing (88.888)"""
    k = [[88.888] * (N + 1) for _ in range(N + 1)]
    kp = [[88.888] * (N + 1) for _ in range(N + 1)]
    a = [[88.888] * (N + 1) for _ in range(N + 1)]
    for i in range(1, N + 1):
        k[i][i], kp[i][i], a[i][i] = 1.0, 0.0, 0.0
    n = 0
    for row in rows:
        if not (isinstance(row[1], float) and isinstance(row[2], float)) or not all(isinstance(x, float) for x in row[5:9]):
            continue
        i, j = int(row[1]), int(row[2])
        if not (1 <= i < j <= N):
            continue
        k[i][j], kp[i][j], a[i][j], a[j][i] = row[5], row[6], row[7], row[8]
        n += 1
    if n != N * (N - 1) // 2:
        print('warning: %d pairs listed, %d expected (the rest: 88.888)' % (n, N * (N - 1) // 2))
    return k, kp, a


def write_extrapolated(rows, N, path):
    """pairs (i < j) whose comment (column J) says they are extrapolated ("Extrapolated", "Extrapolado"; also the
    typo "Exrapolado"), for the notes of the compound database"""
    n = 0
    with open(path, 'w', encoding='latin-1', newline='\n') as f:
        f.write('i\tj\tcomment\n')
        for row in rows:
            if not (isinstance(row[1], float) and isinstance(row[2], float)) or not isinstance(row[9], str):
                continue
            i, j = int(row[1]), int(row[2])
            if 1 <= i < j <= N and ('xtrapol' in row[9].lower() or 'xrapol' in row[9].lower()):
                f.write('%d\t%d\t%s\n' % (i, j, latin(row[9]).replace('\n', ' ')))
                n += 1
    print('extrapolated_pairs.tsv: %d pairs marked as extrapolated (column J)' % n)


def write_rows(path, rows):
    """each row in lines of 10 values (F11.5 separated by a blank), like impresion2"""
    with open(path, 'w', encoding='latin-1', newline='\n') as f:
        for v in rows:
            for s in range(0, len(v), 10):
                f.write(' '.join('%11.5f' % x for x in v[s:s + 10]) + '\n')


def write_for011_013(k, kp, a, N, outdir):
    write_rows(os.path.join(outdir, 'FOR011.DAT'), [k[i][i:N + 1] for i in range(1, N + 1)])
    write_rows(os.path.join(outdir, 'FOR012.DAT'), [kp[i][i:N + 1] for i in range(1, N + 1)])
    write_rows(os.path.join(outdir, 'FOR013.DAT'), [a[i][1:N + 1] for i in range(1, N + 1)])


def rnd(x, nd):
    """x rounded to nd decimals half up, as the spreadsheet shows it (722.1125 -> 722.113; '%.3f' gives 722.112)"""
    return float(Decimal(repr(x)).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP))


def dec45(x):
    """4 decimals, or 5 if the value has a fifth one (-0.24038)"""
    return '%.4f' % rnd(x, 4) if rnd(x, 4) == rnd(x, 5) else '%.5f' % rnd(x, 5)


def fmt_int(x):
    return '%d' % x if isinstance(x, float) else (x or '')


def latin(x):
    """text of a cell, stripped, with the characters Latin-1 lacks replaced (o,o’-AOH -> o,o'-AOH)"""
    x = (x or '').strip().replace('’', "'").replace('‘', "'")
    return x.encode('latin-1', 'replace').decode('latin-1')


def assoc_groups(rows):
    """[(Mi, name, k, description)] of sheet M from row 6 down to the first row without Mi"""
    out = []
    for row in rows[5:]:
        if not isinstance(row[1], float):
            break
        out.append((int(row[1]), latin(row[2]).replace(' ', '_'), fmt_int(row[3]), latin(row[4])))
    for n, g in enumerate(out, 1):
        if g[2] != '%d' % n:
            print('warning: sheet M, row %d: group number %s, expected %d' % (n + 5, g[2], n))
    return out


def write_for014(groups, path):
    with open(path, 'w', encoding='latin-1', newline='\n') as f:
        for g in groups:
            f.write('%d\t%s\t%s\t%s\n' % g)


def write_for015(rows, groups, path):
    """All the pairs of sites in the order the reader of FOR015.DAT takes them (group i, site k; group j >= i,
    site l; within a group l >= k), each from the row of the sheet with those numbers (columns C-F: k, i, l, j,
    in any order of the two sites); a pair that is not listed is written as 88.888 (missing)"""
    M = [g[0] for g in groups]
    NGA = len(M)
    val, src = {}, {}
    for r, row in enumerate(rows[3:], 4):
        if not all(isinstance(x, float) for x in row[:6]):
            continue
        k, i, l, j = (int(x) for x in row[2:6])
        if not (1 <= i <= NGA and 1 <= j <= NGA and 1 <= k <= M[i - 1] and 1 <= l <= M[j - 1]):
            print('warning: association row %d: site %d of group %d with site %d of group %d does not exist (ignored)'
                  % (r, k, i, l, j))
            continue
        key = min((i, k), (j, l)) + max((i, k), (j, l))
        v = (row[0], row[1], row[6:12])
        if key in val and (val[key][0], val[key][1]) != (v[0], v[1]):
            print('warning: association rows %d and %d: same pair of sites %s, different values %s %s (the last kept)'
                  % (src[key], r, key, val[key][:2], v[:2]))
        val[key], src[key] = v, r
    nmiss = 0
    with open(path, 'w', encoding='latin-1', newline='\n') as f:
        for i in range(1, NGA + 1):
            for k in range(1, M[i - 1] + 1):
                for j in range(i, NGA + 1):
                    for l in range(k if j == i else 1, M[j - 1] + 1):
                        v = val.get((i, k, j, l))
                        if v is None:
                            nmiss += 1
                            v = (88.888, 88.888, [None] * 6)
                        f.write('%08.3f\t%.4f\t%d\t%d\t%d\t%d\t%s\t%s\n' % (
                            rnd(v[0], 3), rnd(v[1], 4), k, i, l, j, '\t'.join(fmt_int(x) for x in v[2][:2]),
                            '\t'.join(latin(x) for x in v[2][2:6])))
    S = sum(M)
    print('FOR015: %d associating groups, %d sites, %d pairs of sites, %d not listed (88.888)'
          % (NGA, S, S * (S + 1) // 2, nmiss))


def main():
    ods, outdir = sys.argv[1:3]
    sh = read_sheets(ods, ['g', 'list attractive parameters', 'M', 'list association parameters'])
    os.makedirs(outdir, exist_ok=True)
    g = groups_table(sh['g'])
    N = max(g)
    if sorted(g) != list(range(1, N + 1)):
        sys.exit('sheet g: group numbers are not 1..%d' % N)
    write_for010(g, os.path.join(outdir, 'FOR010.DAT'))
    k, kp, a = attractive(sh['list attractive parameters'], N)
    write_for011_013(k, kp, a, N, outdir)
    write_extrapolated(sh['list attractive parameters'], N, os.path.join(outdir, 'extrapolated_pairs.tsv'))
    ga = assoc_groups(sh['M'])
    write_for014(ga, os.path.join(outdir, 'FOR014.DAT'))
    write_for015(sh['list association parameters'], ga, os.path.join(outdir, 'FOR015.DAT'))
    print('%s: FOR010-FOR015 from %s (%d groups)' % (outdir, os.path.basename(ods), N))


if __name__ == '__main__':
    main()
