"""Group databases of the GCA-EOS (FOR010.DAT ... FOR015.DAT) from the author's spreadsheet GCA-EoS.ods.

Usage (from the project root):
    python tools/ods_to_for.py GCA-EoS.ods outdir

Replaces copying the sheets by hand and the program impresion2 (Dropbox/Fortran): reads the cached values of
the spreadsheet (never writes it) and writes, with the formats of the current files:
  - sheet "g" (q, T*, g*, g', g'', No., group)                     -> FOR010.DAT
  - sheet "list attractive parameters" (i, j, k*, k', a_ij, a_ji)   -> FOR011.DAT (k*), FOR012.DAT (k') by rows
    of the upper triangle with the diagonal (k* = 1, k' = 0), FOR013.DAT (alpha, full matrix, diagonal 0),
    10 values per line, as impresion2
  - sheet "M", B6:E52 (Mi, group, k, description)                   -> FOR014.DAT (blanks of the names as _)
  - sheet "list association parameters", A4:L1599                  -> FOR015.DAT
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
            f.write('%.4f\t%06.2f\t%06d\t%.4f\t%.4f\t%d\t%s\n' % (rnd(q, 4), rnd(T, 2), rnd(gs, 0), rnd(g1, 4), rnd(g2, 4), n, name))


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


def fmt_int(x):
    return '%d' % x if isinstance(x, float) else (x or '')


def write_for014(rows, path):
    with open(path, 'w', encoding='latin-1', newline='\n') as f:
        for row in rows[5:52]:             # B6:E52
            f.write('%s\t%s\t%s\t%s\n' % (fmt_int(row[1]), (row[2] or '').strip().replace(' ', '_'), fmt_int(row[3]),
                                          (row[4] or '').strip()))


def write_for015(rows, path):
    with open(path, 'w', encoding='latin-1', newline='\n') as f:
        for row in rows[3:1599]:           # A4:L1599
            if not isinstance(row[0], float):
                continue
            f.write('%08.3f\t%.4f\t%s\t%s\n' % (rnd(row[0], 3), rnd(row[1], 4), '\t'.join(fmt_int(x) for x in row[2:8]),
                                                '\t'.join((x or '').strip() for x in row[8:12])))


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
    write_for014(sh['M'], os.path.join(outdir, 'FOR014.DAT'))
    write_for015(sh['list association parameters'], os.path.join(outdir, 'FOR015.DAT'))
    print('%s: FOR010-FOR015 from %s (%d groups)' % (outdir, os.path.basename(ods), N))


if __name__ == '__main__':
    main()
