"""Fills missing binary interaction parameters (88.888 in FOR011-FOR013) of the branched variants of a group
with those of the group they come from (rule of the author, 2026-12-13: "se copia la interaccion del grupo
comun al grupo (B)"; CHCH3 with any amine group = CHx with it; (B)CH3-C(B)NH2 = CH3-CH2NH2; thiols and
sulfides with branched groups = with CH2).

Usage (from the project root): python tools/fill_branched.py dir [check]
    dir: folder of FOR011.DAT-FOR013.DAT (data/); with 'check' only lists what it would set.

For a pair (i, j) without parameters, the first of (base(i), j), (i, base(j)), (base(i), base(j)) that has
them is copied (k*, k', alpha_ij, alpha_ji, in the order of i and j). Pairs with the ketone groups (40, 41,
43) are left out: Gonzalez-Prieto et al. (2026, Table S3) give their own k* with branched paraffins.
Column widths are kept.
"""
import re, sys

N = 209
BASE = {3: 2, 4: 2, 5: 1, 6: 2,                 # CHCH3, CHCH2, (B)CH3, (B)CH2
        47: 46, 48: 46,                          # CHCOOH, C(B)COOH -> CH2COOH
        69: 68, 70: 68, 73: 72, 74: 72, 77: 76, 78: 76,   # amines -> CH2NH2, CH2NH, CH2N
        89: 88, 90: 88,                          # CHSH, C(B)SH -> CH2SH
        168: 167, 169: 167}                      # ACCH, ACC(B) -> ACCH2
SKIP = {40, 41, 43}
num = re.compile(r'-?\d+\.\d+')


def tri(i, j):
    if j < i:
        i, j = j, i
    return sum(N - r + 1 for r in range(1, i)) + (j - i)


def full(i, j):
    return (i - 1) * N + (j - 1)


def main():
    d = sys.argv[1]
    files = {f: open(d + '/' + f, encoding='latin-1').read() for f in ('FOR011.DAT', 'FOR012.DAT', 'FOR013.DAT')}
    v = {f: [float(m.group()) for m in num.finditer(t)] for f, t in files.items()}
    k, kp, a = v['FOR011.DAT'], v['FOR012.DAT'], v['FOR013.DAT']
    missing = lambda i, j: abs(k[tri(i, j)] - 88.888) < 1e-6
    rep = {f: {} for f in files}
    done = []
    for i in sorted(BASE):
        for j in range(1, N + 1):
            if j == i or j in SKIP or not missing(i, j) or (j in BASE and j < i and (j, i) in done):
                continue
            for bi, bj in ((BASE[i], j), (i, BASE.get(j, j)), (BASE[i], BASE.get(j, j))):
                if bi != bj and not missing(bi, bj):
                    rep['FOR011.DAT'][tri(i, j)] = k[tri(bi, bj)]
                    rep['FOR012.DAT'][tri(i, j)] = kp[tri(bi, bj)]
                    rep['FOR013.DAT'][full(i, j)] = a[full(bi, bj)]
                    rep['FOR013.DAT'][full(j, i)] = a[full(bj, bi)]
                    done.append((i, j))
                    print('%3d-%3d <- %3d-%3d  %s %s %s %s' % (i, j, bi, bj, k[tri(bi, bj)], kp[tri(bi, bj)],
                                                           a[full(bi, bj)], a[full(bj, bi)]))
                    break
    for f, r in rep.items():
        t = files[f]
        m = list(num.finditer(t))
        out, last = [], 0
        for p in sorted(r):
            s, e = m[p].span()
            nd = len(m[p].group().split('.')[1])
            val = ('%.*f' % (nd, r[p])).rjust(e - s)
            while len(val) > e - s and nd > 0 and float('%.*f' % (nd - 1, r[p])) == r[p]:
                nd -= 1          # fewer decimals (the value is exact with them) to keep the column width
                val = ('%.*f' % (nd, r[p])).rjust(e - s)
            if len(val) != e - s:
                sys.exit('column width: %s in %d characters' % (val, e - s))
            out += [t[last:s], val]
            last = e
        out.append(t[last:])
        if len(sys.argv) < 3:
            open(d + '/' + f, 'w', encoding='latin-1', newline='').write(''.join(out))
    print('%d pairs %s' % (len(done), 'to set' if len(sys.argv) > 2 else 'set'))


if __name__ == '__main__':
    main()
