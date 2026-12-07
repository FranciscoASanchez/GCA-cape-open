"""Compounds of input files of TPF/GC3 as lines of the compound database (src/gca_database.f90).

Usage: python legacy_to_db.py input_file [input_file ...] > compounds.csv
       python legacy_to_db.py --no-header input_file ... >> compounds.csv

Each compound of each file gives one line with its data and group configuration; the numbers are
copied as they are written in the file (no rounding). The first line of a file may be that of GC3
("model NC solid") or a title followed by "model NC" (TPF). Differences from reading the file:
  - Own group parameters of the file (NOWNII, NOWNIJ > 0, also for association) are not per
    compound: they are not copied (a warning is written to stderr).
  - A compound with omega > 0 and no saturation point: the input file fits d_c to (0.7 Tc,
    Pc 10^-(1 + omega)); the database fits d_c only to Tsat_K, Psat_atm. That point is written
    explicitly (the d_c it gives can differ from that of the file in the last digits).
  - Pressures in MPa (nUnit = 0) are converted to atm.
  - Compounds already written (same CAS, or same name if without CAS) are skipped.
"""
import sys, math

COLUMNS = ['CAS', 'name', 'formula', 'MW', 'Tc_K', 'Pc_atm', 'omega', 'dc', 'Tsat_K', 'Psat_atm', 'c_Peneloux',
           'groups', 'assoc_groups', 'PD_A', 'PD_B', 'PD_C', 'PD_D', 'PD_E', 'PD_F', 'PD_G', 'source']


def cas_ok(c):
    p = c.split('-')
    if len(p) != 3 or not all(x.isdigit() for x in p) or not (2 <= len(p[0]) <= 7) or len(p[1]) != 2 or len(p[2]) != 1:
        return False
    d = p[0] + p[1]
    return sum(int(x) * (i + 1) for i, x in enumerate(reversed(d))) % 10 == int(p[2])


class Records:
    """Lines of the file read as Fortran list-directed reads do: each read starts at a new line,
    skips empty lines and continues on the next lines if a line has fewer values; r*v repeats v."""

    def __init__(self, path):
        raw = open(path, encoding='latin-1').read().replace('\r', '').split('\n')
        self.lines = [l for l in raw]
        self.i = 0

    def line(self):
        while self.i < len(self.lines) and not self.lines[self.i].strip():
            self.i += 1
        if self.i >= len(self.lines):
            raise EOFError
        self.i += 1
        return self.lines[self.i - 1]

    def values(self, n, kind=float):
        """n values (as text) from the next lines; stops each line at the first word that is not a number"""
        out = []
        while len(out) < n:
            for w in self.line().replace(',', ' ').split():
                if '*' in w:
                    r, v = w.split('*', 1)
                    if not r.isdigit():
                        break
                    out += [v] * int(r)
                else:
                    try:
                        kind(w)
                    except ValueError:
                        break
                    out.append(w)
                if len(out) >= n:
                    break
        return out[:n]


def pairs(vals):
    out = []
    for k in range(0, len(vals) - 1, 2):
        g, c = int(vals[k]), int(vals[k + 1])
        if g == 0:
            break
        out.append('%d:%d' % (g, c))
    return ' '.join(out)


def convert(path, seen, out):
    rec = Records(path)
    first = rec.lines[0].split() if rec.lines else []
    try:
        int(first[0])
    except (ValueError, IndexError):
        rec.line()                                  # title line (TPF)
    model, nc = [int(v) for v in rec.values(2, int)]
    if model != 1:
        sys.stderr.write('%s: model %d is not the GCA, skipped\n' % (path, model))
        return
    ng, nga = [int(v) for v in rec.values(2, int)]
    nii, nij = [int(v) for v in rec.values(2, int)]
    gr = [pairs(rec.values(2 * ng, int)) for _ in range(nc)]
    for _ in range(nii + nij):
        rec.line()
    if nii + nij:
        sys.stderr.write('%s: own attractive parameters not copied\n' % path)
    asg = [''] * nc
    if nga > 0:
        aii, aij = [int(v) for v in rec.values(2, int)]
        asg = [pairs(rec.values(2 * nga, int)) for _ in range(nc)]
        for _ in range(aii + aij):
            rec.line()
        if aii + aij:
            sys.stderr.write('%s: own association parameters not copied\n' % path)
    nunit = int(rec.values(1, int)[0])
    for i in range(nc):
        words = rec.line().split()
        name = words[0]
        cas = next((w for w in words[1:] if cas_ok(w)), '')
        tc, pc, om, tsat, psat, dc = rec.values(6)
        mw, pen, *cp = rec.values(9)
        if nunit == 0:
            pc = repr(float(pc) / 0.101325)
            psat = repr(float(psat) / 0.101325)
        if not float(tsat) > 0.1 and float(om) > 1e-8:
            tsat = repr(0.7 * float(tc))
            psat = repr(float(pc) * math.exp(-(1 + float(om)) * 2.3026))
        if all(float(v) == 0 for v in cp):
            cp = [''] * 7                           # no Cp data
        key = cas or name.upper()
        if key in seen:
            continue
        seen.add(key)
        row = [cas, name, '', mw, tc, pc, om, dc, tsat, psat, pen, gr[i], asg[i]] + cp + [path.replace('\\', '/').split('/')[-1]]
        out.write(','.join('"%s"' % v if (',' in v or '"' in v) else v for v in row) + '\n')


def main():
    args = sys.argv[1:]
    header = True
    if args and args[0] == '--no-header':
        header = False
        args = args[1:]
    if not args:
        sys.stderr.write(__doc__)
        sys.exit(2)
    out = sys.stdout
    if header:
        out.write('# Compound database of the GCA-EoS (format: see src/gca_database.f90)\n')
        out.write(','.join(COLUMNS) + '\n')
    seen = set()
    for p in args:
        try:
            convert(p, seen, out)
        except (EOFError, ValueError) as e:
            sys.stderr.write('%s: could not be read (%s)\n' % (p, e))


if __name__ == '__main__':
    main()
