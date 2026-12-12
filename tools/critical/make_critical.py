"""Builds pure-properties/critical_data.csv: experimental critical temperatures and pressures with their
reference, for tools/build_compounds.py.

Usage (from the project root): python tools/critical/make_critical.py
Needs the articles (pure-properties/*.pdf, local, not in git) and pdfplumber.

Sources:
  1. the "Vapor-Liquid Critical Properties of Elements and Compounds" reviews (reviews.py: compound sections
     with "recommended values" and Table 1 by name), newest review first; each PDF is read with two
     extractors (pdfplumber and pdf_lines.py) because each one garbles different pages;
  2. pure-properties/critical_data_manual.csv (in git): values transcribed by hand (Mathews 1972 for
     inorganic substances, the scanned part 3, single papers); they take precedence over the reviews,
     except part 3 (1995), which only fills the compounds that the newer reviews do not give.
Output columns: CAS, name, Tc_K, Tc_unc_K, Pc_MPa, Pc_unc_MPa, source, line (the line of the article the
values were read from, to check them).
"""
import csv, glob, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
PP = os.path.join(ROOT, 'pure-properties')
BUILD = os.path.join(HERE, 'build')
sys.path.insert(0, HERE)
import reviews   # noqa: E402

COLUMNS = ['CAS', 'name', 'Tc_K', 'Tc_unc_K', 'Pc_MPa', 'Pc_unc_MPa', 'source', 'line']


def texts_of(prefix):
    pdfs = sorted(glob.glob(os.path.join(PP, glob.escape(prefix) + '*.pdf')))
    if not pdfs:
        sys.exit('article not found: ' + prefix)
    pdf = pdfs[0]
    key = os.path.basename(pdf)[:40].replace(' ', '_')
    out = []
    t1 = os.path.join(BUILD, key + '.plumber.txt')
    if not os.path.exists(t1):
        import pdfplumber
        with pdfplumber.open(pdf) as p:
            t = '\n'.join((pg.extract_text(x_tolerance=1.5) or '') for pg in p.pages)
        open(t1, 'w', encoding='utf-8').write(t)
    t2 = os.path.join(BUILD, key + '.lines.txt')
    if not os.path.exists(t2):
        subprocess.run([sys.executable, os.path.join(HERE, 'pdf_lines.py'), pdf, t2], check=True,
                       stdout=subprocess.DEVNULL)
    for t in (t1, t2):
        out.append(open(t, encoding='utf-8').read().split('\n'))
    return out


def main():
    os.makedirs(BUILD, exist_ok=True)
    rev, rejected = reviews.parse_reviews(texts_of)
    rows = {}
    for c, (name, Tc, dTc, pc, dpc, line, cite) in rev.items():
        rows[c] = dict(CAS=c, name=name, Tc_K=Tc, Tc_unc_K='' if dTc is None else dTc, Pc_MPa=pc or '',
                       Pc_unc_MPa='' if dpc is None else dpc, source=cite, line=line)
    nman = 0
    with open(os.path.join(PP, 'critical_data_manual.csv'), encoding='utf-8') as f:
        for r in csv.DictReader(line for line in f if not line.startswith('#')):
            # the scanned part 3 (1995) only fills what the newer reviews do not give
            if r['source'].startswith('Tsonopoulos, Ambrose (1995)') and r['CAS'] in rows:
                continue
            rows[r['CAS']] = {k: r.get(k, '') for k in COLUMNS}
            nman += 1
    with open(os.path.join(PP, 'critical_data.csv'), 'w', newline='', encoding='utf-8') as f:
        f.write('# Experimental critical constants with their reference. Built by tools/critical/make_critical.py\n')
        f.write('# from the articles (reviews) and critical_data_manual.csv. Pc in MPa.\n')
        w = csv.DictWriter(f, COLUMNS)
        w.writeheader()
        for c in sorted(rows, key=lambda c: rows[c]['name'].lower()):
            w.writerow(rows[c])
    print('critical_data.csv: %d compounds (%d from the reviews, %d by hand)' % (len(rows), len(rev), nman))
    for fn, c, ln in rejected:
        print('  rejected (garbled line, not used):', fn[:30], c, ln[:90])


if __name__ == '__main__':
    main()
