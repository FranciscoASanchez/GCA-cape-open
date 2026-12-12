# Text of every PDF with pdfplumber (layout kept roughly): plumb.py outdir pdf...
import sys, pdfplumber, os
out = sys.argv[1]
for k, f in enumerate(sys.argv[2:], 1):
    try:
        with pdfplumber.open(f) as pdf:
            t = '\n'.join('=== page %d ===\n' % (i + 1) + (p.extract_text(x_tolerance=1.5) or '') for i, p in enumerate(pdf.pages))
    except Exception as e:
        t = 'ERROR ' + str(e)
    open(os.path.join(out, 'a%02d.txt' % k), 'w', encoding='utf-8').write(t)
    print('a%02d %7d %s' % (k, len(t.split()), os.path.basename(f)[:90]))
