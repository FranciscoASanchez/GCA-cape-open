"""Builds the figures: one Draw document per figure (SVG and PDF, for the ODT and for review) and one ODG
with all of them, a page each. Usage: python build_diagrams.py profile_dir out_dir"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lo import Office, store
from diagrams import FIGS, Page, W, cm

prof, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
off = Office(prof)
try:
    heights = {}
    for name, fn in FIGS:
        doc = off.load("private:factory/sdraw")
        page = doc.DrawPages.getByIndex(0)
        h = fn(Page(doc, page))
        heights[name] = h
        page.BorderLeft = page.BorderRight = page.BorderTop = page.BorderBottom = 0
        page.Width, page.Height = cm(W), cm(h)
        store(doc, os.path.join(out, name + ".svg"), "draw_svg_Export")
        store(doc, os.path.join(out, name + ".pdf"), "draw_pdf_Export")
        doc.close(True)
    # all the figures in one document, a page each (the pages of a Draw document share their size)
    doc = off.load("private:factory/sdraw")
    pages = doc.DrawPages
    hmax = max(heights.values())
    for k, (name, fn) in enumerate(FIGS):
        if k > 0:
            pages.insertNewByIndex(k - 1)
        page = pages.getByIndex(k)
        page.BorderLeft = page.BorderRight = page.BorderTop = page.BorderBottom = 0
        page.Width, page.Height = cm(W), cm(hmax)
        fn(Page(doc, page))
        page.Name = name
    store(doc, os.path.join(out, "solver_volumen_diagramas.odg"), "draw8")
    store(doc, os.path.join(out, "solver_volumen_diagramas.pdf"), "draw_pdf_Export")
    doc.close(True)
    with open(os.path.join(out, "heights.txt"), "w") as f:
        for k, v in heights.items():
            f.write("%s %.2f\n" % (k, v))
finally:
    off.close()
print("ok")
