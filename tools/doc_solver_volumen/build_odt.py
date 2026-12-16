# -*- coding: utf-8 -*-
"""Builds the ODT from the template, content.py and the SVG figures (build_diagrams.py), and a PDF to review.
Usage: python build_odt.py profile_dir figures_dir template.ott out.odt"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import uno
from com.sun.star.awt import Size
from lo import Office, pv, url, store, runs, set_run
from content import DOC

MATH_CLSID = "078B7ABA-54FC-457F-8551-6147e776a997"
TEXT_W = 16000                                     # text width [1/100 mm]
PARA_BREAK = 0
prof, figdir, template, out = sys.argv[1:5]
heights = dict((l.split()[0], float(l.split()[1])) for l in open(os.path.join(figdir, "heights.txt")))

# ---- numbering of headings, equations, figures and tables (references {eq:x} {fig:x} {tab:x} {sec:x}) ----
refs, h1, h2, neq, nfig, ntab = {}, 0, 0, 0, 0, 0
for b in DOC:
    if b[0] == "h1":
        if b[1] != "Referencias":
            h1, h2 = h1 + 1, 0
            if len(b) > 2:
                refs["sec:" + b[2]] = "%d" % h1
    elif b[0] == "h2":
        h2 += 1
        if len(b) > 2:
            refs["sec:" + b[2]] = "%d.%d" % (h1, h2)
    elif b[0] == "eq":
        neq += 1
        refs["eq:" + b[2]] = "(%d)" % neq
    elif b[0] == "fig":
        nfig += 1
        refs["fig:" + b[2]] = "Fig. %d" % nfig
    elif b[0] == "table":
        ntab += 1
        refs["tab:" + b[1]] = "Tabla %d" % ntab


def sub(s):
    def r(m):
        k = m.group(1)
        if k not in refs:
            raise KeyError(k)
        return refs[k]
    return re.sub(r"\{((?:eq|fig|tab|sec):[^}]+)\}", r, s)


off = Office(prof)
try:
    doc = off.load(template)
    text = doc.Text
    cur = text.createTextCursor()
    cur.gotoStart(False)
    es = uno.createUnoStruct("com.sun.star.lang.Locale")
    es.Language, es.Country = "es", "AR"
    pstyles = doc.StyleFamilies.getByName("ParagraphStyles")
    pstyles.getByName("Standard").CharLocale = es
    single = uno.createUnoStruct("com.sun.star.style.LineSpacing")
    single.Mode, single.Height = 0, 100

    # style of the display equations: centred formula, number at the right margin
    eqs = doc.createInstance("com.sun.star.style.ParagraphStyle")
    pstyles.insertByName("Equation", eqs)
    eqs.ParentStyle = "Standard"
    t1 = uno.createUnoStruct("com.sun.star.style.TabStop")
    t1.Position, t1.Alignment = TEXT_W // 2, uno.Enum("com.sun.star.style.TabAlign", "CENTER")
    t2 = uno.createUnoStruct("com.sun.star.style.TabStop")
    t2.Position, t2.Alignment = TEXT_W, uno.Enum("com.sun.star.style.TabAlign", "RIGHT")
    uno.invoke(eqs, "setPropertyValue", ("ParaTabStops", uno.Any("[]com.sun.star.style.TabStop", (t1, t2))))
    eqs.ParaLineSpacing = single
    eqs.ParaTopMargin, eqs.ParaBottomMargin = 100, 300
    eqs.ParaSplit = False

    def formula(sm, target_text, c):
        obj = doc.createInstance("com.sun.star.text.TextEmbeddedObject")
        obj.CLSID = MATH_CLSID
        obj.AnchorType = uno.Enum("com.sun.star.text.TextContentAnchorType", "AS_CHARACTER")
        target_text.insertTextContent(c, obj, False)
        obj.getEmbeddedObject().Formula = sm
        return obj

    def write(t, c, s):
        for kind, txt in runs(sub(s)):
            if kind == "math":
                formula(txt, t, c)
                continue
            set_run(c, kind)
            t.insertString(c, txt, False)
        set_run(c, "")

    def para(style, s, **direct):
        cur.ParaStyleName = style
        if "NumberingStyleName" not in direct and not style.startswith("Heading"):
            cur.NumberingStyleName = ""          # no list (a paragraph break carries the list of a list item)
        for k, v in direct.items():
            setattr(cur, k, v)
        write(text, cur, s)
        text.insertControlCharacter(cur, PARA_BREAK, False)
        for k in direct:
            cur.setPropertyToDefault(k)

    seq_count = {}

    def seq_field(name):
        """number field of the sequence (Figure, Table), as Insert > Caption makes it"""
        m = doc.TextFieldMasters.getByName("com.sun.star.text.fieldmaster.SetExpression." + name)
        m.SubType = 1                # com.sun.star.text.SetVariableType.SEQUENCE
        f = doc.createInstance("com.sun.star.text.textfield.SetExpression")
        f.attachTextFieldMaster(m)
        f.SubType = 1
        f.NumberingType = 4          # com.sun.star.style.NumberingType.ARABIC
        f.Content = name + "+1"
        seq_count[name] = seq_count.get(name, 0) + 1
        f.CurrentPresentation = "%d" % seq_count[name]
        text.insertTextContent(cur, f, False)

    def caption(style, label, seq, s):
        cur.ParaStyleName = style
        cur.NumberingStyleName = ""
        set_run(cur, "b")
        text.insertString(cur, label + " ", False)
        seq_field(seq)
        text.insertString(cur, ". ", False)
        set_run(cur, "")
        write(text, cur, s)
        text.insertControlCharacter(cur, PARA_BREAK, False)

    neq = 0
    gp = off.create("com.sun.star.graphic.GraphicProvider")
    for b in DOC:
        kind = b[0]
        if kind == "title":
            para("Title", b[1])
        elif kind == "authors":
            para("Authors", b[1])
        elif kind == "affil":
            para("Affiliation", b[1])
        elif kind == "h1" and b[1] == "Referencias":
            para("Heading 1", b[1], NumberingIsNumber=False)
        elif kind == "h1":
            para("Heading 1", b[1])
        elif kind == "h2":
            para("Heading 2", b[1])
        elif kind == "p":
            para("Text body", b[1])
        elif kind == "biblio":
            para("Bibliography 1", b[1])
        elif kind == "ul":
            for item in b[1]:
                para("List 1", item, NumberingStyleName="List 1")
        elif kind == "eq":
            neq += 1
            cur.ParaStyleName = "Equation"
            cur.NumberingStyleName = ""
            text.insertString(cur, "\t", False)
            formula(b[1], text, cur)
            text.insertString(cur, "\t(%d)" % neq, False)
            text.insertControlCharacter(cur, PARA_BREAK, False)
        elif kind == "fig":
            name, cap = b[1], b[3]
            wcm = b[4] if len(b) > 4 else 15.0
            g = gp.queryGraphic((pv("URL", url(os.path.join(figdir, name + ".svg"))),))
            obj = doc.createInstance("com.sun.star.text.TextGraphicObject")
            obj.Graphic = g
            obj.AnchorType = uno.Enum("com.sun.star.text.TextContentAnchorType", "AS_CHARACTER")
            w = int(wcm * 1000)
            obj.setSize(Size(w, int(w * heights[name] / 17.0)))
            cur.ParaStyleName = "Standard"
            cur.NumberingStyleName = ""
            cur.ParaAdjust = uno.Enum("com.sun.star.style.ParagraphAdjust", "CENTER")
            cur.ParaLineSpacing = single
            cur.ParaKeepTogether = True
            text.insertTextContent(cur, obj, False)
            text.insertControlCharacter(cur, PARA_BREAK, False)
            for k in ("ParaAdjust", "ParaLineSpacing", "ParaKeepTogether"):
                cur.setPropertyToDefault(k)
            caption("Caption", "Figura", "Figure", cap)
        elif kind == "table":
            label, cap, widths, rows = b[1], b[2], b[3], b[4]
            caption("Table", "Tabla", "Table", cap)
            nr, nc = len(rows), len(rows[0])
            tab = doc.createInstance("com.sun.star.text.TextTable")
            tab.initialize(nr, nc)
            text.insertTextContent(cur, tab, False)
            tot = sum(widths)
            seps, acc = [], 0.0
            for wcol in widths[:-1]:
                acc += wcol
                s = uno.createUnoStruct("com.sun.star.text.TableColumnSeparator")
                s.Position, s.IsVisible = int(round(acc / tot * tab.TableColumnRelativeSum)), True
                seps.append(s)
            uno.invoke(tab, "setPropertyValue", ("TableColumnSeparators",
                                                 uno.Any("[]com.sun.star.text.TableColumnSeparator", tuple(seps))))
            for r, row in enumerate(rows):
                for cidx, val in enumerate(row):
                    cell = tab.getCellByPosition(cidx, r)
                    ct = cell.getText()
                    cc = ct.createTextCursor()
                    cc.ParaStyleName = "Table Heading" if r == 0 else "Table Contents"
                    cc.CharHeight = 10
                    write(ct, cc, val)
            tab.RepeatHeadline = True
            tab.BottomMargin = 400
        elif kind == "code":
            for line in b[1].split("\n"):
                para("Preformatted Text", line)
    # the template's empty last paragraph
    doc.TextFields.refresh()
    doc.refresh()
    store(doc, out, "writer8")
    store(doc, os.path.splitext(out)[0] + ".pdf", "writer_pdf_Export")
    doc.close(True)
finally:
    off.close()
print("ok", neq, "equations,", nfig, "figures,", ntab, "tables")
