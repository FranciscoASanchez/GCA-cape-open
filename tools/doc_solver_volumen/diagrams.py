"""Flowcharts of the volume solver (src/volume_solver.f90) and the figure of the isotherm types, drawn on
LibreOffice Draw pages through UNO. Coordinates in cm (centres of the shapes)."""
import uno
from com.sun.star.awt import Point, Size
from lo import pv, shape_text

FONT, FSIZE = "Liberation Sans", 9
W = 17.0                     # page width [cm]
FILL = {"term": 0xE6E6E6, "proc": 0xDDEBF7, "dec": 0xFFF2CC, "pre": 0xE2EFDA, "out": 0xF8E0E0, "note": 0xFFFFFF}
GEOM = {"term": "flowchart-terminator", "proc": "flowchart-process", "dec": "flowchart-decision",
        "pre": "flowchart-predefined-process", "out": "flowchart-terminator", "note": "rectangle"}
LINE = 0x404040
TOP, RIGHT, BOTTOM, LEFT = 0, 1, 2, 3


def cm(x):
    return int(round(x * 1000))


class Page:
    def __init__(self, doc, page):
        self.doc, self.page = doc, page

    def box(self, x, y, w, h, text, kind="proc", size=FSIZE):
        s = self.doc.createInstance("com.sun.star.drawing.CustomShape")
        self.page.add(s)
        s.setPosition(Point(cm(x - w / 2), cm(y - h / 2)))
        s.setSize(Size(cm(w), cm(h)))
        uno.invoke(s, "setPropertyValue", ("CustomShapeGeometry", uno.Any("[]com.sun.star.beans.PropertyValue",
                                                                            (pv("Type", GEOM[kind]),))))
        s.FillColor = FILL[kind]
        s.LineColor = LINE
        s.LineWidth = 25
        if kind == "note":
            s.LineStyle = uno.Enum("com.sun.star.drawing.LineStyle", "DASH")
            s.LineColor = 0x808080
        s.TextAutoGrowHeight = False
        s.TextVerticalAdjust = uno.Enum("com.sun.star.drawing.TextVerticalAdjust", "CENTER")
        s.TextHorizontalAdjust = uno.Enum("com.sun.star.drawing.TextHorizontalAdjust", "BLOCK")
        s.TextLeftDistance = s.TextRightDistance = 150
        s.TextUpperDistance = s.TextLowerDistance = 50
        shape_text(s, text, FONT, size)
        s.ParaAdjust = 3 if kind != "note" else 0     # CENTER / LEFT
        cur = s.getText().createTextCursor()
        cur.gotoStart(False)
        cur.gotoEnd(True)
        cur.ParaAdjust = 3 if kind != "note" else 0
        return s

    def conn(self, a, ga, b, gb, label=None):
        c = self.doc.createInstance("com.sun.star.drawing.ConnectorShape")
        self.page.add(c)
        c.StartShape = a
        c.StartGluePointIndex = ga
        c.EndShape = b
        c.EndGluePointIndex = gb
        c.EdgeKind = uno.Enum("com.sun.star.drawing.ConnectorType", "STANDARD")
        c.LineColor = LINE
        c.LineWidth = 25
        c.LineEndName = "Arrow"
        c.LineEndWidth = 250
        if label:            # label as a text next to the start of the connector
            pos, sz = a.Position, a.Size
            x0, y0 = pos.X / 1000, pos.Y / 1000
            w, h = sz.Width / 1000, sz.Height / 1000
            if ga == RIGHT:
                lx, ly, adj = x0 + w + 0.5, y0 + h / 2 - 0.25, 0
            elif ga == LEFT:
                lx, ly, adj = x0 - 0.5, y0 + h / 2 - 0.25, 1
            else:
                lx, ly, adj = x0 + w / 2 + 0.45, y0 + h + 0.25, 0
            tw = max(0.8, 0.2 * len(label))
            self.text(lx + (tw / 2 if adj == 0 else -tw / 2), ly, tw, 0.4, label, size=FSIZE - 1, adjust=adj)
        return c

    def text(self, x, y, w, h, s, size=FSIZE, adjust=3):
        t = self.doc.createInstance("com.sun.star.drawing.TextShape")
        self.page.add(t)
        t.setPosition(Point(cm(x - w / 2), cm(y - h / 2)))
        t.setSize(Size(cm(w), cm(h)))
        t.TextAutoGrowHeight = False
        t.TextAutoGrowWidth = False
        t.TextLeftDistance = t.TextRightDistance = t.TextUpperDistance = t.TextLowerDistance = 0
        shape_text(t, s, FONT, size)
        cur = t.getText().createTextCursor()
        cur.gotoStart(False)
        cur.gotoEnd(True)
        cur.ParaAdjust = adjust
        t.TextVerticalAdjust = uno.Enum("com.sun.star.drawing.TextVerticalAdjust", "CENTER")
        return t

    def poly(self, pts, color=LINE, width=25, dash=False, arrow=False):
        s = self.doc.createInstance("com.sun.star.drawing.PolyLineShape")
        self.page.add(s)
        seq = tuple(Point(cm(x), cm(y)) for x, y in pts)
        uno.invoke(s, "setPropertyValue", ("PolyPolygon", uno.Any("[][]com.sun.star.awt.Point", (seq,))))
        s.LineColor = color
        s.LineWidth = width
        if dash:
            s.LineStyle = uno.Enum("com.sun.star.drawing.LineStyle", "DASH")
        if arrow:
            s.LineEndName = "Arrow"
            s.LineEndWidth = 200
        return s

    def dot(self, x, y, r=0.07, color=LINE):
        s = self.doc.createInstance("com.sun.star.drawing.EllipseShape")
        self.page.add(s)
        s.setPosition(Point(cm(x - r), cm(y - r)))
        s.setSize(Size(cm(2 * r), cm(2 * r)))
        s.FillColor = color
        s.LineColor = color
        return s


# ------------------------------------------------------------------------------------------------------------
def fig_isotherms(p):
    """Three panels P(eta) of a van der Waals fluid: types A (T = 0.85 Tc), B (1.6 Tc), C (4 Tc)."""
    import math
    def P(Tr, e):            # reduced: a = b = R = 1, Tc = 8/27, Pc = 1/27
        return 27 * (Tr * 8 / 27 * e / (1 - e) - e * e)
    panels = [("A", 0.85, "Tipo A (T = 0.85 T_{c})"), ("B", 1.6, "Tipo B (T = 1.6 T_{c})"),
              ("C", 4.0, "Tipo C (T = 4 T_{c} > T_{Boyle})")]
    x0s = [1.2, 6.6, 12.0]
    pw, ph = 4.6, 5.0                   # panel width and height
    emax = 0.62
    for (tipo, Tr, title), x0 in zip(panels, x0s):
        es = [emax * k / 300 for k in range(1, 301)]
        Ps = [P(Tr, e) for e in es]
        pmin, pmax = min(0.0, min(Ps)), max(Ps)
        if tipo == "A":
            pmin, pmax = -0.25, 1.0
        sx = pw / emax
        sy = ph / (pmax - pmin)
        ytop = 1.3
        X = lambda e: x0 + e * sx
        Y = lambda v: ytop + (pmax - v) * sy
        yaxis0 = Y(0.0)
        p.poly([(x0, Y(pmin) + 0.05), (x0, ytop - 0.3)], arrow=True)
        p.poly([(x0, yaxis0), (x0 + pw + 0.3, yaxis0)], arrow=True)
        pts = [(X(e), Y(v)) for e, v in zip(es, Ps) if pmin <= v <= pmax]
        p.poly(pts, color=0x1F4E79, width=40)
        p.text(x0 + pw + 0.25, yaxis0 + 0.35, 0.6, 0.4, "η")
        p.text(x0 - 0.35, ytop - 0.3, 0.6, 0.4, "P")
        p.text(x0 + pw / 2, 0.55, pw + 0.6, 0.5, title)
        # inflection: d2P/de2 = 0 -> Tr*8/27 * 2/(1-e)^3 = 2  -> e = 1 - (Tr*8/27)^(1/3)
        einf = 1 - (Tr * 8 / 27) ** (1 / 3)
        if tipo != "C":
            p.dot(X(einf), Y(P(Tr, einf)), color=0xC00000)
            p.text(X(einf) + 0.7, Y(P(Tr, einf)) - 0.25, 1.2, 0.4, "η_{inf}", size=8)
        if tipo == "A":
            # spinodals: dP/de = 0 -> Tr*8/27/(1-e)^2 = 2e
            def d1(e):
                return Tr * 8 / 27 / (1 - e) ** 2 - 2 * e
            def zero(lo, hi):
                for _ in range(80):
                    m = (lo + hi) / 2
                    if d1(lo) * d1(m) <= 0:
                        hi = m
                    else:
                        lo = m
                return (lo + hi) / 2
            emx, emn = zero(0.01, einf), zero(einf, 0.6)
            for e, lab, dy in ((emx, "η_{max}", -0.4), (emn, "η_{min}", 0.4)):
                p.dot(X(e), Y(P(Tr, e)), color=0x008000)
                p.text(X(e), Y(P(Tr, e)) + dy, 1.4, 0.4, lab, size=8)
            ps = 0.55
            p.poly([(x0, Y(ps)), (x0 + pw, Y(ps))], color=0x808080, dash=True)
            p.text(x0 - 0.4, Y(ps), 0.7, 0.4, "P^{s}", size=8)
            # roots of P = ps
            rts = []
            prev = P(Tr, 1e-4) - ps
            for k in range(1, 6000):
                e = emax * k / 6000
                cur = P(Tr, e) - ps
                if prev * cur < 0:
                    rts.append(e)
                prev = cur
            for e, lab in zip(rts, ("V", "", "L")):
                p.dot(X(e), Y(ps), r=0.09, color=0x1F4E79)
                if lab:
                    p.text(X(e) + (-0.3 if lab == "V" else 0.3), Y(ps) + 0.35, 0.5, 0.4, lab, size=8)
    p.text(W / 2, 7.45, W - 1, 0.5, "Isotermas de van der Waals en η = b/V (ilustrativas; ejes de P distintos en cada panel)",
           size=8)
    return 7.9


def fig_overview(p):
    x, xs = 6.0, 14.0
    a = p.box(x, 0.9, 7.0, 0.9, "`Z_TP`(T, P, n, iTyp, iGues; Z, label, IC)", "term")
    b = p.box(x, 2.45, 9.0, 1.3, "b = covolumen(T, n)\nfases pedidas: vapor si iTyp ≤ 0; líquido si iTyp ≥ 0")
    c = p.box(x, 4.55, 10.4, 1.9, "Camino rápido, para cada fase pedida:\n`root_eta` en (0, 1) (Fig. 6), desde el Z dado\n"
              "(iGues > 0), el gas ideal (vapor) o η = 0.5 (líquido)", "pre")
    d = p.box(x, 6.85, 9.0, 1.8, "Si converge con ∂P/∂η > 0, etiqueta:\n∂^{2}P/∂η^{2} < 0 → vapor;  > 0 → líquido\n"
              "(fluido si también ∂^{2}P/∂η^{2} ≥ 0 en η → 0: tipo C)")
    p.box(14.6, 9.25, 4.4, 3.0, "Raíz *probada*: de vapor con etiqueta ≤ 0, o de líquido con etiqueta ≥ 0. Con una "
          "sola inflexión, es LA raíz de esa rama. Una raíz del otro tipo prueba la otra fase.", "note", size=8)
    e = p.box(x, 9.25, 7.4, 1.9, "¿Todas las fases\npedidas probadas?", "dec")
    f = p.box(x, 11.6, 7.4, 1.3, "Clasificación de la isoterma,\nsin espinodales (Fig. 3)", "pre")
    g = p.box(x, 13.8, 7.4, 1.9, "¿Tipo B o C y alguna\nraíz convergida?", "dec")
    h = p.box(xs, 13.8, 4.6, 1.6, "Raíz única: se asigna\na la fase pedida (iTyp = 0:\npor su etiqueta)")
    i = p.box(x, 16.0, 7.4, 1.1, "Camino robusto (Figs. 4 y 5)", "pre")
    j = p.box(x, 18.4, 9.0, 2.3, "Resultado: Z = bP/(η nRT); etiqueta según la inflexión.\n"
              "Fase pedida inexistente (tipo A): la otra, con IC = −1.\niTyp = 0 con dos raíces: IC según el menor\n"
              "G^{r}/(nRT) = A^{r}/(nRT) + Z − 1 − ln Z")
    k = p.box(x, 20.5, 3.0, 0.8, "fin", "term")
    for s, t in ((a, b), (b, c), (c, d), (d, e)):
        p.conn(s, BOTTOM, t, TOP)
    p.conn(e, BOTTOM, f, TOP, "no")
    p.conn(e, RIGHT, j, RIGHT, "sí")
    p.conn(f, BOTTOM, g, TOP)
    p.conn(g, RIGHT, h, LEFT, "sí")
    p.conn(h, BOTTOM, j, RIGHT)
    p.conn(g, BOTTOM, i, TOP, "no")
    p.conn(i, BOTTOM, j, TOP)
    p.conn(j, BOTTOM, k, TOP)
    return 21.2


def fig_classify(p):
    x, xs = 6.0, 14.0
    a = p.box(x, 0.9, 6.0, 0.9, "`isotherm_classify`(T, n)", "term")
    b = p.box(x, 2.45, 9.0, 1.3, "Evaluar en η_{0} = 10^{−6}: el signo de ∂^{2}P/∂η^{2}\nes el de B_{2}")
    c = p.box(x, 4.4, 9.0, 1.5, "Cota superior: η_{hi} = 1 − 0.6·2^{−k}, k = 0, 1, …\nhasta ∂P/∂η > 0 y ∂^{2}P/∂η^{2} > 0")
    d = p.box(x, 6.6, 7.0, 1.9, "¿∂^{2}P/∂η^{2} ≥ 0 en η_{0}?", "dec")
    d2 = p.box(xs, 6.6, 4.4, 1.2, "Tipo C\n(sin inflexión)", "out")
    e = p.box(x, 8.9, 9.0, 1.7, "Inflexión η_{inf}: cero de ∂^{2}P/∂η^{2} en (η_{0}, η_{hi});\n"
              "Illinois en ln η desde η = 0.13, tolerancia 10^{−3}·η")
    f = p.box(x, 11.15, 7.0, 1.9, "¿∂P/∂η > 0 en η_{inf}?", "dec")
    f2 = p.box(xs, 11.15, 4.4, 1.2, "Tipo B\n(monótona)", "out")
    g = p.box(x, 13.2, 6.0, 1.0, "Tipo A (lazo de van der Waals)")
    h = p.box(x, 15.2, 7.0, 1.9, "¿Se piden las\nespinodales?", "dec")
    h2 = p.box(xs, 15.2, 4.4, 1.4, "Fin (se calculan\nsolo si hacen falta)", "out")
    i = p.box(x, 17.8, 9.4, 2.2, "Espinodales: η_{max}, cero de ∂P/∂η en (η_{0}, η_{inf});\n"
              "η_{min}, cero de ∂P/∂η en (η_{inf}, η_{hi}). Newton con ∂^{2}P/∂η^{2},\n"
              "salvaguardado por bisección. P_{max} = P(η_{max}), P_{min} = P(η_{min})")
    j = p.box(x, 19.8, 3.0, 0.8, "fin", "term")
    for s, t in ((a, b), (b, c), (c, d), (e, f), (g, h), (i, j)):
        p.conn(s, BOTTOM, t, TOP)
    p.conn(d, RIGHT, d2, LEFT, "sí")
    p.conn(d, BOTTOM, e, TOP, "no")
    p.conn(f, RIGHT, f2, LEFT, "sí")
    p.conn(f, BOTTOM, g, TOP, "no")
    p.conn(h, RIGHT, h2, LEFT, "no")
    p.conn(h, BOTTOM, i, TOP, "sí")
    return 20.5


def fig_robust_vapor(p):
    x, xs = 6.0, 14.0
    a = p.box(x, 0.9, 7.0, 0.9, "`roots_robust` (paso 3 de `Z_TP`)", "term")
    b = p.box(x, 2.45, 9.0, 1.3, "hi = η_{hi}; mientras P(hi) ≤ P^{s} o ∂P/∂η ≤ 0:\nhi ← 1 − (1 − hi)/2")
    c = p.box(x, 4.5, 5.0, 1.6, "¿Tipo A?", "dec")
    c2 = p.box(xs, 4.5, 5.2, 2.0, "Tipos B y C: raíz única en\n(0, hi) desde min(η_{IG}, hi/2);\nse asigna a la fase "
               "pedida\n(iTyp = 0: por su etiqueta)", "out")
    d = p.box(x, 6.9, 7.6, 1.9, "Vapor: ¿P(η_{inf}) ≥ P^{s}?", "dec")
    d2 = p.box(xs, 6.9, 4.6, 1.1, "Raíz en (0, η_{inf})", "out")
    e = p.box(x, 9.2, 10.0, 1.5, "Intento directo desde el gas ideal:\n`root_eta` en (0, η_{inf}) desde η_{IG}, "
              "≤ 12 iteraciones", "pre")
    f = p.box(x, 11.5, 7.6, 1.9, "¿Convergió con\n∂P/∂η > 0?", "dec")
    f2 = p.box(xs, 11.5, 4.6, 1.1, "Raíz de vapor", "out")
    g = p.box(x, 13.75, 6.0, 1.1, "Espinodales (Fig. 3)", "pre")
    h = p.box(x, 15.8, 6.0, 1.7, "¿P^{s} ≤ P_{max}?", "dec")
    h2 = p.box(xs, 15.8, 4.6, 1.1, "Raíz en (0, η_{max})", "out")
    i = p.box(x, 18.0, 7.0, 1.4, "No hay raíz de vapor: se busca\nla de líquido (IC = −1)", "out")
    p.box(8.3, 20.2, 15.4, 1.5, "η_{IG} = bP^{s}/(nRT). En el intento directo se exige además |P − P^{s}| ≤ "
          "10^{−9}·max(P^{s}, nRTη/b); se omite si ya se hizo en el camino rápido (sin estimación) o si las "
          "espinodales ya están calculadas.", "note", size=8)
    for s, t in ((a, b), (b, c), (e, f), (g, h)):
        p.conn(s, BOTTOM, t, TOP)
    p.conn(c, RIGHT, c2, LEFT, "no")
    p.conn(c, BOTTOM, d, TOP, "sí")
    p.conn(d, RIGHT, d2, LEFT, "sí")
    p.conn(d, BOTTOM, e, TOP, "no")
    p.conn(f, RIGHT, f2, LEFT, "sí")
    p.conn(f, BOTTOM, g, TOP, "no")
    p.conn(h, RIGHT, h2, LEFT, "sí")
    p.conn(h, BOTTOM, i, TOP, "no")
    return 21.2


def fig_robust_liquid(p):
    x, xs = 6.0, 14.0
    a = p.box(x, 0.9, 7.6, 0.9, "`roots_robust`: fase líquida (tipo A)", "term")
    d = p.box(x, 3.0, 6.4, 1.9, "¿P(η_{inf}) ≤ P^{s}?", "dec")
    d2 = p.box(xs, 3.0, 4.8, 1.1, "Raíz en (η_{inf}, hi)", "out")
    g = p.box(x, 5.3, 6.0, 1.1, "Espinodales (Fig. 3)", "pre")
    h = p.box(x, 7.4, 6.0, 1.7, "¿P^{s} ≥ P_{min}?", "dec")
    h2 = p.box(xs, 7.4, 4.8, 1.1, "Raíz en (η_{min}, hi)", "out")
    i = p.box(x, 9.7, 7.0, 1.4, "No hay raíz de líquido: se busca\nla de vapor (IC = −1)", "out")
    p.box(8.3, 11.65, 15.4, 1.1, "La raíz de líquido arranca del punto medio del intervalo. Las raíces ya probadas "
          "en el camino rápido no se recalculan.", "note", size=8)
    p.conn(a, BOTTOM, d, TOP)
    p.conn(d, RIGHT, d2, LEFT, "sí")
    p.conn(d, BOTTOM, g, TOP, "no")
    p.conn(g, BOTTOM, h, TOP)
    p.conn(h, RIGHT, h2, LEFT, "sí")
    p.conn(h, BOTTOM, i, TOP, "no")
    return 12.4


def fig_root_eta(p):
    x, xs = 6.6, 14.3
    a = p.box(x, 0.9, 6.4, 0.9, "`root_eta`(lo, hi, η_{ini})", "term")
    b = p.box(x, 2.45, 8.0, 1.3, "η = η_{ini} si está en (lo, hi);\nsi no, punto medio")
    c = p.box(x, 4.3, 8.0, 1.3, "Evaluar P, ∂P/∂η y ∂^{2}P/∂η^{2}\n(una evaluación de A^{r} y sus derivadas en V)")
    d = p.box(x, 6.05, 8.0, 1.1, "Intervalo: si P < P^{s}, lo = η; si no, hi = η")
    e = p.box(x, 8.2, 8.4, 2.1, "¿|P − P^{s}| ≤ 10^{−13}·\nmax(P^{s}, nRTη/b)?", "dec")
    e2 = p.box(xs, 8.2, 3.8, 1.0, "Convergió", "out")
    f = p.box(x, 10.6, 8.6, 1.5, "g = P − P^{s} (o ln(P/P^{s})) y sus derivadas,\npasadas a la variable u = φ(η)")
    g = p.box(x, 12.8, 9.6, 2.1, "Newton: Δu = −g/g_{u}. Halley: Δu = −2g g_{u}/(2g_{u}^{2} − g g_{uu}),\n"
              "si el denominador es positivo y |g g_{uu}/den| < 0.5.\nη_{N} = φ^{−1}(u + Δu)")
    h = p.box(x, 15.3, 7.0, 2.0, "¿η_{N} en (lo, hi)\ny ∂P/∂η > 0?", "dec")
    h2 = p.box(xs, 15.3, 4.4, 1.5, "η_{N} = punto medio\n(geométrico si\nhi > 10·lo)")
    i = p.box(x, 17.9, 7.0, 1.9, "¿|η_{N} − η| ≤ 10^{−14}·η?", "dec")
    i2 = p.box(xs, 17.9, 3.8, 1.0, "Convergió", "out")
    j = p.box(x, 20.25, 7.0, 1.9, "¿it < it_{max}?", "dec")
    p.box(xs, 20.25, 4.4, 1.3, "it_{max} = 60; 12 en el\nintento directo del vapor", "note", size=8)
    k = p.box(x, 22.4, 5.0, 1.0, "No convergió (ok = falso)", "out")
    for s, t in ((a, b), (b, c), (c, d), (d, e), (f, g), (g, h)):
        p.conn(s, BOTTOM, t, TOP)
    p.conn(e, RIGHT, e2, LEFT, "sí")
    p.conn(e, BOTTOM, f, TOP, "no")
    p.conn(h, RIGHT, h2, LEFT, "no")
    p.conn(h2, BOTTOM, i, TOP)
    p.conn(h, BOTTOM, i, TOP, "sí")
    p.conn(i, RIGHT, i2, LEFT, "sí")
    p.conn(i, BOTTOM, j, TOP, "no")
    p.conn(j, LEFT, c, LEFT, "sí: η ← η_{N}")
    p.conn(j, BOTTOM, k, TOP, "no")
    return 23.1


FIGS = [("isotermas", fig_isotherms), ("Z_TP", fig_overview), ("clasificacion", fig_classify),
        ("robusto_vapor", fig_robust_vapor), ("robusto_liquido", fig_robust_liquid), ("root_eta", fig_root_eta)]
