"""Helpers to drive LibreOffice through UNO (run with LibreOffice's python)."""
import os, re, subprocess, time
import uno
from com.sun.star.beans import PropertyValue
from com.sun.star.awt import Point, Size

SOFFICE = r"P:\Program Files\LibreOffice\program\soffice.exe"


def url(path):
    return uno.systemPathToFileUrl(os.path.abspath(path))


def pv(name, value):
    p = PropertyValue()
    p.Name, p.Value = name, value
    return p


class Office:
    def __init__(self, profile):
        self.proc = subprocess.Popen([SOFFICE, "-env:UserInstallation=" + url(profile), "--headless", "--invisible",
                                      "--nologo", "--norestore", "--accept=pipe,name=gcadoc2;urp;"])
        local = uno.getComponentContext()
        res = local.ServiceManager.createInstanceWithContext("com.sun.star.bridge.UnoUrlResolver", local)
        for _ in range(90):
            try:
                self.ctx = res.resolve("uno:pipe,name=gcadoc2;urp;StarOffice.ComponentContext")
                break
            except Exception:
                time.sleep(1)
        self.smgr = self.ctx.ServiceManager
        self.desk = self.smgr.createInstanceWithContext("com.sun.star.frame.Desktop", self.ctx)

    def create(self, service):
        return self.smgr.createInstanceWithContext(service, self.ctx)

    def load(self, path_or_factory):
        u = path_or_factory if path_or_factory.startswith("private:") else url(path_or_factory)
        return self.desk.loadComponentFromURL(u, "_blank", 0, (pv("Hidden", True),))

    def close(self):
        try:
            self.desk.terminate()
        except Exception:
            pass
        try:
            self.proc.wait(60)
        except Exception:
            self.proc.kill()


def store(doc, path, filt):
    doc.storeToURL(url(path), (pv("FilterName", filt), pv("Overwrite", True)))


# ---- rich text: _{sub}, ^{sup}, `code`, **bold**, *italic*, $starmath$ (math only in Writer) ----
TOKEN = re.compile(r"(_\{[^}]*\}|\^\{[^}]*\}|`[^`]*`|\*\*[^*]+\*\*|\*[^*]+\*|\$[^$]+\$)")


def runs(s):
    """[(kind, text)] with kind in '', 'sub', 'sup', 'code', 'b', 'i', 'math'"""
    out = []
    for part in TOKEN.split(s):
        if not part:
            continue
        if part.startswith("_{"):
            out.append(("sub", part[2:-1]))
        elif part.startswith("^{"):
            out.append(("sup", part[2:-1]))
        elif part.startswith("`"):
            out.append(("code", part[1:-1]))
        elif part.startswith("**"):
            out.append(("b", part[2:-2]))
        elif part.startswith("*") and len(part) > 2:
            out.append(("i", part[1:-1]))
        elif part.startswith("$"):
            out.append(("math", part[1:-1]))
        else:
            out.append(("", part))
    return out


def set_run(cur, kind, mono="Liberation Mono"):
    cur.CharEscapement = 0
    cur.CharEscapementHeight = 100
    cur.setPropertyToDefault("CharFontName")
    cur.CharWeight = 100.0
    cur.CharPosture = uno.Enum("com.sun.star.awt.FontSlant", "NONE")
    if kind == "sub":
        cur.CharEscapement, cur.CharEscapementHeight = -25, 65
    elif kind == "sup":
        cur.CharEscapement, cur.CharEscapementHeight = 33, 65
    elif kind == "code":
        cur.CharFontName = mono
    elif kind == "b":
        cur.CharWeight = 150.0
    elif kind == "i":
        cur.CharPosture = uno.Enum("com.sun.star.awt.FontSlant", "ITALIC")


def shape_text(shape, s, font, size):
    """text of a draw shape with the markup (lines separated by \\n)"""
    t = shape.getText()
    t.setString("")
    cur = t.createTextCursor()
    lines = s.split("\n")
    for k, line in enumerate(lines):
        for kind, txt in runs(line):
            cur.CharFontName = font
            cur.CharHeight = size
            cur.CharColor = 0
            cur.CharEscapement, cur.CharEscapementHeight = (0, 100)
            if kind == "sub":
                cur.CharEscapement, cur.CharEscapementHeight = -25, 65
            elif kind == "sup":
                cur.CharEscapement, cur.CharEscapementHeight = 33, 65
            if kind == "code":
                cur.CharFontName = "Liberation Mono"
            t.insertString(cur, txt, False)
        if k < len(lines) - 1:
            t.insertControlCharacter(cur, 0, False)   # PARAGRAPH_BREAK
