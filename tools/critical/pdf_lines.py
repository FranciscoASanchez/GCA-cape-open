# Text of a PDF as lines (standard library only): pages in order, text objects positioned with
# Tm/Td/TD/T*, strings from Tj/TJ/'/" (literal and hex), lines grouped by y, sorted by x; a TJ kerning
# below -200 or a gap in x becomes a blank. Usage: pdflines.py file.pdf out.txt
import re, sys, zlib

data = open(sys.argv[1], 'rb').read()

objs = {}
for m in re.finditer(rb'(\d+)\s+(\d+)\s+obj\b', data):
    objs[int(m.group(1))] = m.end()


def obj_body(n):
    s = objs.get(n)
    if s is None:
        return b''
    e = data.find(b'endobj', s)
    return data[s:e]


def stream_of(body_start):
    i = data.find(b'stream', body_start)
    hdr = data[body_start:i]
    j = i + 6
    if data[j:j + 2] == b'\r\n':
        j += 2
    elif data[j:j + 1] in (b'\n', b'\r'):
        j += 1
    k = data.find(b'endstream', j)
    raw = data[j:k]
    if b'FlateDecode' in hdr:
        try:
            raw = zlib.decompressobj().decompress(raw)
        except Exception:
            return b''
    return raw


# pages in order: follow /Pages tree from the catalog
def refs(s, key):
    m = re.search(key + rb'\s*\[([^\]]*)\]', s)
    if m:
        return [int(x) for x in re.findall(rb'(\d+)\s+\d+\s+R', m.group(1))]
    m = re.search(key + rb'\s+(\d+)\s+\d+\s+R', s)
    return [int(m.group(1))] if m else []


root = None
m = re.search(rb'/Root\s+(\d+)\s+\d+\s+R', data)
pages = []
if m:
    cat = obj_body(int(m.group(1)))
    stack = refs(cat, rb'/Pages')
    def walk(n, depth=0):
        b = obj_body(n)
        if re.search(rb'/Type\s*/Pages', b):
            for k in refs(b, rb'/Kids'):
                walk(k, depth + 1)
        elif re.search(rb'/Type\s*/Page\b', b):
            pages.append(n)
    for n in stack:
        walk(n)

tok = re.compile(rb'\((?:\\.|[^\\)])*\)|<[0-9A-Fa-f\s]*>|\[|\]|/[^\s/\[\]()<>]+|[-+]?\d*\.?\d+|[A-Za-z\'"*]+')


def unesc(s):
    out = bytearray()
    i = 0
    while i < len(s):
        c = s[i]
        if c == 0x5c and i + 1 < len(s):
            n = s[i + 1]
            if n in b'nrtbf':
                out += {110: b'\n', 114: b'\r', 116: b'\t', 98: b'\b', 102: b'\f'}[n]; i += 2
            elif 48 <= n <= 55:
                o = re.match(rb'[0-7]{1,3}', s[i + 1:i + 4]).group(0)
                out.append(int(o, 8) & 255); i += 1 + len(o)
            else:
                out.append(n); i += 2
        else:
            out.append(c); i += 1
    return out.decode('latin-1')


def page_text(content):
    items = []      # (y, x, text)
    x = y = 0.0
    lx = ly = 0.0
    lead = 0.0
    fs = 10.0
    stack = []
    for t in tok.findall(content):
        if t in (b'BT',):
            x = y = lx = ly = 0.0
        elif t == b'Tf':
            if len(stack) >= 1:
                try:
                    fs = abs(float(stack[-1]))
                except Exception:
                    pass
            stack = []
        elif t == b'Tm':
            v = [float(s) for s in stack[-6:]] if len(stack) >= 6 else None
            if v:
                fs_scale = abs(v[3]) or 1
                lx, ly = v[4], v[5]
                x, y = lx, ly
                cur_scale[0] = fs_scale
            stack = []
        elif t in (b'Td', b'TD'):
            try:
                dx, dy = float(stack[-2]), float(stack[-1])
                lx += dx * cur_scale[0]; ly += dy * cur_scale[0]; x, y = lx, ly
                if t == b'TD':
                    lead = -dy
            except Exception:
                pass
            stack = []
        elif t == b'TL':
            stack = []
        elif t == b'T*':
            ly -= lead * cur_scale[0]; lx = lx; x, y = lx, ly
        elif t in (b'Tj', b"'", b'"', b'TJ'):
            s = ''
            for e in stack:
                if isinstance(e, str):
                    s += e
                elif isinstance(e, float) and e < -200:
                    s += ' '
            items.append((round(y, 1), x, s))
            x += len(s) * fs * cur_scale[0] * 0.5
            stack = []
        elif t == b'[':
            stack = []
        elif t == b']':
            pass
        elif t.startswith(b'('):
            stack.append(unesc(t[1:-1]))
        elif t.startswith(b'<') and not t.startswith(b'<<'):
            h = re.sub(rb'\s', b'', t[1:-1])
            try:
                bb = bytes.fromhex(h.decode())
                stack.append(bb.decode('utf-16-be', 'replace') if len(bb) % 2 == 0 and bb[:1] == b'\x00' else bb.decode('latin-1'))
            except Exception:
                pass
        else:
            try:
                stack.append(float(t))
            except ValueError:
                stack = [] if t not in (b'Tc', b'Tw', b'Tz') else stack[:-1]
    lines = {}
    for yy, xx, s in items:
        key = None
        for k in lines:
            if abs(k - yy) < 2.0:
                key = k; break
        if key is None:
            key = yy; lines[key] = []
        lines[key].append((xx, s))
    out = []
    for k in sorted(lines, reverse=True):
        segs = sorted(lines[k])
        line = ''
        lastx = None
        for xx, s in segs:
            if lastx is not None and xx - lastx > 3 and not line.endswith(' '):
                line += ' '
            line += s
            lastx = xx + len(s) * 2.5
        out.append(line)
    return out


cur_scale = [1.0]
res = []
for pn, p in enumerate(pages, 1):
    b = obj_body(p)
    cs = refs(b, rb'/Contents')
    content = b''
    for c in cs:
        cb = obj_body(c)
        if b'stream' in cb:
            content += stream_of(objs[c]) + b'\n'
        else:   # array object
            for cc in re.findall(rb'(\d+)\s+\d+\s+R', cb):
                content += stream_of(objs[int(cc)]) + b'\n'
    cur_scale = [1.0]
    res.append('=== page %d ===' % pn)
    res += page_text(content)
open(sys.argv[2], 'w', encoding='utf-8').write('\n'.join(res))
print(len(pages), 'pages')
