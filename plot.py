# Curve / point / bar plotter with pan, zoom and trace. One screen, no fills.
# kinds: 'y' y=f(x), 'polar', 'param', 'points', 'lines', 'bars', and 'implicit' for
# any relation f(x, y) = 0 (circles, ellipses, hyperbolas, x = g(y), ...).
from casioplot import *
import math
import casui
import casutil

W = 384
TOP = 14
BOT = 176
COLS = [(40, 120, 220), (205, 60, 60), (30, 150, 60), (150, 60, 200)]
GREY = (120, 120, 120)
BLACK = (0, 0, 0)
SHADE = (190, 210, 245)
MARK = (235, 130, 30)

def _line(x0, y0, x1, y1, c):
    dx = x1 - x0 if x1 >= x0 else x0 - x1
    dy = y1 - y0 if y1 >= y0 else y0 - y1
    sx = 1 if x1 >= x0 else -1
    sy = 1 if y1 >= y0 else -1
    err = dx - dy
    sp = set_pixel
    while True:
        if 0 <= x0 < W and TOP <= y0 <= BOT:
            sp(x0, y0, c)
        if x0 == x1 and y0 == y1:
            return
        e2 = 2 * err
        if e2 > -dy:
            err -= dy
            x0 += sx
        if e2 < dx:
            err += dx
            y0 += sy

def _mark(x, y, c):
    sp = set_pixel
    for d in (-2, -1, 0, 1, 2):
        if TOP <= y <= BOT and 0 <= x + d < W:
            sp(x + d, y, c)
        if TOP <= y + d <= BOT and 0 <= x < W:
            sp(x, y + d, c)

def _px(st, x):
    return int((x - st[0]) / (st[1] - st[0]) * (W - 1) + 0.5)

def _py(st, y):
    return int(BOT - (y - st[2]) / (st[3] - st[2]) * (BOT - TOP) + 0.5)

NY = 192        # y = f(x) samples across the screen (every other pixel)
_YC = [None, []]    # sample spacing, and per curve {index: y}; panning reuses them

GX = 48         # implicit: grid cells across the screen; cells are square
_IC = [None, []]    # cell size, and per equation {lattice key: f(x, y)}; panning reuses them
_ENV = {'y': 0.0}
# marching squares: for each corner pattern (bit 1 = a, 2 = b, 4 = c, 8 = d, set when
# f >= 0; a bottom-left, b bottom-right, c top-right, d top-left) the cell edges the
# curve joins, edges numbered 0 bottom, 1 right, 2 top, 3 left. 5 and 10 are saddles.
_MS = {1: ((3, 0),), 2: ((0, 1),), 3: ((3, 1),), 4: ((1, 2),), 6: ((0, 2),),
       7: ((3, 2),), 8: ((3, 2),), 9: ((0, 2),), 11: ((1, 2),), 12: ((3, 1),),
       13: ((0, 1),), 14: ((3, 0),)}

def has_var(n, name):
    # does the expression tree mention this variable?
    if n[0] == 'v':
        return n[1] == name
    for c in n[1:]:
        if isinstance(c, tuple) and has_var(c, name):
            return True
    return False

def _ewin(xlo, xhi, cy=0.0):
    # a window with equal scale on both axes, so circles look round
    hy = (xhi - xlo) / (W - 1.0) * (BOT - TOP) / 2.0
    return [float(xlo), float(xhi), cy - hy, cy + hy]

def _edge(e, I, J, a, b, c, d, h, pos):
    # id of the curve's crossing on edge e of cell (I, J); its point is stored in pos
    if e == 0:
        k = (I * 100003 + J) * 2
    elif e == 1:
        k = ((I + 1) * 100003 + J) * 2 + 1
    elif e == 2:
        k = (I * 100003 + J + 1) * 2
    else:
        k = (I * 100003 + J) * 2 + 1
    if k not in pos:
        if e == 0:
            t = a / (a - b)
            pos[k] = ((I + t) * h, J * h)
        elif e == 1:
            t = b / (b - c)
            pos[k] = ((I + 1) * h, (J + t) * h)
        elif e == 2:
            t = d / (d - c)
            pos[k] = ((I + t) * h, (J + 1) * h)
        else:
            t = a / (a - d)
            pos[k] = (I * h, (J + t) * h)
    return k

def _chains(segs, pos):
    # join segments end to end: open pieces first, then closed loops
    adj = {}
    for s in segs:
        a = s[0]
        b = s[1]
        if a in adj:
            adj[a].append(b)
        else:
            adj[a] = [b]
        if b in adj:
            adj[b].append(a)
        else:
            adj[b] = [a]
    used = {}
    pts = []
    for loops in (False, True):
        for st in adj:
            if st in used or (not loops and len(adj[st]) != 1):
                continue
            cur = st
            used[cur] = 1
            ch = [pos[cur]]
            while True:
                nxt = None
                for q in adj[cur]:
                    if q not in used:
                        nxt = q
                        break
                if nxt is None:
                    break
                used[nxt] = 1
                ch.append(pos[nxt])
                cur = nxt
            if loops and len(ch) > 2 and st in adj[cur]:
                ch.append(ch[0])
            pts.extend(ch)
            pts.append(None)
    if pts:
        pts.pop()
    return pts

def _isamp(trees, st):
    # f(x, y) = 0 by marching squares on the lattice of multiples of h. -> one point
    # list per equation, None between separate pieces
    h = (st[1] - st[0]) / GX
    if _IC[0] is None or abs(_IC[0] - h) > 1e-12 * abs(h) or len(_IC[1]) != len(trees):
        _IC[0] = h
        _IC[1] = [{} for t in trees]
    i0 = int(math.floor(st[0] / h))
    j0 = int(math.floor(st[2] / h))
    nx = GX + 2
    ny = int((st[3] - st[2]) / h) + 2
    out = []
    n = 0
    for tree in trees:
        memo = _IC[1][n]
        n += 1
        if len(memo) > 4000:
            memo.clear()
        g = []
        jj = 0
        while jj <= ny:
            y = (j0 + jj) * h
            _ENV['y'] = y
            row = []
            ii = 0
            while ii <= nx:
                key = (i0 + ii) * 100003 + j0 + jj
                if key in memo:
                    v = memo[key]
                else:
                    v = casutil.evx(tree, (i0 + ii) * h, _ENV)
                    memo[key] = v
                row.append(v)
                ii += 1
            g.append(row)
            jj += 1
        segs = []
        pos = {}
        jj = 0
        while jj < ny:
            r0 = g[jj]
            r1 = g[jj + 1]
            ii = 0
            while ii < nx:
                a = r0[ii]
                b = r0[ii + 1]
                c = r1[ii + 1]
                d = r1[ii]
                ii += 1
                if a is None or b is None or c is None or d is None:
                    continue
                m = (1 if a >= 0 else 0) | (2 if b >= 0 else 0) | (4 if c >= 0 else 0) | (8 if d >= 0 else 0)
                if m == 0 or m == 15:
                    continue
                if m == 5 or m == 10:
                    # saddle: the cell's centre says which corners join up
                    mid = (a + b + c + d) >= 0
                    if (m == 5) == mid:
                        prs = ((0, 1), (3, 2))
                    else:
                        prs = ((3, 0), (1, 2))
                else:
                    prs = _MS[m]
                for pr in prs:
                    segs.append((_edge(pr[0], i0 + ii - 1, j0 + jj, a, b, c, d, h, pos),
                                 _edge(pr[1], i0 + ii - 1, j0 + jj, a, b, c, d, h, pos)))
            jj += 1
        out.append(_chains(segs, pos))
    return out

def _frame(samps, st):
    # implicit: 0 when no curve is in view; a new window when the curves lie wholly
    # inside this one (fitted to them); None when they run off the edge
    xs = []
    ys = []
    for pts in samps:
        for p in pts:
            if p is not None:
                xs.append(p[0])
                ys.append(p[1])
    if not xs:
        return 0
    m = (st[1] - st[0]) / GX * 1.5
    if min(xs) > st[0] + m and max(xs) < st[1] - m and min(ys) > st[2] + m and max(ys) < st[3] - m:
        return list(_yrange(samps, 'implicit'))
    return None

def _skip(pts, i, d):
    # trace on an implicit curve steps over the gaps between its pieces
    n = len(pts)
    if n == 0:
        return 0
    if i < 0:
        i = 0
    if i >= n:
        i = n - 1
    for s in (d, -d):
        j = i
        while 0 <= j < n and pts[j] is None:
            j += s
        if 0 <= j < n:
            return j
    return i

def _samples(curves, kind, st):
    # -> list of point lists in world coords; None marks a break
    out = []
    if kind == 'implicit':
        return _isamp(curves, st)
    if kind == 'y':
        h = (st[1] - st[0]) / NY
        if _YC[0] is None or abs(_YC[0] - h) > 1e-12 * abs(h) or len(_YC[1]) != len(curves):
            _YC[0] = h
            _YC[1] = [{} for c in curves]
        base = int(round(st[0] / h))
        n = 0
        for tree in curves:
            memo = _YC[1][n]
            if len(memo) > 3000:
                memo.clear()
            pts = []
            i = 0
            while i <= NY:
                j = base + i
                x = j * h
                if j in memo:
                    y = memo[j]
                else:
                    y = casutil.evx(tree, x)
                    memo[j] = y
                pts.append(None if y is None else (x, y))
                i += 1
            out.append(pts)
            n += 1
    elif kind == 'polar':
        for tree in curves:
            pts = []
            i = 0
            while i <= 360:
                th = 2.0 * math.pi * i / 360.0
                r = casutil.evx(tree, th)
                pts.append(None if r is None else (r * math.cos(th), r * math.sin(th), th))
                i += 1
            out.append(pts)
    elif kind == 'param':
        for xt, yt, tlo, thi in curves:
            pts = []
            i = 0
            while i <= 240:
                t = tlo + (thi - tlo) * i / 240.0
                x = casutil.evx(xt, t)
                y = casutil.evx(yt, t)
                pts.append(None if (x is None or y is None) else (x, y, t))
                i += 1
            out.append(pts)
    elif kind == 'points':
        out.append([(p[0], p[1]) for p in curves])
    elif kind == 'lines':
        for pl in curves:
            out.append([None if p is None else (p[0], p[1]) for p in pl])
    elif kind == 'bars':
        out.append([(b[0], 0.0) for b in curves] + [(b[1], b[2]) for b in curves])
    return out

def _yrange(samps, kind):
    ys = []
    xs = []
    for pts in samps:
        for p in pts:
            if p is not None:
                xs.append(p[0])
                ys.append(p[1])
    if not ys:
        return None
    if kind == 'y':
        ys.sort()
        n = len(ys)
        lo = ys[n // 20]
        hi = ys[n - 1 - n // 20]
        if hi - lo < 1e-9:
            lo -= 1.0
            hi += 1.0
        pad = (hi - lo) * 0.08
        return (None, None, lo - pad, hi + pad)
    xlo, xhi = casutil.nice_range(xs, 0.1, kind == 'bars')
    ylo, yhi = casutil.nice_range(ys, 0.1, kind == 'bars')
    if kind != 'bars':
        # equal scale so circles look round: 384 px wide, 162 px tall
        ux = (xhi - xlo) / (W - 1.0)
        uy = (yhi - ylo) / (BOT - TOP)
        u = ux if ux > uy else uy
        cx = (xlo + xhi) / 2.0
        cy = (ylo + yhi) / 2.0
        xlo = cx - u * (W - 1) / 2.0
        xhi = cx + u * (W - 1) / 2.0
        ylo = cy - u * (BOT - TOP) / 2.0
        yhi = cy + u * (BOT - TOP) / 2.0
    return (xlo, xhi, ylo, yhi)

def _axes(st):
    if st[2] <= 0.0 <= st[3]:
        y0 = _py(st, 0.0)
        x = 0
        while x < W:
            set_pixel(x, y0, GREY)
            x += 1
    if st[0] <= 0.0 <= st[1]:
        x0 = _px(st, 0.0)
        y = TOP
        while y <= BOT:
            set_pixel(x0, y, GREY)
            y += 1
    f = casutil.sf3
    draw_string(2, BOT - 11, f(st[0]), GREY, 'small')
    s = f(st[1])
    draw_string(W - 2 - casui.text_w(s, 'small'), BOT - 11, s, GREY, 'small')
    draw_string(2, TOP + 1, f(st[3]), GREY, 'small')
    draw_string(2, BOT - 22, f(st[2]), GREY, 'small')

def _draw_curve(pts, st, c, kind):
    prev = None
    for p in pts:
        if p is None:
            prev = None
            continue
        x = _px(st, p[0])
        y = _py(st, p[1])
        if kind == 'points':
            _mark(x, y, c)
            continue
        if prev is not None and abs(y - prev[1]) < 400:
            _line(prev[0], prev[1], x, y, c)
        elif kind != 'y' or prev is None:
            if TOP <= y <= BOT and 0 <= x < W:
                set_pixel(x, y, c)
        prev = (x, y)

def _overlay(ov, st):
    # what the TOOLS menu found: the area for an integral, and marked points
    if ov[1] is not None and ov[2] is not None:
        tree = ov[2]
        span = st[3] - st[2]
        ya = _py(st, 0.0)
        x0 = _px(st, ov[1][0])
        x1 = _px(st, ov[1][1])
        px = x0
        while px <= x1 + 5:
            c = SHADE
            if px >= x1:
                px = x1
                c = BLACK
            if 0 <= px < W:
                yv = casutil.evx(tree, st[0] + px / (W - 1.0) * (st[1] - st[0]))
                if yv is not None:
                    if yv > st[3] + span:
                        yv = st[3] + span
                    elif yv < st[2] - span:
                        yv = st[2] - span
                    _line(px, ya, px, _py(st, yv), c)
            if px == x1:
                break
            px += 6
        yv = casutil.evx(tree, ov[1][0])
        if yv is not None and st[2] - span < yv < st[3] + span:
            _line(x0, ya, x0, _py(st, yv), BLACK)
    for m in ov[0]:
        if st[0] - 1e9 < m[0] < st[1] + 1e9 and abs(m[1]) < 1e9:
            _mark(_px(st, m[0]), _py(st, m[1]), MARK)

def _draw_bars(curves, st, c):
    for xlo, xhi, h in curves:
        x0 = _px(st, xlo)
        x1 = _px(st, xhi)
        y0 = _py(st, 0.0)
        y1 = _py(st, h)
        _line(x0, y0, x0, y1, c)
        _line(x1, y0, x1, y1, c)
        _line(x0, y1, x1, y1, c)
        _line(x0, y0, x1, y0, GREY)

def run(curves, xlo=-6.0, xhi=6.0, kind='y', title='', ylo=None, yhi=None):
    if not curves:
        return
    fit = 0
    if kind == 'implicit':
        # first look wide for the curve, then frame it if it is closed
        st = _ewin(xlo, xhi)
        auto = False
        fit = 3
    else:
        auto = (ylo is None)
        st = [float(xlo), float(xhi), ylo, yhi]
    trace = False
    ti = 0
    tc = 0
    _YC[0] = None
    _IC[0] = None
    samps = None
    have = None
    blank = False
    ov = [[], None, None]       # marked points, shaded x range, its curve
    while True:
        if kind == 'implicit':
            want = (st[0], st[1], st[2], st[3])
        else:
            want = (st[0], st[1]) if kind == 'y' else 0
        if want != have:
            draw_string(W - 50, 1, 'Busy', (235, 130, 30), 'medium')
            show_screen()
            samps = _samples(curves, kind, st)
            have = want
            if fit:
                fit -= 1
                nw = _frame(samps, st)
                if nw == 0:
                    if fit:
                        # nothing yet: look four times as far out
                        hx = (st[1] - st[0]) * 2.0
                        st = _ewin(-hx, hx)
                        have = None
                        continue
                elif nw is not None:
                    st = nw
                    fit = 0
                    have = None
                    continue
                fit = 0
            if kind == 'implicit':
                blank = True
                for pts in samps:
                    if pts:
                        blank = False
        if auto:
            r = _yrange(samps, kind)
            if r is None:
                casui.flash('nothing to plot')
                return
            if kind != 'y':
                st[0], st[1] = r[0], r[1]
            st[2], st[3] = r[2], r[3]
        clear_screen()
        _axes(st)
        if kind == 'bars':
            _draw_bars(curves, st, COLS[0])
        else:
            i = 0
            for pts in samps:
                _draw_curve(pts, st, COLS[i % len(COLS)], kind)
                i += 1
        _overlay(ov, st)
        head = 'no curve in view' if blank else title
        if trace:
            pts = samps[tc % len(samps)]
            if ti >= len(pts):
                ti = len(pts) - 1
            if ti < 0:
                ti = 0
            p = pts[ti] if pts else None
            if not pts:
                head = 'no curve in view'
            elif p is None:
                head = 'undefined here'
            else:
                _mark(_px(st, p[0]), _py(st, p[1]), BLACK)
                head = 'x=' + casutil.sf3(p[0]) + '  y=' + casutil.sf3(p[1])
                if len(p) > 2:
                    head = ('t=' if kind == 'param' else 'th=') + casutil.sf3(p[2]) + '  ' + head
        draw_string(2, 1, head, BLACK if trace else GREY, 'medium')
        show_screen()
        casui.wait_release()
        k = casui.wait_key()
        span = st[1] - st[0]
        if k == casui.EXITK:
            _IC[0] = None
            _IC[1] = []
            return
        if k == casui.OK or k == casui.EXE:
            trace = not trace
            if trace:
                ti = len(samps[0]) // 2
                if kind == 'implicit':
                    ti = _skip(samps[0], ti, 1)
        elif k == casui.TOOLS:
            if kind == 'y' or kind == 'implicit':
                import plotool
                ov = plotool.run(kind, curves, tc, st, samps, ov)
        elif trace:
            cur = samps[tc % len(samps)]
            step = len(cur) // 60 + 1
            if k == casui.LEFT:
                ti -= step
                if kind == 'implicit':
                    ti = _skip(cur, ti, -1)
            elif k == casui.RIGHT:
                ti += step
                if kind == 'implicit':
                    ti = _skip(cur, ti, 1)
            elif k == casui.UP or k == casui.DOWN:
                tc += 1
                if kind == 'implicit':
                    ti = _skip(samps[tc % len(samps)], ti, 1)
        elif k == casui.LEFT or k == casui.RIGHT:
            d = span / 4 if k == casui.RIGHT else -span / 4
            st[0] += d
            st[1] += d
            if kind != 'y':
                auto = False
        elif k == casui.UP or k == casui.DOWN:
            d = (st[3] - st[2]) / 4
            if k == casui.DOWN:
                d = -d
            st[2] += d
            st[3] += d
            auto = False
        elif k == casui.PLUS or k == casui.MINUS:
            f = 0.25 if k == casui.PLUS else 1.0
            cx = (st[0] + st[1]) / 2
            st[0] = cx - span * f
            st[1] = cx + span * f
            if kind != 'y' or not auto:
                cy = (st[2] + st[3]) / 2
                sy = st[3] - st[2]
                st[2] = cy - sy * f
                st[3] = cy + sy * f
                auto = False
        elif k == casui.ZERO:
            ov = [[], None, None]
            if kind == 'implicit':
                st = _ewin(xlo, xhi)
                fit = 3
                have = None
            else:
                st = [float(xlo), float(xhi), ylo, yhi]
                auto = (ylo is None)
