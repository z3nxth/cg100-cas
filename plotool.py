# Graph tools behind the TOOLS key of plot.py: y at x, x at y, intercepts, turning points,
# integrals and area. Each worker returns (lines for casui.result, what to draw on the graph).
import math
import casui
import casutil
import cascalc
import caseng
import casalg
import plot

LABELS_Y = ['y at x', 'x at y', 'intercepts', 'turning points', 'integral a..b']
LABELS_I = ['y at x', 'x at y', 'turning points', 'area enclosed']
_SEL = [0]

def _val(t, var, r):
    if var == 'x':
        return casutil.evx(t, r)
    return casutil.evx(t, 0.0, {'y': r})

def _near(roots, r):
    for q in roots:
        if abs(q - r) < 1e-6 * (1.0 + abs(r)):
            return True
    return False

def _solve(t, var):
    # roots by sign change, plus any place the curve only touches zero (a double root)
    roots = cascalc.solve(t, var=var, deg=casutil.DEG, wide=True)
    try:
        d = casui._tidy(caseng.diff(t, var))
        for r in cascalc.solve(d, var=var, deg=casutil.DEG, wide=True):
            v = _val(t, var, r)
            if v is not None and abs(v) < 1e-9 and not _near(roots, r):
                roots.append(r)
    except Exception:
        pass
    roots.sort()
    return roots

def _rng(var):
    return ('w', cascalc.range_str().replace('x', var))

def _list(roots):
    return ', '.join([casutil.fmt(r) for r in roots])

# ---- y = f(x) --------------------------------------------------------------------------

def y_at(tree, x):
    try:
        y = casutil.ev(tree, x)
    except ValueError as e:
        return [('!', str(e))], []
    if isinstance(y, complex):
        return [('!', 'not real at that x')], []
    return ['y = ' + casutil.fmt(y), ('w', 'at x = ' + casutil.fmt(x))], [(x, y)]

def x_at(tree, k):
    roots = _solve(('-', tree, ('n', k)), 'x')
    if not roots:
        return [('!', 'no x gives that y'), ('w', cascalc.range_str())], []
    return ['x = ' + _list(roots), ('w', 'where f(x) = ' + casutil.fmt(k)),
            ('w', cascalc.range_str())], [(r, k) for r in roots]

def intercepts(tree):
    roots = _solve(tree, 'x')
    lines = []
    marks = []
    if roots:
        lines.append('x = ' + _list(roots))
        marks = [(r, 0.0) for r in roots]
    else:
        lines.append(('!', 'no x-intercepts found'))
    y0 = casutil.evx(tree, 0.0)
    if y0 is None:
        lines.append(('w', 'no y-intercept: f(0) is undefined'))
    else:
        lines.append('y = ' + casutil.fmt(y0) + ' at x = 0')
        marks.append((0.0, y0))
    lines.append(('w', cascalc.range_str()))
    return lines, marks

def turns(tree):
    d1 = casui._tidy(caseng.diff(tree))
    roots = _solve(d1, 'x')
    if not roots:
        return [('!', 'no stationary points found'), ('w', cascalc.range_str())], []
    lines = []
    marks = []
    for r in roots:
        y = casutil.evx(tree, r)
        e = 1e-4 * (1.0 + abs(r))
        g1 = casutil.evx(d1, r - e)
        g2 = casutil.evx(d1, r + e)
        if y is None or g1 is None or g2 is None:
            continue
        if g1 < 0 < g2:
            kind = 'min'
        elif g1 > 0 > g2:
            kind = 'max'
        else:
            kind = 'stationary inflection'
        lines.append('(' + casutil.fmt(r) + ', ' + casutil.fmt(y) + ')  ' + kind)
        marks.append((r, y))
    lines.append(('mw', d1))
    lines.append(('w', cascalc.range_str()))
    return lines, marks

def integral(tree, a, b):
    # -> lines, (lo, hi) to shade; area counts the part below the axis as positive
    if a == b:
        return ['integral = 0'], (a, b)
    lo = ('n', a)
    hi = ('n', b)
    lines = []
    try:
        ex = cascalc.defint_exact(tree, lo, hi)
    except ValueError as e:
        return [('!', str(e))], None
    except Exception:
        ex = None
    if ex is not None:
        lines.append(('m', ex))
        try:
            d = casutil.ev(ex)
            if not isinstance(d, complex):
                lines.append('integral = ' + casutil.sf3(d))
        except ValueError:
            pass
    else:
        v = cascalc.defint(tree, a, b, casutil.DEG)
        if v is None:
            return [('!', 'cannot evaluate over that range')], None
        lines.append('integral = ' + casutil.fmt(v))
        lines.append(('!', 'numeric (Simpson) - no exact antiderivative'))
    p = a if a < b else b
    q = b if a < b else a
    cuts = [r for r in cascalc.solve(tree, deg=casutil.DEG, wide=True) if p < r < q]
    if cuts:
        pts = [p] + cuts + [q]
        tot = 0.0
        i = 0
        while i < len(pts) - 1:
            s = cascalc.defint(tree, pts[i], pts[i + 1], casutil.DEG)
            if s is None:
                tot = None
                break
            tot += abs(s)
            i += 1
        if tot is not None:
            lines.append('area = ' + casutil.sf3(tot))
            lines.append(('w', 'area between the curve and the x-axis'))
    lines.append(('w', 'from ' + casutil.fmt(a) + ' to ' + casutil.fmt(b)))
    return lines, (p, q)

# ---- relations f(x, y) = 0 -----------------------------------------------------------------

def im_y_at(tree, x0):
    roots = _solve(casalg.subst_exact(tree, 'x', ('n', x0)), 'y')
    if not roots:
        return [('!', 'the curve has no point at that x'), _rng('y')], []
    return ['y = ' + _list(roots), ('w', 'at x = ' + casutil.fmt(x0)),
            _rng('y')], [(x0, r) for r in roots]

def im_x_at(tree, y0):
    roots = _solve(casalg.subst_exact(tree, 'y', ('n', y0)), 'x')
    if not roots:
        return [('!', 'the curve has no point at that y'), _rng('x')], []
    return ['x = ' + _list(roots), ('w', 'at y = ' + casutil.fmt(y0)),
            _rng('x')], [(r, y0) for r in roots]

def _runs(chains):
    # split a point list at its gaps; a run that ends where it began is a closed loop
    out = []
    cur = []
    for p in chains:
        if p is None:
            if cur:
                out.append(cur)
            cur = []
        else:
            cur.append(p)
    if cur:
        out.append(cur)
    return [_dedupe(r) for r in out]

def _dedupe(run):
    closed = len(run) > 3 and run[0] == run[len(run) - 1]
    out = [run[0]]
    for p in run[1:]:
        q = out[len(out) - 1]
        if abs(p[0] - q[0]) + abs(p[1] - q[1]) > 1e-9 * (1.0 + abs(p[0]) + abs(p[1])):
            out.append(p)
    if closed and out[len(out) - 1] != out[0]:
        out.append(out[0])
    return out

def _seeds(chains):
    # sampled highest / lowest / rightmost / leftmost points of each piece
    out = []
    for run in _runs(chains):
        closed = len(run) > 3 and run[0] == run[len(run) - 1]
        if closed:
            run = run[:len(run) - 1]
        n = len(run)
        i = 0 if closed else 1
        end = n if closed else n - 1
        while i < end:
            p = run[(i - 1) % n]
            c = run[i]
            q = run[(i + 1) % n]
            for ax in (1, 0):
                tol = 1e-9 * (1.0 + abs(c[ax]))
                if c[ax] > p[ax] + tol and c[ax] >= q[ax] - tol:
                    out.append((c[0], c[1], 'max' if ax == 1 else 'rightmost', ax))
                elif c[ax] < p[ax] - tol and c[ax] <= q[ax] + tol:
                    out.append((c[0], c[1], 'min' if ax == 1 else 'leftmost', ax))
            i += 1
    return out

def _newton(P, x, y, ax, lim):
    # f = 0 together with f_x = 0 (ax 1, level tangent) or f_y = 0 (ax 0, vertical tangent)
    tree, fx, fy, fxx, fxy, fyy = P
    x0 = x
    y0 = y
    i = 0
    while i < 40:
        env = {'y': y}
        f = casutil.evx(tree, x, env)
        gx = casutil.evx(fx, x, env)
        gy = casutil.evx(fy, x, env)
        if ax == 1:
            g = gx
            a = casutil.evx(fxx, x, env)
            b = casutil.evx(fxy, x, env)
        else:
            g = gy
            a = casutil.evx(fxy, x, env)
            b = casutil.evx(fyy, x, env)
        if f is None or gx is None or gy is None or a is None or b is None:
            return None
        det = gx * b - gy * a
        if det == 0:
            return None
        dx = (-f * b + gy * g) / det
        dy = (-gx * g + a * f) / det
        x += dx
        y += dy
        if abs(dx) + abs(dy) < 1e-13 * (1.0 + abs(x) + abs(y)):
            if abs(x - x0) < lim and abs(y - y0) < lim:
                return (x, y)
            return None
        i += 1
    return None

def im_turns(tree, chains, st):
    # where the curve has a level or a vertical tangent, among the pieces in view
    seeds = _seeds(chains)
    if not seeds:
        return [('!', 'no turning points in view'), ('w', 'zoom out to see all of the curve')], []
    fx = caseng.diff(tree, 'x')
    fy = caseng.diff(tree, 'y')
    P = (tree, fx, fy, caseng.diff(fx, 'x'), caseng.diff(fx, 'y'), caseng.diff(fy, 'y'))
    lim = 3.0 * (st[1] - st[0]) / plot.GX
    found = []
    rough = False
    for sd in seeds:
        r = _newton(P, sd[0], sd[1], sd[3], lim)
        if r is None:
            r = (sd[0], sd[1])
            rough = True
        dup = False
        for q in found:
            if q[2] == sd[2] and abs(q[0] - r[0]) + abs(q[1] - r[1]) < 1e-6 * (1.0 + abs(r[0]) + abs(r[1])):
                dup = True
        if not dup:
            found.append((r[0], r[1], sd[2]))
    found.sort()
    lines = []
    marks = []
    for q in found:
        lines.append('(' + casutil.fmt(q[0]) + ', ' + casutil.fmt(q[1]) + ')  ' + q[2])
        marks.append((q[0], q[1]))
    lines.append(('w', 'max/min: dy/dx = 0.  left/right: vertical tangent'))
    if rough:
        lines.append(('w', 'a corner or flat spot is only approximate'))
    return lines, marks

def _poly(run):
    # area, centre and perimeter of a closed polyline. Chords of a smooth curve fall
    # short of it, so each smooth edge gets the circular-arc correction (k L^3 / 12 for
    # the area, L (kL)^2 / 24 for the length); corners are left as they are.
    n = len(run) - 1
    a = 0.0
    cx = 0.0
    cy = 0.0
    per = 0.0
    i = 0
    while i < n:
        x0 = run[i][0]
        y0 = run[i][1]
        x1 = run[i + 1][0]
        y1 = run[i + 1][1]
        c = x0 * y1 - x1 * y0
        a += c
        cx += (x0 + x1) * c
        cy += (y0 + y1) * c
        per += math.sqrt((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0))
        i += 1
    a /= 2.0
    if a == 0:
        return None
    sg = 1.0 if a > 0 else -1.0
    ks = []
    i = 0
    while i < n:
        p = run[(i - 1) % n]
        q = run[i]
        r = run[(i + 1) % n]
        ux = q[0] - p[0]
        uy = q[1] - p[1]
        vx = r[0] - q[0]
        vy = r[1] - q[1]
        cr = ux * vy - uy * vx
        lu = math.sqrt(ux * ux + uy * uy)
        lv = math.sqrt(vx * vx + vy * vy)
        lw = math.sqrt((r[0] - p[0]) * (r[0] - p[0]) + (r[1] - p[1]) * (r[1] - p[1]))
        if lu * lv * lw == 0 or abs(math.atan2(cr, ux * vx + uy * vy)) > 0.5:
            ks.append(None)
        else:
            ks.append(2.0 * cr / (lu * lv * lw))
        i += 1
    corr = 0.0
    pcorr = 0.0
    i = 0
    while i < n:
        k0 = ks[i]
        k1 = ks[(i + 1) % n]
        if k0 is not None and k1 is not None:
            x0 = run[i][0]
            y0 = run[i][1]
            L = math.sqrt((run[i + 1][0] - x0) ** 2 + (run[i + 1][1] - y0) ** 2)
            k = (k0 + k1) / 2.0
            corr += sg * k * L * L * L / 12.0
            pcorr += L * (k * L) * (k * L) / 24.0
        i += 1
    return (abs(a) + corr, cx / (6.0 * a), cy / (6.0 * a), per + pcorr)

def _box(run):
    xs = [p[0] for p in run]
    ys = [p[1] for p in run]
    return (min(xs), max(xs), min(ys), max(ys))

def _refine(tree, run):
    # sample the loop again on a fine square window around it, for a better polygon
    b = _box(run)
    cx = (b[0] + b[1]) / 2.0
    cy = (b[2] + b[3]) / 2.0
    half = 0.5 * max(b[1] - b[0], b[3] - b[2]) * 1.1 + 1e-9
    st = [cx - half, cx + half, cy - half, cy + half]
    plot._IC[0] = None
    try:
        got = plot._isamp([tree], st)[0]
    finally:
        plot._IC[0] = None
        plot._IC[1] = []
    best = None
    bd = None
    for r in _runs(got):
        if len(r) > 3 and r[0] == r[len(r) - 1]:
            rb = _box(r)
            d = abs((rb[0] + rb[1]) / 2.0 - cx) + abs((rb[2] + rb[3]) / 2.0 - cy)
            if bd is None or d < bd:
                best = r
                bd = d
    if best is not None and bd < half * 0.25:
        return _project(tree, best, 2.0 * half / plot.GX)
    return run

def _project(tree, run, h):
    # move each vertex onto the curve (linear interpolation leaves it a hair inside or out)
    fx = caseng.diff(tree, 'x')
    fy = caseng.diff(tree, 'y')
    out = []
    for p in run[:len(run) - 1]:
        x = p[0]
        y = p[1]
        i = 0
        while i < 3:
            env = {'y': y}
            f = casutil.evx(tree, x, env)
            gx = casutil.evx(fx, x, env)
            gy = casutil.evx(fy, x, env)
            if f is None or gx is None or gy is None or gx * gx + gy * gy == 0:
                break
            t = f / (gx * gx + gy * gy)
            nx = x - t * gx
            ny = y - t * gy
            if abs(nx - p[0]) + abs(ny - p[1]) > 0.5 * h:
                break
            x = nx
            y = ny
            i += 1
        out.append((x, y))
    out.append(out[0])
    return out

def im_area(tree, chains):
    loops = []
    for run in _runs(chains):
        if len(run) > 3 and run[0] == run[len(run) - 1]:
            loops.append(run)
    if not loops:
        return [('!', 'no closed curve in view'), ('w', 'zoom out so the whole curve shows')], []
    lines = []
    marks = []
    n = 0
    for run in loops[:4]:
        n += 1
        r = _poly(_refine(tree, run))
        if r is None:
            continue
        if len(loops) > 1:
            lines.append(('w', 'loop ' + str(n)))
        lines.append('area = ' + casutil.sf3(r[0]))
        lines.append('perimeter = ' + casutil.sf3(r[3]))
        eps = 1e-9 * (1.0 + r[0])
        mx = 0.0 if abs(r[1]) < eps else r[1]
        my = 0.0 if abs(r[2]) < eps else r[2]
        lines.append('centre (' + casutil.sf3(mx) + ', ' + casutil.sf3(my) + ')')
        marks.append((mx, my))
    lines.append(('w', 'approximate: from the plotted outline'))
    return lines, marks

# ---- the menu -------------------------------------------------------------------------------

def _work(kind, label, tree, chains, st):
    # -> (lines, marks, shade) or None when the person backs out of an input
    if label == 'y at x':
        v = casutil.ask('x', 'y at x =')
        if v is None:
            return None
        r = y_at(tree, v[0]) if kind == 'y' else im_y_at(tree, v[0])
        return r[0], r[1], None
    if label == 'x at y':
        v = casutil.ask('y', 'x at y =')
        if v is None:
            return None
        r = x_at(tree, v[0]) if kind == 'y' else im_x_at(tree, v[0])
        return r[0], r[1], None
    if label == 'integral a..b':
        v = casutil.ask('a,b', 'limits')
        if v is None:
            return None
        r = integral(tree, v[0], v[1])
        return r[0], [], r[1]
    casui.busy()
    if label == 'intercepts':
        r = intercepts(tree)
    elif label == 'turning points':
        r = turns(tree) if kind == 'y' else im_turns(tree, chains, st)
    else:
        r = im_area(tree, chains)
    return r[0], r[1], None

def run(kind, curves, tc, st, samps, ov):
    # the graph's TOOLS menu; -> the overlay [marks, shade, tree] plot.py draws
    labels = LABELS_Y if kind == 'y' else LABELS_I
    tree = curves[tc % len(curves)]
    chains = samps[tc % len(samps)] if kind == 'implicit' else None
    head = ('f(x) = ' if kind == 'y' else 'f(x, y) = ') + caseng.tostr(tree)
    if _SEL[0] >= len(labels):
        _SEL[0] = 0
    while True:
        op = casui.menu('Graph tools', labels, _SEL[0])
        if op < 0:
            return ov
        _SEL[0] = op
        try:
            got = _work(kind, labels[op], tree, chains, st)
        except ValueError as e:
            got = ([('!', str(e))], [], None)
        except Exception as e:
            got = ([('!', 'error: ' + str(e))], [], None)
        if got is None:
            continue
        ov = [got[1], got[2], tree if kind == 'y' else None]
        casui.result(labels[op], head, got[0])
