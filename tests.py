# Runs the engine checks, then every CASES entry of every tests_<module>.py
# through the real field parser. A tool with no case fails the suite.
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)) or "."
sys.path.insert(0, HERE)

import caslex
import caseng
import cascalc
import caspoly
import casutil
import plot
plot.run = lambda *a, **k: None
casutil.pick = lambda *a, **k: None
casutil.ask = lambda *a, **k: None

FAILS = []
COUNT = [0]
PENDING = [False]

def check(label, cond, detail=''):
    COUNT[0] += 1
    if not cond:
        FAILS.append(label + ('  [' + str(detail) + ']' if detail != '' else ''))

def flat(lines):
    out = []
    for ln in lines:
        if isinstance(ln, tuple):
            if ln[0] in ('m', 'mw'):
                out.append(caseng.tostr(ln[1]))
            else:
                out.append(str(ln[1]))
        else:
            out.append(str(ln))
    return out

def run_case(tools, label, text, needles, code=''):
    fn = None
    spec = None
    for t in tools:
        if t[0] == label:
            spec = t[1]
            fn = t[2]
    if fn is None:
        check(code + ' ' + label + ': tool exists', False, 'no such tool')
        return
    try:
        vals = casutil.convert(spec, text)
    except ValueError as e:
        check(code + ' ' + label + ' <' + text + '>: parses', False, str(e))
        return
    lines = casutil.call_tool(fn, vals)
    again = casutil.call_tool(fn, vals)
    check(code + ' ' + label + ' <' + text + '>: pure', flat(lines) == flat(again))
    text_out = '\n'.join(flat(lines))
    for nd in needles:
        check(code + ' ' + label + ' <' + text + '>: has ' + repr(nd), nd in text_out,
              text_out.replace('\n', ' | ')[:300])

def module_cases(modname):
    try:
        mod = __import__(modname)
    except Exception as e:
        check(modname + ' imports', False, repr(e))
        return
    tname = 'tests_' + modname
    try:
        tmod = __import__(tname)
        cases = tmod.CASES
    except Exception as e:
        check(tname + ' loads', False, repr(e))
        cases = []
    # ENGINE_PENDING: mark-scheme cases waiting on an engine fix; skipped
    # unless run with --pending
    pending = getattr(tmod, 'ENGINE_PENDING', []) if cases else []
    if PENDING[0]:
        cases = pending
    seen = {}
    for code, title, tools in mod.SECTIONS:
        check(modname + ' section ' + code + ' has tools', len(tools) > 0)
        for label, spec, fn in tools:
            check(modname + ' label fits: ' + label, len(label) <= 24, len(label))
            check(modname + ' spec parses: ' + spec, casutil.fields_of(spec) != [] or spec == '')
            key = code + '/' + label
            check(modname + ' unique label ' + key, key not in seen)
            seen[key] = (tools, code)
    covered = {}
    for c in cases:
        code, label, text, needles = c
        key = code + '/' + label
        if key not in seen:
            check(modname + ' case names a real tool: ' + key, False)
            continue
        covered[key] = True
        run_case(seen[key][0], label, text, needles, code)
    if PENDING[0]:
        return
    for key in seen:
        check(modname + ' has a case for ' + key, key in covered)

def engine():
    def sstr(e):
        return caseng.tostr(caseng.simplify(caslex.parse(e)))
    def ev(e, x=0.0):
        return caseng.evalf(caslex.parse(e), x)
    check('parse i', ev('i*i') == -1)
    check('complex product', ev('(2+3i)(1-i)') == complex(5, 1))
    check('complex division', ev('2i/(1+i)') == complex(1, 1))
    check('sqrt(-4)', ev('sqrt(-4)') == 2j and sstr('sqrt(-4)') == '2i')
    check('sqrt(-12)', sstr('sqrt(-12)') == '2i*sqrt(3)')
    check('mod/arg/conj', ev('mod(3+4i)') == 5 and abs(ev('arg(i)') - 1.5707963) < 1e-6 and ev('conj(2-i)') == complex(2, 1))
    check('re/im', ev('re(2-i)') == 2 and ev('im(2-i)') == -1)
    check('exp(i pi)', abs(ev('exp(i*pi)') + 1) < 1e-9)
    check('(1+i)^8', ev('(1+i)^8') == 16)
    check('(-8)^(1/3) real, as on the calculator', ev('(-8)^(1/3)') == -2 and ev('cbrt(-27)') == -3)
    check('(-8)^(1/2) complex', abs(ev('(-8)^(1/2)') - complex(0, 2.8284271)) < 1e-6)
    check('nCr key 10C4', ev('1/10C4') == 1.0 / 210 and ev('5P2') == 20 and ev('2C4') == 0)
    check('pi symbolic', sstr('pi/4') == 'pi/4' and abs(ev('pi/4') - 0.785398163) < 1e-9)
    check('e symbolic', abs(ev('e^2') - 7.389056) < 1e-5 and sstr('e^x') == 'e^(x)')
    check('exact sin', sstr('sin(pi/3)') == 'sqrt(3)/2')
    check('exact cos', sstr('cos(2pi/3)') == '-1/2')
    check('exact tan', sstr('tan(-pi/6)') == '-sqrt(3)/3' and sstr('tan(pi/4)') == '1')
    check('exact sin 5pi/6', sstr('sin(5pi/6)') == '1/2')
    check('exact cos pi', sstr('cos(pi)') == '-1')
    check('tan pi/2 unfolded', sstr('tan(pi/2)') == 'tan(pi/2)')
    check('non standard angle unfolded', sstr('sin(pi/12)') == 'sin(pi/12)')
    check('surds', sstr('sqrt(8)') == '2*sqrt(2)')
    check('fractions', sstr('2/6') == '1/3')
    check('ln e^2', sstr('ln(e^2)') == '2')
    d = lambda e: caseng.tostr(cascalc.tidy(caseng.diff(caslex.parse(e))))
    it = lambda e: caseng.tostr(cascalc.tidy(cascalc.integ(caslex.parse(e))))
    check('diff e^(2x)', d('e^(2x)') == '2*e^(2*x)')
    check('diff x^3 sin x', d('x^3*sin(x)') == 'cos(x)*x^3+3*sin(x)*x^2')
    check('int e^(3x)', it('e^(3x)') == 'e^(3*x)/3')
    check('int sin(pi x)', it('sin(pi*x)') == '-cos(pi*x)/pi')
    check('int x e^x', it('x*e^x') == 'e^(x)*x-e^(x)')
    check('factor', caseng.tostr(caspoly.factor(caslex.parse('x^2-5x+6'))) == '(x-2)*(x-3)')
    check('exactstr', caseng.exactstr(0.8660254037844386) == 'sqrt(3)/2' and caseng.exactstr(2.0943951023931953) == '2pi/3')
    check('fmt', casutil.fmt(1234.5, 3) == '1230' and casutil.fmt(0.5) == '1/2' and casutil.fmt(complex(2, -3)) == '2-3i')
    check('fmt full', casutil._sf(1.0 / 3, 10) == '0.3333333333')
    check('solve', [round(r, 6) for r in cascalc.solve(caslex.parse('x^2-pi^2'))] == [-3.141593, 3.141593])
    check('render complex', casrender_ok())
    # canonical form added by the CAS engine upgrade
    check('exact rational sum', sstr('1/3+1/6') == '1/2')
    check('decimal to fraction', sstr('0.25') == '1/4')
    check('ordered by degree', sstr('1-2x+3x^2') == '3*x^2-2*x+1')
    check('powers combined', sstr('x^(1/2)*x^(3/2)') == 'x^2')
    check('negative power', sstr('x^(-2)') == '1/x^2')
    check('rational cancelled', sstr('(x^2-1)/(x-1)') == 'x+1')
    check('surd rationalised', sstr('1/sqrt(2)') == 'sqrt(2)/2')
    check('pythagoras', sstr('sin(x)^2+cos(x)^2') == '1')
    check('ln abs printing', caseng.tostr(caslex.parse('ln(abs(x))')) == 'ln(|x|)')
    check('complex exact quotient', sstr('(2+3i)/(1-i)') == '-1/2+5i/2')
    check('modulus rule', sstr('abs(2x)') == '2*|x|')
    check('factorial ratio', sstr('x!/(x-1)!') == 'x')

def casrender_ok():
    import casrender
    box = casrender.build(caslex.parse('(2+3i)/(1-i)'), 0)
    w, a, d = casrender.measure(box)
    return w > 0 and a > 0

MODULES = ['mpure', 'mcalc', 'mstat', 'mmech',
           'fcore', 'fcalc', 'fmech', 'fstat', 'falgo', 'fnum', 'fxpure', 'ffpt']

def cas_engine():
    import tests_cas
    tests_cas.run(check)
    import tests_nat
    tests_nat.run(check)
    import tests_notes
    tests_notes.run(check)
    import tests_pastpapers
    tests_pastpapers.run(check)
    import tests_pastpapers_aqa
    tests_pastpapers_aqa.run(check)
    import tests_tex
    tests_tex.run(check)
    _depth_check()

def _depth_check():
    # a 40-token expression must stay well under the device's 92-frame ceiling
    expr = '(3x^2+2x-1)*(x-4)/(x^2-16)+sin(2x+pi/3)*e^(-x)-sqrt(12)/(1+sqrt(3))'
    tree = caslex.parse(expr)
    check('cas token count', len(caslex.tokenize(expr)) >= 40)
    worst = [0]

    def prof(frame, event, arg):
        if event == 'call':
            d = 0
            f = frame
            while f is not None:
                d += 1
                f = f.f_back
            if d > worst[0]:
                worst[0] = d
        return None

    base = 0
    f = sys._getframe()
    while f is not None:
        base += 1
        f = f.f_back
    sys.setprofile(prof)
    try:
        out = caseng.simplify(tree)
        caseng.tostr(out)
        cascalc.tidy(caseng.diff(tree))
    finally:
        sys.setprofile(None)
    check('cas recursion under 40 frames', worst[0] - base < 40, worst[0] - base)

def plot_engine():
    # implicit graphing: relations in x and y by marching squares, and the Graph parser
    import casui
    def pieces(text):
        got = casui._graph_read(text)
        st = plot._ewin(-16.0, 16.0)
        plot._IC[0] = None
        return plot._isamp(got[1], st)
    def worst(pts, fn):
        w = 0.0
        for p in pts:
            if p is not None:
                e = fn(p[0], p[1])
                w = e if e > w else w
        return w
    c = pieces('x^2+y^2=9')[0]
    check('implicit circle has points', len(c) > 20, len(c))
    check('implicit circle radius', worst(c, lambda x, y: abs((x * x + y * y) ** 0.5 - 3.0)) < 0.05)
    check('implicit circle is one closed piece', None not in c and c[0] == c[len(c) - 1])
    h = pieces('xy=1')[0]
    check('implicit hyperbola has two branches', h.count(None) == 1, h.count(None))
    check('implicit hyperbola on xy=1', worst(h, lambda x, y: abs(x * y - 1.0)) < 0.1)
    v = pieces('x=2')[0]
    check('implicit vertical line', len(v) > 10 and worst(v, lambda x, y: abs(x - 2.0)) < 1e-9)
    a = pieces('xy=0')[0]
    check('implicit saddle: both axes', worst(a, lambda x, y: min(abs(x), abs(y))) < 1e-9
          and len(a) > 20)
    two = pieces('x^2+y^2=9, y=x')
    check('implicit two curves', len(two) == 2 and len(two[0]) > 20 and len(two[1]) > 10)
    check('implicit empty window', pieces('x^2+y^2=-1')[0] == [])
    check('graph: y = g(x)', casui._graph_read('y=x^2')[0] == 'y')
    check('graph: reversed y', casui._graph_read('x^2=y')[0] == 'y')
    check('graph: bare g(x)', casui._graph_read('sin(x)')[0] == 'y')
    check('graph: relation', casui._graph_read('x^2+y^2=9')[0] == 'implicit')
    check('graph: y on both sides', casui._graph_read('y=x+y^2')[0] == 'implicit')
    check('graph: several', len(casui._graph_read('x^2+y^2=9, y=x')[1]) == 2)
    check('graph: unknown letter', str(casui._graph_read('a+y=x')).startswith('unknown'))
    check('graph: unreadable', casui._graph_read('x^') == 'cannot read that')
    check('has_var', plot.has_var(caslex.parse('sin(y)+x'), 'y') and
          not plot.has_var(caslex.parse('sin(x)+2'), 'y'))

def plot_tools():
    # the graph's TOOLS menu: values, intercepts, turning points, integrals, area
    import math
    import plotool
    import casui
    def text(lines):
        return [l for l in lines if isinstance(l, str)]
    def samp(trees, st):
        plot._IC[0] = None
        return plot._isamp(trees, st)
    def close(a, b, tol=1e-6):
        return abs(a - b) <= tol * (1.0 + abs(b))
    cub = caslex.parse('x^3-3x')
    l, m = plotool.y_at(cub, 2.0)
    check('tool y at x', 'y = 2' in text(l) and m == [(2.0, 2)], l)
    l, m = plotool.x_at(cub, 0.0)
    check('tool x at y finds 3 roots', len(m) == 3 and close(m[2][0], math.sqrt(3.0), 1e-6), m)
    l, m = plotool.x_at(caslex.parse('x^2'), 0.0)
    check('tool x at y finds a touching root', len(m) == 1 and close(m[0][0], 0.0), m)
    l, m = plotool.x_at(caslex.parse('x^2'), -1.0)
    check('tool x at y: none', m == [])
    l, m = plotool.intercepts(cub)
    check('tool intercepts', len(m) == 4 and (0.0, 0.0) in m, m)
    l, m = plotool.turns(cub)
    check('tool turning points', len(m) == 2 and close(m[0][0], -1.0, 1e-5) and close(m[0][1], 2.0, 1e-5)
          and close(m[1][1], -2.0, 1e-5) and '(-1, 2)  max' in text(l) and '(1, -2)  min' in text(l), l)
    l, m = plotool.turns(caslex.parse('x^3'))
    check('tool stationary inflection', '(0, 0)  stationary inflection' in text(l), l)
    l, sh = plotool.integral(caslex.parse('x^2'), 0.0, 3.0)
    check('tool integral', 'integral = 9' in text(l) and sh == (0.0, 3.0), l)
    l, sh = plotool.integral(cub, -2.0, 2.0)
    check('tool integral + area below axis', 'integral = 0' in text(l) and 'area = 5' in text(l), l)
    l, sh = plotool.integral(caslex.parse('sin(x)'), 0.0, 3.14159265358979)
    check('tool integral of sin', 'integral = 2' in text(l), l)

    circ = caslex.parse('(x-3)^2+(y+2)^2-16')
    st = plot._ewin(-16.0, 16.0)
    ch = samp([circ], st)[0]
    l, m = plotool.im_y_at(circ, 3.0)
    check('tool implicit y at x', len(m) == 2 and close(m[0][1], -6.0, 1e-5) and close(m[1][1], 2.0, 1e-5), m)
    l, m = plotool.im_y_at(circ, 7.0)
    check('tool implicit y at a tangent', len(m) == 1 and close(m[0][1], -2.0, 1e-5), m)
    l, m = plotool.im_y_at(circ, 9.0)
    check('tool implicit y at x: none', m == [])
    l, m = plotool.im_x_at(circ, -2.0)
    check('tool implicit x at y', len(m) == 2 and close(m[0][0], -1.0, 1e-5) and close(m[1][0], 7.0, 1e-5), m)
    l, m = plotool.im_turns(circ, ch, st)
    pts = sorted([(round(p[0], 6), round(p[1], 6)) for p in m])
    check('tool implicit turning points', pts == [(-1.0, -2.0), (3.0, -6.0), (3.0, 2.0), (7.0, -2.0)], pts)
    check('tool implicit turning labels', '(3, 2)  max' in text(l) and '(3, -6)  min' in text(l)
          and '(7, -2)  rightmost' in text(l), l)
    l, m = plotool.im_area(circ, ch)
    t = text(l)
    check('tool circle area', 'area = 50.3' in t and 'perimeter = 25.1' in t and 'centre (3, -2)' in t, t)
    ell = caslex.parse('x^2/9+y^2/4-1')
    l, m = plotool.im_area(ell, samp([ell], st)[0])
    check('tool ellipse area and centre', 'area = 18.8' in text(l) and 'centre (0, 0)' in text(l), text(l))
    dia = caslex.parse('abs(x)+abs(y)-1')
    w3 = plot._ewin(-3.0, 3.0)
    l, m = plotool.im_area(dia, samp([dia], w3)[0])
    check('tool diamond area is exact', 'area = 2' in text(l) and 'perimeter = 5.66' in text(l), text(l))
    l, m = plotool.im_turns(dia, samp([dia], w3)[0], w3)
    check('tool diamond corners', len(m) == 4, m)
    hyp = caslex.parse('x*y-1')
    hc = samp([hyp], st)[0]
    check('tool hyperbola: no turning points', plotool.im_turns(hyp, hc, st)[1] == [])
    check('tool hyperbola: no closed curve', plotool.im_area(hyp, hc)[1] == [])
    hl = caslex.parse('y-3')
    check('tool horizontal line: no turning points', plotool.im_turns(hl, samp([hl], st)[0], st)[1] == [])

    # the menu itself, with scripted choices and inputs
    shown = []
    picks = [3, 4, -1]
    asks = [[1.0, 2.0]]
    om, oa, orr = casui.menu, casutil.ask, casui.result
    casui.menu = lambda *a, **k: picks.pop(0)
    casutil.ask = lambda *a, **k: asks.pop(0) if asks else None
    casui.result = lambda label, head, lines: shown.append((label, head, lines))
    try:
        ov = plotool.run('y', [cub], 0, [-4.0, 4.0, -4.0, 4.0], [[]], [[], None, None])
    finally:
        casui.menu, casutil.ask, casui.result = om, oa, orr
    check('tool menu: turning points then integral', [x[0] for x in shown] == ['turning points', 'integral a..b'], shown)
    check('tool menu overlay', ov[1] == (1.0, 2.0) and ov[2] == cub and ov[0] == [], ov)

if __name__ == '__main__':
    only = [a for a in sys.argv[1:] if a != '--pending']
    if '--pending' in sys.argv:
        # only the ENGINE_PENDING cases: see which engine fixes have landed
        PENDING[0] = True
        for mname in (only or MODULES):
            module_cases(mname)
        for f in FAILS:
            print('PENDING  ' + f)
        print(str(COUNT[0]) + ' pending checks, ' + str(len(FAILS)) +
              ' still failing')
        sys.exit(0)
    engine()
    cas_engine()
    plot_engine()
    plot_tools()
    for mname in (only or MODULES):
        module_cases(mname)
    for f in FAILS:
        print('FAIL  ' + f)
    print(str(COUNT[0]) + ' checks, ' + str(len(FAILS)) + ' failures')
    sys.exit(1 if FAILS else 0)
