import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes

x, y, t, k, a_, b_, p_, h_ = sp.symbols('x y t k a b p h')
R, pi, E, ln = sp.Rational, sp.pi, sp.E, sp.log
oo = sp.oo
F_ = lambda v: mp.mpf(str(v))
LT, GT, LE = '&lt;', '&gt;', r'\leq '
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
lam = lambda e, v=x: sp.lambdify(v, e, 'mpmath')


def eqn_line(m, c, l=1):
    return f'y={lin([(m, "x"), (c, "")])}'


def tidy(e):
    if not e.is_Add:
        return tx(e)
    neg = lambda u: bool(u.could_extract_minus_sign())
    poly = lambda u: bool(u.is_polynomial(x))
    ts = sorted(e.args, key=lambda u: (neg(u) or poly(u), neg(u), int(sp.degree(u, x)) if poly(u) else -1 if not neg(u) else 9, -float(abs(u.subs(x, R(1, 9))))))
    s = ''.join(tx(u) if i == 0 or neg(u) else '+' + tx(u) for i, u in enumerate(ts))
    return s


def zeros(f, a, b, n=400):
    pts = [mp.mpf(a) + (mp.mpf(b)-a)*i/n for i in range(n+1)]
    v = [f(p) for p in pts]
    need(all(abs(u) > 1e-12 for u in v))
    return [root(f, pts[i], pts[i+1]) for i in range(n) if v[i]*v[i+1] < 0]


@family('calc.tangents', 'Tangents and normals', {'normal_triangle': ['SL5.4', 'SL5.6', 'SL2.1'], 'through_point': ['SL5.4', 'SL5.3', 'SL2.7'], 'unknown_constants': ['SL5.4', 'SL5.3', 'AHL1.16']}, (1,), 'A', {'normal_triangle': 3, 'through_point': 4, 'unknown_constants': 3}, points='PQABO')
def tangents(q, r, route):
    if route == 'normal_triangle':
        a, b, c = r.int(1, 4), r.nz(-3, 4), r.nz(-3, 4)
        f, x0 = r.choice([(a*ln(x) + b*x, 1), (sp.exp(a*x) + b*x, 0), (a*x**2 + b*x + c, r.nz(-2, 2)), (sp.sqrt(a*x + b*b), 0), (R(a)/x + b*x, r.choice([1, -1, 2])), (x*ln(x) + c, 1), ((x + c)*sp.exp(x), 0), (sp.sin(a*x) + c, 0), (a/(x + abs(b)), 0)])
        y0, m = sp.simplify(f.subs(x, x0)), sp.simplify(sp.diff(f, x).subs(x, x0))
        need(m.is_rational and m not in (0,) and y0.is_rational and max(abs(m.p), m.q) <= 9)
        kind = r.choice(['tangent', 'normal'])
        M = m if kind == 'tangent' else -1/m
        C = y0 - M*x0
        need(C != 0 and C.q <= 9 and M.q <= 9)
        d = sp.diff(f, x)
        q.stem = f'<p>Consider the curve $y={q.g("f", f)}$. The point $P$ on the curve has $x$-coordinate ${q.g("x0", sp.Integer(x0))}$.</p>'
        A = q.part(f'<p>Find the equation of the {kind} to the curve at $P$, giving your answer in the form $y=mx+c$.</p>', 5)
        A.ans('eqn', y - M*x - C, eqn_line(M, C)).step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={tx(d)}$', 'A1', (sp.diff(f, x), d)).step(f'gradient of the tangent at $P$ is ${tx(m)}$', '(A1)', (d.subs(x, x0), m))
        if kind == 'normal':
            A.step(f'gradient of the normal is ${tx(M)}$', '(M1)', (m*M, -1)).step(f'$P$ has $y$-coordinate ${tx(y0)}$', '(A1)', (f.subs(x, x0), y0)).step(f'${eqn_line(M, C)}$', 'A1').slip(y - m*x - (y0 - m*x0), 'You found the tangent. The normal has gradient −1/m.')
        else:
            A.step(f'$P$ has $y$-coordinate ${tx(y0)}$', '(A1)', (f.subs(x, x0), y0)).step(f'attempt to use the point and the gradient', 'M1').step(f'${eqn_line(M, C)}$', 'A1').slip(y + x/m - (y0 + x0/m), 'You found the normal. The tangent has the gradient of the curve.')
        A.note('Differentiate, substitute x to get a gradient, find y at the point, then write the line.')
        xi = -C/M
        ar = sp.Abs(xi*C)/2
        B = q.part(f'<p>This {kind} meets the coordinate axes at $A$ and $B$. Find the area of triangle $OAB$, where $O$ is the origin.</p>', 3).ans('value', ar)
        B.step('attempt to find the axis intercepts', '(M1)').step(f'$\\left({tx(xi)},\\,0\\right)$ and $\\left(0,\\,{tx(C)}\\right)$', 'A1', (M*xi + C, 0)).step(f'area $={tx(ar)}$', 'A1').slip(2*ar, 'You left out the ½ in the area of a triangle.').note('Put x = 0 and y = 0 in the equation of the line. Lengths are positive.')
    elif route == 'through_point':
        a, b, c = r.choice([1, 1, 2, -1]), r.int(-5, 5), r.int(-6, 8)
        f = a*x**2 + b*x + c
        u, w = sorted([r.int(-5, 5), r.int(-5, 5)])
        need(u < w and (u + w) % 2 == 0)
        X, Y = R(u+w, 2), a*u*w + b*R(u+w, 2) + c
        q.stem = f'<p>Consider the curve $y={q.g("f", f)}$. Two tangents to the curve pass through the point $Q({q.g("X", X)},\\,{q.g("Y", Y)})$.</p>'
        d = sp.diff(f, x)
        A = q.part('<p>The curve has a tangent at the point where $x=p$. Show that the $y$-intercept of this tangent is $' + q.g('yi', c - a*p_**2) + '$.</p>', 3).proof()
        A.step(f'gradient is ${tx(d.subs(x, p_))}$', 'A1').step(f'$y-\\left({tx(f.subs(x, p_))}\\right)=\\left({tx(d.subs(x, p_))}\\right)(x-p)$', 'M1').step(f'when $x=0$: $y={tx(f.subs(x, p_))}-p\\left({tx(d.subs(x, p_))}\\right)$', 'A1', (sp.expand(f.subs(x, p_) - p_*d.subs(x, p_)), c - a*p_**2)).step(f'$={tx(c - a*p_**2)}$', 'AG')
        A.note('Treat p as a number: gradient at p, point at p, equation of the line, then put x = 0.')
        qd = sp.expand((x-u)*(x-w)).subs(x, p_)
        B = q.part('<p>Find the $x$-coordinates of the two points where these tangents touch the curve.</p>', 4)
        st = f'p={u},\\;p={w}'
        B.ans('set', [sp.Integer(u), sp.Integer(w)], st).step(f'${tx(Y)}=\\left({tx(d.subs(x, p_))}\\right)\\left({tx(X)}\\right){signed(c)}{signed(-a*p_**2)}$', 'M1A1', (sp.expand(d.subs(x, p_)*X + c - a*p_**2 - Y), sp.expand(-a*qd))).step(f'${tx(qd)}=0$', 'A1').step(f'${st}$', 'A1').slip([X], 'Q is not on the curve, so its x-coordinate is not a point of contact.')
        B.note('Q lies on the tangent, not on the curve. Put its coordinates into the equation of the tangent at x = p and solve for p.')
    else:
        a, b = r.nz(-4, 5), r.nz(-6, 6)
        kind = r.choice(['recip', 'cubic', 'sqrt'])
        x0 = r.choice([1, 2, -1, -2]) if kind != 'sqrt' else r.choice([1, 4, 9])
        g1, g2, t1, t2 = {'recip': (x**2, 1/x, 'ax^{2}', r'\frac{b}{x}'), 'cubic': (x**3, x, 'ax^{3}', 'bx'), 'sqrt': (sp.sqrt(x), x, r'a\sqrt{x}', 'bx')}[kind]
        f = a*g1 + b*g2
        y0, m = f.subs(x, x0), sp.diff(f, x).subs(x, x0)
        need(sp.sympify(m).is_rational and m != 0)
        M = m
        C = y0 - m*x0
        need(C != 0 and sp.sympify(C).q <= 4 and sp.sympify(m).q <= 4 and abs(C) < 60)
        D = sp.Matrix([[g1.subs(x, x0), g2.subs(x, x0)], [sp.diff(g1, x).subs(x, x0), sp.diff(g2, x).subs(x, x0)]])
        need(D.det() != 0)
        q.stem = f'<p>The curve $y={q.g("f", a_*g1 + b_*g2, t1+"+"+t2)}$, where $a$ and $b$ are constants, has tangent $y={q.g("T", M*x + C, lin([(M, "x"), (C, "")]))}$ at the point where $x={q.g("x0", sp.Integer(x0))}$.</p>'
        A = q.part('<p>Write down the $y$-coordinate of this point and the gradient of the curve there.</p>', 2).ans('tuple', (sp.sympify(y0), sp.sympify(m)), f'y={tx(y0)},\\;m={tx(m)}', names=('y', 'm')).step(f'$y={tx(y0)},\\;m={tx(m)}$', 'A1A1').note('The point lies on the tangent, so use the line for y. The gradient of the curve there equals the gradient of the line.')
        B = q.part('<p>Find the value of $a$ and the value of $b$.</p>', 5)
        at = f'a={a},\\;b={b}'
        e1 = lin([(D[0, 0], 'a'), (D[0, 1], 'b')])
        e2 = lin([(D[1, 0], 'a'), (D[1, 1], 'b')])
        B.ans('tuple', (sp.Integer(a), sp.Integer(b)), at, names=('a', 'b')).step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={tx(sp.diff(a_*g1 + b_*g2, x))}$', 'A1').step(f'${e1}={tx(y0)}$', 'A1', (D[0, 0]*a + D[0, 1]*b, y0)).step(f'${e2}={tx(m)}$', 'A1', (D[1, 0]*a + D[1, 1]*b, m)).step('attempt to solve the two equations', 'M1').step(f'${at}$', 'A1').note('Two unknowns need two facts: the curve passes through the point, and its gradient there equals that of the tangent.')


@family('calc.behaviour', 'Behaviour of functions', {'stationary_points': ['SL5.8', 'SL5.7', 'SL5.6'], 'derivative_graph': ['SL5.2', 'SL5.7', 'SL5.11', 'SL5.5'], 'always_increasing': ['SL5.2', 'SL5.3', 'SL2.7']}, (1,), 'A', {'stationary_points': 3, 'derivative_graph': 4, 'always_increasing': 4}, points='')
def behaviour(q, r, route):
    if route == 'stationary_points':
        kind = r.choice(['exp', 'log', 'cubic', 'rational'])
        a, b = r.int(1, 4), r.nz(-3, 4)
        if kind == 'exp':
            c = r.choice([-3, -2, -1, 1, 2, 3])
            f, ft, lo = (x + b)*sp.exp(c*x), rf'\left(x{signed(b)}\right)\mathrm{{e}}^{{{tx(c*x)}}}', None
        elif kind == 'log':
            nn = r.choice([1, 2, 3])
            f, ft, lo = x**nn*ln(x), None, 0
        elif kind == 'cubic':
            u, v = sorted([r.int(-4, 4), r.int(-4, 4)])
            need(u < v and (u + v) % 2 == 0)
            f, ft, lo = sp.expand(sp.integrate(3*(x-u)*(x-v), x)) + r.int(-5, 9), None, None
        else:
            f, ft, lo = a*x + R(r.int(1, 5)**2*a)/x, None, 0
        if kind == 'cubic':
            f = sp.expand(f)
        d, d2 = sp.simplify(sp.diff(f, x)), sp.simplify(sp.diff(f, x, 2))
        st = [s for s in sp.solve(d, x) if s.is_real and (lo is None or s > lo)]
        need(st)
        dom = 'x\\in\\mathbb{R}' if lo is None else f'x>{S("0")}'
        q.stem = f'<p>Consider $f(x)={q.g("f", f, ft or tx(f))}$, where ${dom}$.</p>'
        ys = [sp.simplify(f.subs(x, s)) for s in st]
        A = q.part(f'<p>Find the coordinates of the {"stationary point" if len(st) == 1 else "stationary points"} of the graph of $f$.</p>', 4)
        for s, w in zip(st, ys):
            A.ans('tuple', (s, w), rf'\left({tx(s)},\,{tx(w)}\right)')
        dd = sp.diff(f, x)
        A.step("attempt to differentiate", 'M1').step(f"$f'(x)={tx(sp.factor(dd) if kind in ('exp', 'cubic') else dd)}$", 'A1', (dd, sp.diff(f, x))).step(f"$f'(x)=0$ gives $x={',;x='.join(tx(s) for s in st).replace(',;', ',' + chr(92) + ';')}$", 'A1', *[(dd.subs(x, s), 0) for s in st]).step(' and '.join(rf'$\left({tx(s)},\,{tx(w)}\right)$' for s, w in zip(st, ys)), 'A1')
        A.note('Solve f′(x) = 0, then put each x into f(x) to get the y-coordinate, not into f′(x).')
        s = st[0] if len(st) == 1 else r.choice(st)
        sg = d2.subs(x, s)
        need(sg != 0)
        nat = 'minimum' if sg > 0 else 'maximum'
        which = '' if len(st) == 1 else f' at which $x={S(tx(s))}$'
        B = q.part(f'<p>Determine whether the stationary point{which} is a local maximum or a local minimum. Justify your answer.</p>', 2).proof()
        B.step(f"$f''(x)={tx(d2)}$, so $f''\\left({tx(s)}\\right)={tx(sp.simplify(sg))}{GT if sg > 0 else LT}0$", 'M1', (sp.diff(f, x, 2).subs(x, s), sg)).step(f'local {nat}', 'R1', (sg > 0) == (nat == 'minimum')).note('Second derivative at the point: positive means minimum, negative means maximum. Write down its sign.')
        inf = [u for u in sp.solve(d2, x) if u.is_real and (lo is None or u > lo)]
        if inf:
            need(len(inf) == 1)
            C = q.part('<p>Find the $x$-coordinate of the point of inflexion of the graph of $f$.</p>', 2).ans('value', inf[0], 'x='+tx(inf[0])).step(f"$f''(x)=0$", '(M1)').step(f'$x={tx(inf[0])}$', 'A1', (d2.subs(x, inf[0]), 0)).slip(st[0], 'That is where f′(x) = 0. A point of inflexion needs f″(x) = 0.')
            C.note('Point of inflexion: f″(x) = 0 and the sign of f″ changes there.')
    elif route == 'derivative_graph':
        a, b, c = 0, r.int(2, 4), r.int(5, 8)
        A1, A2 = r.int(3, 14), r.int(2, 12)
        need(A1 != A2)
        f0 = r.nz(-6, 9)
        sg = r.choice([1, -1])
        pk = lambda lo, hi: (lo + hi)/2
        g = lambda v: sg*(A1*1.5/b*(1 - ((v - b/2)/(b/2))**2) if v <= b else -A2*1.5/(c-b)*(1 - ((v - (b+c)/2)/((c-b)/2))**2))
        H1, H2 = A1*1.5/b, A2*1.5/(c-b)
        top, bot = (H1, H2) if sg > 0 else (H2, H1)
        ax = Axes(-.6, c + .8, -bot*1.35, top*1.35, w=350, h=230)
        ax.shade(g, 0, b).shade(g, b, c).plot(g, 0, c).xtick(b, str(b), dx=-9 if sg > 0 else 9).xtick(c, str(c), dx=9)
        ax.label(b/2, sg*H1*.45, 'R', dy=5).label((b+c)/2, -sg*H2*.45, 'S', dy=5)
        ax.yl = "y = f ′(x)"
        q.stem = (f"<p>The diagram shows the graph of $y=f'(x)$, the derivative of a function $f$, for ${S('0')}\\leq x\\leq {q.g('c', c)}$. The graph meets the $x$-axis at $x={S('0')}$, $x={q.g('b', b)}$ and $x={q.g('c', c)}$.</p>{{FIG}}"
                  f"<p>The shaded region $R$, between $x={S('0')}$ and $x={q.g('b', b)}$, is {'above' if sg > 0 else 'below'} the $x$-axis and has area ${q.g('A1', A1)}$. The shaded region $S$, between $x={q.g('b', b)}$ and $x={q.g('c', c)}$, is {'below' if sg > 0 else 'above'} the $x$-axis and has area ${q.g('A2', A2)}$.</p><p>It is given that $f({S('0')})={q.g('f0', f0)}$.</p>")
        q.figure = ax.svg()
        A = q.part(f'<p>Write down the $x$-coordinate of the local {"maximum" if sg > 0 else "minimum"} point of the graph of $f$ for ${S("0")}<x<{q.g("c", c)}$, giving a reason for your answer.</p>', 2).ans('value', sp.Integer(b), f'x={b}')
        A.step(f'$x={b}$', 'A1').step(f"$f'(x)$ changes from {'positive to negative' if sg > 0 else 'negative to positive'} there", 'R1').note('On a graph of f′, look for zeros where the sign changes. Peaks of f′ are not peaks of f.')
        v1, v2 = f0 + sg*A1, f0 + sg*A1 - sg*A2
        B = q.part(f'<p>Find the value of $f({q.g("b", b)})$ and the value of $f({q.g("c", c)})$.</p>', 4).ans('tuple', (sp.Integer(v1), sp.Integer(v2)), f'f({b})={v1},\\;f({c})={v2}', names=(f'f({b})', f'f({c})'))
        B.step(rf"$\int_0^{{{b}}}f'(x)\,\mathrm{{d}}x=f({b})-f(0)$", '(M1)').step(f'$f({b})={f0}{signed(sg*A1)}={v1}$', 'A1').step(f'recognises that the integral from ${b}$ to ${c}$ is ${-sg*A2}$', '(M1)').step(f'$f({b})={v1},\\;f({c})={v2}$', 'A1').slip((sp.Integer(v1), sp.Integer(f0 + sg*A1 + sg*A2)), 'An area below the x-axis counts as a negative integral.')
        B.note('The change in f equals the integral of f′. Areas below the x-axis reduce f.')
        lo_, hi_ = (0, b) if sg > 0 else (b, c)
        C = q.part('<p>State the interval on which $f$ is increasing.</p>', 1).ans('interval', (sp.Integer(lo_), sp.Integer(hi_)), f'{lo_}{LT}x{LT}{hi_}').step(f'${lo_}{LT}x{LT}{hi_}$ &nbsp; (accept ${lo_}\\leq x\\leq {hi_}$)', 'A1').note('f increases where f′ is positive, that is, where the graph of f′ is above the x-axis.')
    else:
        a, c = r.int(1, 4), r.int(1, 12)
        dd = r.int(-6, 9)
        mult = r.choice([1, 2])
        s = r.int(-3, 3)
        w = sp.sqrt(3*a*c)
        lo_, hi_ = sp.sympify((-w - s)/mult), sp.sympify((w - s)/mult)
        mid = lin([(mult, 'k'), (s, '')])
        mt = f'\\left({mid}\\right)' if s else mid
        f = a*x**3 + (mult*k+s)*x**2 + c*x + dd
        ft = f'{"" if a == 1 else a}x^3+{mt}x^2+{"" if c == 1 else c}x' + (signed(dd) if dd else '')
        q.stem = f'<p>Consider $f(x)={q.g("f", f, ft)}$, where $x,\\,k\\in\\mathbb{{R}}$.</p>'
        A = q.part("<p>Find $f'(x)$ in terms of $x$ and $k$.</p>", 2)
        d = sp.diff(f, x)
        dt = f'{3*a}x^2+2{mt if s else ""}{"x" if s else tx(mult*k)+"x"}{signed(c)}' if s else f'{3*a}x^2+{2*mult}kx{signed(c)}'
        A.ans('expr', d, dt).step(f"$f'(x)={dt}$", 'A1A1', (d, sp.diff(f, x))).note('Treat k as a number.')
        B = q.part('<p>Find the set of values of $k$ for which $f$ is an increasing function for all $x\\in\\mathbb{R}$.</p>', 5)
        tt = f'{tx(lo_)}\\leq k\\leq {tx(hi_)}'
        B.ans('region', [(lo_, hi_)], tt).step("recognises that $f'(x)\\geq 0$ for all $x$, so the quadratic has at most one real root", 'R1').step('attempt to use the discriminant', 'M1').step(f'$4{mt if s else "("+mid+")"}^2-{12*a*c}\\leq 0$', 'A1').step(f'${mt if s else "("+mid+")"}^2\\leq {3*a*c}$', 'A1').step(f'${tt}$', 'A1', (4*(mult*lo_+s)**2, 12*a*c)).slip([(-oo, lo_), (hi_, oo)], 'There f′ has two real roots, so it is negative in between and f decreases.')
        B.note('Increasing for all x means f′(x) ≥ 0 everywhere. A quadratic that opens upwards does this when Δ ≤ 0.')


@family('calc.antiderivatives', 'Integration and its uses', {'from_gradient': ['SL5.5', 'SL5.10'], 'area_between': ['SL5.11', 'SL5.5', 'SL2.7'], 'unknown_limit': ['SL5.11', 'SL5.10', 'SL1.7']}, (1,), 'A', {'from_gradient': 2, 'area_between': 3, 'unknown_limit': 3}, points='PO')
def antiderivatives(q, r, route):
    if route == 'from_gradient':
        a, b, c = r.nz(-5, 6), r.int(2, 5), r.nz(-6, 6)
        kind = r.choice(['exp', 'recip', 'trig', 'power', 'root'])
        if kind == 'exp':
            g, x0 = a*b*sp.exp(b*x) + 2*c*x, 0
        elif kind == 'recip':
            m = r.int(1, 7)
            g, x0 = sp.Integer(a*b)/(b*x + m) + c, 0
        elif kind == 'trig':
            g, x0 = r.choice([(a*sp.cos(b*x) + c, 0), (a*b*sp.sin(b*x) + 2*c*x, 0), (a*sp.sin(x) + b*sp.cos(x), pi/2)])
        elif kind == 'power':
            g, x0 = 3*a*x**2 + c/x**2, r.choice([1, -1])
        else:
            m = r.choice([1, 4, 9])
            g, x0 = sp.Integer(a*b)/(2*sp.sqrt(b*x+m)) + c, 0
        F0 = sp.integrate(g, x)
        if kind == 'recip':
            F0 = a*ln(b*x + m) + c*x
        if kind == 'root':
            F0 = a*sp.sqrt(b*x+m) + c*x
        y0 = r.nz(-7, 9)
        C = sp.simplify(y0 - F0.subs(x, x0))
        need(C.is_rational or kind == 'recip')
        f = F0 + C
        dom = {'recip': f', for $x>{S(tx(R(-m, b)))}$' if kind == 'recip' else '', 'root': f', for $x>{S(tx(R(-m, b)))}$' if kind == 'root' else '', 'power': f', for $x{">" if x0 == 1 else "<"} {S("0")}$'}.get(kind, '')
        need(sp.simplify(sp.diff(F0, x) - g) == 0 and C != 0)
        q.stem = f"<p>The curve $y=f(x)$ has gradient function $f'(x)={q.g('g', g)}${dom}. The curve passes through the point $P\\left({q.g('x0', sp.sympify(x0))},\\,{q.g('y0', y0)}\\right)$.</p>"
        A = q.part('<p>Find $f(x)$.</p>', 5).ans('expr', f, tx(f)).step('attempt to integrate', 'M1').step(f"$f(x)={tx(F0)}+c$", 'A1A1', (sp.diff(F0, x), g)).step(f'attempt to substitute the coordinates of $P$', 'M1').step(f'$f(x)={tx(f)}$', 'A1')
        A.slip(F0, 'You left out the constant of integration. Use the point to find it.').note('Integrate each term, add + c, then use the point. When you integrate a function of ax + b, divide by a.')
        m0 = sp.simplify(g.subs(x, x0))
        need(m0.is_rational)
        l = y - m0*x - (y0 - m0*x0)
        need(sp.sympify(m0*x0).is_rational)
        B = q.part('<p>Find the equation of the tangent to the curve at $P$.</p>', 2).ans('eqn', l, eqn_line(m0, y0 - m0*x0)).step(f'gradient at $P$ is ${tx(m0)}$', '(A1)', (g.subs(x, x0), m0)).step(f'${eqn_line(m0, y0 - m0*x0)}$', 'A1').note('The gradient at P comes straight from f′(x): no need to differentiate your answer.')
    elif route == 'area_between':
        a = r.choice([1, 1, 2, -1, -2])
        u, w = sorted([r.int(-4, 5), r.int(-4, 5)])
        need(u < w and w - u <= 5)
        m, c = r.nz(-4, 4), r.int(-5, 8)
        f = sp.expand(a*(x-u)*(x-w) + m*x + c)
        l = m*x + c
        need(f.coeff(x, 1) != 0 or f.subs(x, 0) != 0)
        ar = sp.Abs(sp.integrate(sp.expand(f - l), (x, u, w)))
        fl, ll = (lambda v: float(f.subs(x, v))), (lambda v: m*v + c)
        xs = [u - 1 + (w-u+2)*i/60 for i in range(61)]
        ys = [fl(v) for v in xs] + [ll(v) for v in xs]
        ax = Axes(min(u-1, -.6), max(w+1, .6), min(min(ys), -1), max(max(ys), 1), w=320, h=250)
        ff = sp.lambdify(x, f, 'math')
        ax.shade(ff, u, w, ll).plot(ff, u-1, w+1).plot(ll, u-1, w+1)
        q.stem = f'<p>The diagram shows the graphs of $y={q.g("f", f)}$ and $y={q.g("l", l, lin([(m, "x"), (c, "")]))}$. The region enclosed by the two graphs is shaded.</p>{{FIG}}'
        q.figure = ax.svg()
        A = q.part('<p>Find the $x$-coordinates of the points where the graphs intersect.</p>', 3)
        dq = sp.expand((x-u)*(x-w))
        st = f'x={u},\\;x={w}'
        A.ans('set', [sp.Integer(u), sp.Integer(w)], st).step(f'${tx(f)}={lin([(m, "x"), (c, "")])}$', '(M1)').step(f'${tx(dq)}=0$', 'A1', (f - l, a*dq)).step(f'${st}$', 'A1').note('Set the two expressions equal, bring everything to one side and factorise.')
        up = sp.expand(l - f) if a > 0 else sp.expand(f - l)
        G = sp.integrate(up, x)
        B = q.part('<p>Hence find the area of the shaded region.</p>', 5).ans('value', ar).step('attempt to integrate the difference of the two functions', 'M1').step(rf'$\int_{{{u}}}^{{{w}}}\left({tx(up)}\right)\mathrm{{d}}x$', 'A1').step(rf'$=\left[{tx(G)}\right]_{{{u}}}^{{{w}}}$', 'A1', (sp.diff(G, x), up)).step(f'attempt to substitute the limits: ${tx(G.subs(x, w))}-\\left({tx(G.subs(x, u))}\\right)$', 'M1', (G.subs(x, w) - G.subs(x, u), ar)).step(f'$={tx(ar)}$', 'A1')
        B.slip(-ar, 'Area is positive. Subtract the lower graph from the upper one.').note('Upper minus lower, simplified before integrating. Then substitute the limits carefully, with brackets.')
    else:
        kind = r.choice(['recip', 'exp', 'sqrt', 'poly'])
        if kind == 'recip':
            a, b, lo, m = r.int(1, 5), r.int(0, 6), r.int(0, 3), r.int(2, 6)
            c = r.choice([1, 2, 3])
            need(a*lo + b > 0)
            g = sp.Integer(c*a)/(a*x+b)
            G = c*ln(a*x+b)
            K = R(m*(a*lo+b) - b, a)
            V = c*ln(m)
            mid = rf'$\ln\left(\frac{{{tx(a*k+b)}}}{{{a*lo+b}}}\right)=\ln {m}$'
        elif kind == 'exp':
            a, c, lo, m = r.int(2, 5), r.int(1, 4), 0, r.int(3, 12)
            g, G, K, V = c*a*sp.exp(a*x), c*sp.exp(a*x), ln(m)/a, sp.Integer(c*(m-1))
            mid = rf'$\mathrm{{e}}^{{{a}k}}={m}$'
        elif kind == 'sqrt':
            c, u, w = r.int(1, 4), r.int(1, 3), r.int(4, 7)
            lo, K, g, G, V = u*u, sp.Integer(w*w), sp.Integer(c)/sp.sqrt(x), 2*c*sp.sqrt(x), sp.Integer(2*c*(w-u))
            mid = rf'$\sqrt{{k}}={w}$'
        else:
            a, b, lo, w = r.int(1, 3), r.int(-3, 6), r.int(0, 2), r.int(3, 6)
            g, G = 2*a*x + b, a*x**2 + b*x
            K = sp.Integer(w)
            V = sp.Integer(G.subs(x, w) - G.subs(x, lo))
            need(V > 0 and b != 0)
            need(-R(b, a) - w < lo)
            mid = f'${tx(sp.expand(G.subs(x, k) - G.subs(x, lo) - V))}=0$'
        A = q.part(rf'<p>Given that $\displaystyle\int_{{{q.g("lo", lo)}}}^{{k}}{q.g("g", g) if kind != "poly" else chr(92)+"left("+q.g("g", g)+chr(92)+"right)"}\,\mathrm{{d}}x={q.g("V", V)}$, where $k>{q.g("lo", lo)}$, find the value of $k$.</p>', 6 if kind != 'sqrt' else 5)
        A.ans('value', K, 'k='+tx(K))
        A.step('attempt to integrate', 'M1').step(rf'$\left[{tx(G)}\right]_{{{lo}}}^{{k}}$', 'A1', (sp.diff(G, x), g)).step(f'${tx(G.subs(x, k))}-{tx(G.subs(x, lo)) if not sp.sympify(G.subs(x, lo)).is_Add else chr(92)+"left("+tx(G.subs(x, lo))+chr(92)+"right)"}={tx(V)}$', 'M1', (G.subs(x, K) - G.subs(x, lo), V))
        if kind != 'sqrt':
            A.step(mid, 'A1').step({'recip': f'attempt to solve ${tx(a*k+b) if kind == "recip" else ""}={m*(a*lo+b) if kind == "recip" else ""}$', 'exp': 'attempt to take logarithms', 'poly': f'attempt to solve, rejecting the solution that is less than ${lo}$'}[kind], 'M1')
        else:
            A.step(mid, 'A1')
        A.step(f'$k={tx(K)}$', 'A1').note('Integrate as usual with k as the upper limit. You get an equation in k. Check your value against the condition on k.')
        if kind == 'poly':
            A.slip(-R(b, a) - K, 'This solution is below the lower limit, which the question does not allow.')


@family('calc.limits', 'Limits and Maclaurin series', {'lhopital': ['AHL5.13', 'SL5.6'], 'series_limit': ['AHL5.19', 'AHL5.13'], 'series_from_equation': ['AHL5.19', 'AHL5.14', 'AHL5.18'], 'first_principles': ['AHL5.12', 'SL5.1']}, (1,), 'A', {'lhopital': 3, 'series_limit': 4, 'series_from_equation': 4, 'first_principles': 3})
def limits(q, r, route):
    if route == 'lhopital':
        a, b = r.int(1, 5), r.int(2, 5)
        N, D = r.choice([(sp.exp(a*x) - 1 - a*x, x**2), (1 - sp.cos(a*x), x**2), (sp.exp(a*x) + sp.exp(-a*x) - 2, x**2), (1 - sp.cos(a*x), x*sp.sin(b*x)), (sp.exp(a*x) - 1 - a*x, 1 - sp.cos(b*x)), (ln(1 + a*x) - a*x, x**2), (x*sp.sin(a*x), sp.exp(b*x) - 1 - b*x), (sp.cos(a*x) - sp.cos(b*x), x**2)])
        n1, d1_, n2, d2_ = sp.diff(N, x), sp.diff(D, x), sp.diff(N, x, 2), sp.diff(D, x, 2)
        need(n1.subs(x, 0) == 0 and d1_.subs(x, 0) == 0 and d2_.subs(x, 0) != 0 and N != 0)
        V = sp.simplify(n2.subs(x, 0)/d2_.subs(x, 0))
        need(V != 0)
        A = q.part(rf'<p>Use l’Hôpital’s rule to find $\displaystyle\lim_{{x\to {S("0")}}}\frac{{{q.g("N", N, tidy(N))}}}{{{q.g("D", D, tidy(D))}}}$.</p>', 6).ans('value', V)
        A.step('attempt to differentiate the numerator and the denominator separately', 'M1').step(rf'$\lim_{{x\to 0}}\frac{{{tx(n1)}}}{{{tx(d1_)}}}$', 'A1A1', (n1, sp.diff(N, x)), (d1_, sp.diff(D, x))).step(r'recognises that this is still of the form $\frac{0}{0}$ and applies the rule again', 'M1').step(rf'$\lim_{{x\to 0}}\frac{{{tx(n2)}}}{{{tx(d2_)}}}$', 'A1', (n2, sp.diff(N, x, 2)), (d2_, sp.diff(D, x, 2))).step(f'$={tx(V)}$', 'A1')
        A.slip(sp.Integer(0), 'After one step the form is still 0/0, so the limit is not 0. Apply the rule again.').note('Check for 0/0 before each step and say so. Differentiate top and bottom separately: this is not the quotient rule.')
    elif route == 'series_limit':
        a, b = r.nz(-3, 4), r.int(1, 3)
        u, un = r.choice([(sp.exp(a*x), 'e'), (ln(1 + a*x), 'l'), (sp.sin(b*x), 's')])
        v, vn = r.choice([(sp.cos(b*x), 'c'), (sp.exp(b*x), 'x'), (sp.cos(2*b*x), 'c')])
        need(not (un == 'e' and vn == 'x') and (un, a) != ('e', 0))
        f = u*v
        ser = sp.series(f, x, 0, 4).removeO()
        c = [ser.coeff(x, i) for i in range(4)]
        ser = sum(c[i]*x**i for i in range(4))
        need(sum(1 for w in c if w) >= 2 and all(abs(w.p) < 60 and w.q < 13 for w in c))
        T = lambda e, m: sum(sp.series(e, x, 0, m+1).removeO().coeff(x, i)*x**i for i in range(m+1))
        asc = lambda P: lin([(P.coeff(x, i), 'x' if i == 1 else f'x^{i}' if i else '') for i in range(4)])
        su, sv = T(u, 3), T(v, 3)
        A = q.part(f'<p>Find the Maclaurin series for ${q.g("f", f)}$, up to and including the term in $x^{S("3")}$.</p>', 5).ans('expr', ser, asc(ser))
        A.step(f'${tx(u)}={asc(su)}+\\ldots$', 'A1').step(f'${tx(v)}={asc(sv)}+\\ldots$', 'A1').step('attempt to multiply the two series', 'M1').step(f'${asc(ser)}+\\ldots$', 'A1A1', (ser, sp.expand(sum(sp.expand(su*sv).coeff(x, i)*x**i for i in range(4)))))
        A.note('Start from the standard series in the formula booklet and replace x by ax. Multiply out and keep only the powers you need.')
        i0 = next(i for i in range(4) if c[i])
        lead = sum(c[i]*x**i for i in range(i0+1))
        i1 = next((i for i in range(i0+1, 4) if c[i]), None)
        need(i1)
        B = q.part(rf'<p>Hence find $\displaystyle\lim_{{x\to {S("0")}}}\frac{{{q.g("top", f - lead, tx(f) + (lambda w: w if w[0] == "-" else "+"+w)(asc(-lead)))}}}{{{q.g("bot", x**i1)}}}$.</p>', 2).ans('value', c[i1]).step(rf'substitutes the series: numerator is ${asc(sum(c[i]*x**i for i in range(i1, 4)))}+\ldots$', 'M1').step(f'${tx(c[i1])}$', 'A1').note('Replace the function by its series. After dividing, every term except the first still contains x and tends to 0.')
    elif route == 'series_from_equation':
        y0 = r.nz(-2, 3)
        a, b = r.nz(-3, 3), r.nz(-3, 3)
        kind = r.choice(['linear', 'square', 'exp'])
        Y = sp.Function('y')(x)
        rhs, rt = {'linear': (a*x + b*Y, lin([(a, 'x'), (b, 'y')])), 'square': (Y**2 + a*x, f'y^2{signed(a*x)}'), 'exp': (sp.exp(a*x) + b*Y, rf'\mathrm{{e}}^{{{tx(a*x)}}}{signed(b)}y'.replace('+1y', '+y').replace('-1y', '-y'))}[kind]
        ys = [sp.Integer(y0)]
        ds = [rhs]
        for i in range(2):
            ds.append(sp.diff(ds[-1], x))
        val = {Y: ys[0]}
        def ev(e):
            for i in (2, 1):
                if i < len(ys):
                    e = e.subs(sp.Derivative(Y, (x, i)) if i > 1 else sp.Derivative(Y, x), ys[i])
            return sp.simplify(e.subs(Y, ys[0]).subs(x, 0))
        for e in ds:
            ys.append(ev(e))
        need(all(v.is_rational and abs(v) < 80 for v in ys) and ys[2] != 0 and ys[3] != 0 and ys[1] != 0)
        q.stem = rf'<p>The function $y=f(x)$ satisfies the differential equation $\dfrac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={q.g("rhs", rhs.subs(Y, y), rt)}$, with $y={q.g("y0", y0)}$ when $x={S("0")}$.</p>'
        dy = lambda e: tx(e.subs(sp.Derivative(Y, (x, 2)), sp.Symbol('v')).subs(sp.Derivative(Y, x), sp.Symbol('u')).subs(Y, y)).replace('v', r"y''").replace('u', r"y'")
        A = q.part(rf'<p>Show that $\dfrac{{\mathrm{{d}}^{S("2")}y}}{{\mathrm{{d}}x^{S("2")}}}={q.g("y2", ys[2])}$ when $x={S("0")}$.</p>', 3).proof()
        A.step(f"$y'(0)={tx(ys[1])}$", 'A1', (rhs.subs(Y, y0).subs(x, 0), ys[1])).step('attempt to differentiate both sides with respect to $x$', 'M1').step(f"$y''={dy(ds[1])}$", 'A1').step(f"$y''(0)={tx(ys[2])}$", 'AG').note('Differentiate the equation itself. Remember that y depends on x, so use the chain rule on every y.')
        P = sum(ys[i]*x**i/sp.factorial(i) for i in range(4))
        pt = lin([(ys[i]/sp.factorial(i), 'x' if i == 1 else f'x^{i}' if i else '') for i in range(4)])
        B = q.part(f'<p>Hence find the Maclaurin series for $y$, up to and including the term in $x^{S("3")}$.</p>', 4).ans('expr', P, pt).step(f"$y'''={dy(ds[2])}$", 'M1').step(f"$y'''(0)={tx(ys[3])}$", 'A1').step(f"attempt to use $f(0)+xf'(0)+\\frac{{x^2}}{{2!}}f''(0)+\\frac{{x^3}}{{3!}}f'''(0)$", 'M1').step(f'$y={pt}+\\ldots$', 'A1')
        B.slip(sum(ys[i]*x**i for i in range(4)), 'You left out the factorials: divide the nth derivative by n!.').note('Differentiate once more, find each value at 0, then divide by 2! and 3!.')
    else:
        a, b, n = r.nz(-5, 6), r.nz(-7, 7), r.choice([2, 2, 3])
        a = 1 if n == 3 and abs(a) > 3 else a
        c = r.int(-5, 5)
        f = a*x**n + b*x + c
        d = sp.diff(f, x)
        fxh = sp.expand(f.subs(x, x + h_))
        q.stem = f'<p>Let $f(x)={q.g("f", f)}$, where $x\\in\\mathbb{{R}}$.</p>'
        quo = sp.expand((fxh - f)/h_)
        A = q.part("<p>Use differentiation from first principles to show that $f'(x)=" + q.g('d', d) + '$.</p>', 5).proof()
        A.step(r"$f'(x)=\lim_{h\to 0}\frac{f(x+h)-f(x)}{h}$", 'M1').step(f'$f(x+h)={"" if a == 1 else "-" if a == -1 else a}(x+h)^{n}{signed(b) if abs(b) != 1 else ("+" if b > 0 else "-")}(x+h){signed(c) if c else ""}$', 'A1').step(rf'$\frac{{f(x+h)-f(x)}}{{h}}=\frac{{{tx(sp.expand(fxh - f))}}}{{h}}$', 'A1', (sp.expand(fxh - f), sp.expand(h_*quo))).step(f'$={tx(quo)}$', 'A1').step(r'the terms that contain $h$ tend to $0$ as $h\to 0$', 'R1').step(f"$f'(x)={tx(d)}$", 'AG')
        A.note('Write the limit at every step until you let h → 0. Expand f(x + h) fully, cancel, divide by h, and only then take the limit.')
        x0 = r.nz(-3, 3)
        m = d.subs(x, x0)
        need(m != 0)
        w = R(-1)/m
        B = q.part(f'<p>Find the gradient of the normal to the graph of $f$ at the point where $x={q.g("x0", x0)}$.</p>', 2).ans('value', w).step(f"$f'({x0})={m}$", '(A1)', (d.subs(x, x0), m)).step(f'${tx(w)}$', 'A1').slip(sp.Integer(m), 'That is the gradient of the tangent. The normal has gradient −1/m.').note('Normal gradient = −1 ÷ tangent gradient.')


@family('calc.implicit', 'Implicit differentiation and related rates', {'tangent_at_point': ['AHL5.14', 'SL5.4'], 'horizontal_tangents': ['AHL5.14', 'SL2.7'], 'related_rates': ['AHL5.14', 'SL3.1']}, (1,), 'A', {'tangent_at_point': 3, 'horizontal_tangents': 4, 'related_rates': 4}, points='P')
def implicit(q, r, route):
    if route == 'tangent_at_point':
        a, b, c = r.int(1, 3), r.nz(-3, 3), r.int(1, 3)
        x0, y0 = r.nz(-3, 3), r.nz(-3, 3)
        lhs = r.choice([a*x**2 + b*x*y + c*y**2, a*x**3 + b*x*y + c*y**3, x**2*y + b*y**2 + a*x, a*x**2*y + c*y**3])
        K = lhs.subs({x: x0, y: y0})
        need(K != 0 and abs(K) < 90)
        Fx, Fy = sp.diff(lhs, x), sp.diff(lhs, y)
        nx, ny = Fx.subs({x: x0, y: y0}), Fy.subs({x: x0, y: y0})
        need(ny != 0 and nx != 0)
        m = R(-nx, ny)
        need(m.q <= 9 and abs(m.p) <= 12)
        q.stem = f'<p>A curve has equation ${q.g("F", lhs)}={q.g("K", K)}$. The point $P({q.g("x0", x0)},\\,{q.g("y0", y0)})$ lies on the curve.</p>'
        D = r'\frac{\mathrm{d}y}{\mathrm{d}x}'
        e = -Fx/Fy
        gc = sp.gcd_list(sp.Poly(Fx, x, y).coeffs() + sp.Poly(Fy, x, y).coeffs())
        et = fr(tx(sp.expand(-Fx/gc)), tx(sp.expand(Fy/gc)))
        A = q.part(rf'<p>Find $\dfrac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}$ in terms of $x$ and $y$.</p>', 4).ans('expr', e, et)
        A.step('attempt to differentiate implicitly', 'M1').step(f'${tx(Fx)}+\\left({tx(Fy)}\\right){D}=0$', 'A1A1').step(f'${D}={et}$', 'A1', (sp.simplify(Fx + Fy*e), 0)).slip(-e, 'You lost a minus sign when you moved the terms across.')
        A.note('Every time you differentiate a y term, multiply by dy/dx. A product such as xy needs the product rule. Then collect the dy/dx terms.')
        C = y0 - m*x0
        B = q.part('<p>Find the equation of the tangent to the curve at $P$.</p>', 3).ans('eqn', y - m*x - C, eqn_line(m, C)).step(f'gradient at $P$ is ${tx(m)}$', 'A1', (e.subs({x: x0, y: y0}), m)).step('attempt to use the point and the gradient', 'M1').step(f'${eqn_line(m, C)}$', 'A1').note('Substitute both coordinates into dy/dx, then write the equation of the line.')
    elif route == 'horizontal_tangents':
        b, c, w = r.nz(-4, 4), r.int(1, 7), r.int(1, 5)
        a = r.choice([1, 1, 2])
        W = c - R(b*b, 4*a)
        need(W > 0)
        K = W*w*w
        X = -R(b, 2*a)*w
        need(K.is_integer and X.is_integer and K < 120)
        lhs = a*x**2 + b*x*y + c*y**2
        q.stem = f'<p>Consider the curve ${q.g("F", lhs)}={q.g("K", K)}$.</p>'
        e = -(2*a*x + b*y)/(b*x + 2*c*y)
        gc = sp.gcd_list([2*a, b, 2*c])
        u1, u2, u3 = 2*a/gc, b/gc, 2*c/gc
        et = fr(lin([(-u2, 'y'), (-u1, 'x')]), lin([(u3, 'y'), (u2, 'x')])) if b < 0 else '-' + fr(lin([(u1, 'x'), (u2, 'y')]), lin([(u2, 'x'), (u3, 'y')]))
        A = q.part(rf'<p>Show that $\dfrac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={q.g("e", e, et)}$.</p>', 3).proof()
        D = r'\frac{\mathrm{d}y}{\mathrm{d}x}'
        A.step('attempt to differentiate implicitly', 'M1').step(f'${tx(2*a*x)}{signed(b) if abs(b) != 1 else ("+" if b > 0 else "-")}\\left(y+x{D}\\right)+{tx(2*c*y)}{D}=0$', 'A1').step(f'$\\left({tx(b*x+2*c*y)}\\right){D}=-\\left({tx(2*a*x+b*y)}\\right)$', 'A1').step(f'${D}={et}$', 'AG')
        A.note('The xy term needs the product rule. Show the line where the dy/dx terms are collected, since the answer is given.')
        pts = sorted([(X, sp.Integer(w)), (-X, sp.Integer(-w))])
        B = q.part('<p>Find the coordinates of the points on the curve where the tangent is parallel to the $x$-axis.</p>', 5)
        for u, v in pts:
            B.ans('tuple', (u, v), f'\\left({u},\\,{v}\\right)')
        B.step(f'${tx(2*a*x+b*y)}=0$', 'M1').step(f'$x={tx(-R(b, 2*a)*y)}$', 'A1').step('attempt to substitute into the equation of the curve', 'M1').step(f'${tx(sp.expand(lhs.subs(x, -R(b, 2*a)*y)))}={K}$', 'A1', (W*w*w, K)).step(f'$\\left({pts[0][0]},\\,{pts[0][1]}\\right)$ and $\\left({pts[1][0]},\\,{pts[1][1]}\\right)$', 'A1')
        B.note('Horizontal tangent: the numerator of dy/dx is zero. That gives a relation between x and y. The points must also satisfy the curve.')
    else:
        kind = r.choice(['cone', 'sphere', 'ladder', 'circle'])
        if kind == 'cone':
            H, Rr = r.choice([(10, 5), (12, 4), (9, 3), (12, 6), (8, 4), (15, 5), (6, 6), (20, 5), (12, 3), (8, 6), (10, 4), (6, 4)])
            rt, h0 = r.int(1, 12), r.int(1, H-1)
            s = R(Rr, H)
            V = pi*s**2*sp.Symbol('h')**3/3
            v = R(rt)/(s**2*h0**2)/pi
            q.stem = f'<p>Water is poured into an empty container in the shape of an inverted cone of height ${q.g("H", H)}$ cm and base radius ${q.g("R", Rr)}$ cm, at a constant rate of ${q.g("rt", rt)}$ cm$^{S("3")}$ per second. After $t$ seconds the depth of the water is $h$ cm.</p>'
            A = q.part(f'<p>Show that the volume of water is $V={q.g("V", V)}$.</p>', 2).proof().step(rf'by similar triangles, the radius of the water surface is ${tx(s)}h$'.replace('$1h$', '$h$'), 'M1').step(rf'$V=\frac{{1}}{{3}}\pi\left({"" if s == 1 else tx(s)}h\right)^2h$', 'A1').step(f'$={tx(V)}$', 'AG').note('Similar triangles connect the radius and the depth. Replace r so that V depends on h only.')
            B = q.part(f'<p>Find the rate at which the depth is increasing when $h={q.g("h0", h0)}$. Give your answer in terms of $\\pi$.</p>', 4).ans('value', v).step(rf'$\frac{{\mathrm{{d}}V}}{{\mathrm{{d}}h}}={tx(sp.diff(V, h_))}$', 'A1').step(r'attempt to use $\frac{\mathrm{d}V}{\mathrm{d}t}=\frac{\mathrm{d}V}{\mathrm{d}h}\times\frac{\mathrm{d}h}{\mathrm{d}t}$', 'M1').step(rf'${rt}={tx(sp.diff(V, h_).subs(h_, h0))}\times\frac{{\mathrm{{d}}h}}{{\mathrm{{d}}t}}$', 'A1', (sp.diff(V, h_).subs(h_, h0)*v, rt)).step(f'${tx(v)}$ (cm s$^{{-1}}$)', 'A1')
        elif kind == 'sphere':
            rt, r0 = r.int(2, 60), r.int(2, 9)
            v = R(rt, 4*r0*r0)/pi
            sr = 8*pi*r0*v
            q.stem = f'<p>Air is pumped into a spherical balloon at a constant rate of ${q.g("rt", rt)}$ cm$^{S("3")}$ per second.</p>'
            A = q.part(f'<p>Find the rate at which the radius is increasing when the radius is ${q.g("r0", r0)}$ cm. Give your answer in terms of $\\pi$.</p>', 4).ans('value', v).step(r'$\frac{\mathrm{d}V}{\mathrm{d}r}=4\pi r^2$', 'A1').step(r'attempt to use $\frac{\mathrm{d}V}{\mathrm{d}t}=\frac{\mathrm{d}V}{\mathrm{d}r}\times\frac{\mathrm{d}r}{\mathrm{d}t}$', 'M1').step(rf'${rt}={4*r0*r0}\pi\times\frac{{\mathrm{{d}}r}}{{\mathrm{{d}}t}}$', 'A1', (4*r0*r0*pi*v, rt)).step(f'${tx(v)}$ (cm s$^{{-1}}$)', 'A1')
            B = q.part('<p>Find the rate at which the surface area is increasing at this instant.</p>', 3).ans('value', sp.simplify(sr)).step(r'$\frac{\mathrm{d}A}{\mathrm{d}r}=8\pi r$', 'A1').step(rf'$8\pi\times {r0}\times {tx(v)}$', 'M1', (8*pi*r0*v, sr)).step(f'$={tx(sp.simplify(sr))}$ (cm$^2$ s$^{{-1}}$)', 'A1')
            A.note('Differentiate the volume formula with respect to r, then use the chain rule to connect the two rates.')
        elif kind == 'ladder':
            (p1, p2, L) = r.choice([(3, 4, 5), (4, 3, 5), (6, 8, 10), (8, 6, 10), (5, 12, 13), (12, 5, 13), (8, 15, 17), (15, 8, 17), (9, 12, 15), (12, 9, 15), (7, 24, 25)])
            rt = r.int(1, 9)
            rr = R(rt, 10)
            rs = f'0.{rt}'
            v = -rr*p1/p2
            w = -rr/p2
            q.stem = f'<p>A ladder of length ${q.g("L", L)}$ m rests with one end on horizontal ground and the other end against a vertical wall. The lower end slides away from the wall at a constant rate of ${q.g("rt", rs)}$ m s$^{{-{S("1")}}}$. When the lower end is $x$ m from the wall, the upper end is $y$ m above the ground.</p>'
            A = q.part(f'<p>Find the value of $\\dfrac{{\\mathrm{{d}}y}}{{\\mathrm{{d}}t}}$ when $x={q.g("p1", p1)}$.</p>', 5).ans('value', v).step(f'$x^2+y^2={L**2}$', 'A1', (p1*p1+p2*p2, L*L)).step(r'attempt to differentiate with respect to $t$: $2x\frac{\mathrm{d}x}{\mathrm{d}t}+2y\frac{\mathrm{d}y}{\mathrm{d}t}=0$', 'M1A1').step(f'when $x={p1}$, $y={p2}$', 'A1').step(f'${tx(v)}$ (m s$^{{-1}}$)', 'A1', (p1*rr + p2*v, 0)).slip(-v, 'The upper end moves down, so y decreases and the rate is negative.')
            B = q.part(f'<p>The ladder makes an angle $\\theta$ with the ground. Find the value of $\\dfrac{{\\mathrm{{d}}\\theta}}{{\\mathrm{{d}}t}}$, in radians per second, at this instant.</p>', 3).ans('value', w).step(rf'$\cos\theta=\frac{{x}}{{{L}}}$, so $-\sin\theta\,\frac{{\mathrm{{d}}\theta}}{{\mathrm{{d}}t}}=\frac{{1}}{{{L}}}\frac{{\mathrm{{d}}x}}{{\mathrm{{d}}t}}$', 'M1A1').step(f'${tx(w)}$', 'A1', (-R(p2, L)*w, rr/L))
            A.note('Write one equation that is always true (Pythagoras), differentiate it with respect to t, and only then put in the numbers.')
        else:
            rt, r0 = r.int(1, 9), r.int(2, 15)
            c = R(rt, 2)
            q.stem = f'<p>The area of a circular oil patch increases at a constant rate of ${q.g("rt", rt)}\\pi$ m$^{S("2")}$ per hour.</p>'
            v = R(rt, 2*r0)
            A = q.part(f'<p>Find the rate at which the radius is increasing when the radius is ${q.g("r0", r0)}$ m.</p>', 4).ans('value', v).step(r'$\frac{\mathrm{d}A}{\mathrm{d}r}=2\pi r$', 'A1').step('attempt to use the chain rule', 'M1').step(rf'${rt}\pi={2*r0}\pi\times\frac{{\mathrm{{d}}r}}{{\mathrm{{d}}t}}$', 'A1', (2*r0*v, rt)).step(f'${tx(v)}$ (m h$^{{-1}}$)', 'A1')
            B = q.part(r'<p>Show that the rate at which the circumference is increasing is inversely proportional to the radius $r$ of the patch.</p>', 3).proof().step(r'$C=2\pi r$, so $\frac{\mathrm{d}C}{\mathrm{d}t}=2\pi\frac{\mathrm{d}r}{\mathrm{d}t}$', 'M1').step(rf'$\frac{{\mathrm{{d}}r}}{{\mathrm{{d}}t}}=\frac{{{rt}}}{{2r}}$', 'A1').step(rf'$\frac{{\mathrm{{d}}C}}{{\mathrm{{d}}t}}=\frac{{{rt}\pi}}{{r}}$', 'A1').step('this is a constant divided by $r$', 'AG')
            A.note('Differentiate the area formula with respect to r, then connect the rates with the chain rule.')
        for w_ in (q.parts):
            if not w_.tip:
                w_.note('Link the two rates with the chain rule. Differentiate first and substitute the numbers last.')
        q.kind = kind


@family('calc.optimisation', 'Optimization', {'container': ['SL5.8', 'SL3.1'], 'open_box': ['SL5.8', 'SL2.4'], 'nearest_point': ['SL5.8', 'SL2.1', 'SL5.4']}, (2,), 'A', {'container': 3, 'open_box': 3, 'nearest_point': 4}, points='PQAO')
def optimisation(q, r, route):
    if route == 'container':
        V = r.int(20, 240)*10
        lid = r.choice([True, False])
        kind = r.choice(['cylinder', 'cuboid'])
        L = 'r' if kind == 'cylinder' else 'x'
        rr = sp.Symbol(L)
        if kind == 'cylinder':
            m = 2 if lid else 1
            Ae = m*sp.pi*rr**2 + 2*sp.Integer(V)/rr
            q.stem = f'<p>A {"closed" if lid else "open"} cylindrical container {"" if lid else "with a base but no lid "}has radius $r$ cm, height $h$ cm and volume ${q.g("V", V)}$ cm$^{S("3")}$.</p>'
            sub, form = rf'$h=\frac{{{V}}}{{\pi r^2}}$', rf'$A={"2" if lid else ""}\pi r^2+2\pi rh$'
        else:
            m = 2 if lid else 1
            Ae = m*rr**2 + 4*sp.Integer(V)/rr
            q.stem = f'<p>A box in the shape of a cuboid has a square base of side $x$ cm, height $h$ cm and volume ${q.g("V", V)}$ cm$^{S("3")}$. The box {"has a lid" if lid else "has no lid"}.</p>'
            sub, form = rf'$h=\frac{{{V}}}{{x^2}}$', f'$A={"2" if lid else ""}x^2+4xh$'
        At = tx(Ae)
        A = q.part(f'<p>Show that the total surface area of the outside, $A$ cm$^{S("2")}$, is given by $A={q.g("A", Ae)}$.</p>', 3).proof().step(sub, 'A1').step(form, 'M1').step('substitutes for $h$', 'A1').step(f'$A={At}$', 'AG').note('Use the volume to write h in terms of the other length, then substitute into the surface area. Count the faces that exist.')
        f = lam(Ae, rr)
        r0 = (mp.mpf(V)/(m*mp.pi))**(mp.mpf(1)/3) if kind == 'cylinder' else (mp.mpf(2*V)/m)**(mp.mpf(1)/3)
        need(abs(r0 - mp.nint(r0)) > .01)
        B = q.part('<p>Find the value of $' + L + '$ for which $A$ is a minimum.</p>', 3).ans('value', r0, f'{L}={sf3(r0)}', sf=True).step(rf'$\frac{{\mathrm{{d}}A}}{{\mathrm{{d}}{L}}}={tx(sp.diff(Ae, rr))}$', 'A1').step(rf'$\frac{{\mathrm{{d}}A}}{{\mathrm{{d}}{L}}}=0$, or uses the minimum point of the graph', '(M1)').step(f'${L}={approx(r0)}$', 'A1').note('Differentiate and set equal to zero, or read the minimum from the graph. Either earns the marks.', 'Grapher: enter A as a function, then Calculate → Find → Minimum.')
        B.slip(f(r0), 'That is the least area. The question asks for the length.')
        C = q.part('<p>Find the least possible value of $A$.</p>', 2).ans('value', f(r0), sf=True).step(f'substitutes ${L}={dots(r0)}$', '(M1)').step(f'$A={approx(f(r0))}$', 'A1').note('Substitute the unrounded length into A.')
    elif route == 'open_box':
        a, b = r.int(16, 60), r.int(16, 60)
        need(a < b)
        Ve = x*(a-2*x)*(b-2*x)
        d = sp.diff(sp.expand(Ve), x)
        c = [mp.mpf(str(sp.N(s, 30))) for s in sp.solve(d, x)]
        x0 = min(c)
        need(0 < x0 < mp.mpf(a)/2 and abs(x0 - mp.nint(x0)) > .01)
        f = lam(Ve)
        q.stem = f'<p>A rectangular sheet of card measures ${q.g("a", a)}$ cm by ${q.g("b", b)}$ cm. A square of side $x$ cm is cut from each corner, and the sides are folded up to make an open box.</p>'
        A = q.part(f'<p>Write down an expression for the volume, $V$ cm$^{S("3")}$, of the box in terms of $x$.</p>', 2).ans('expr', Ve, f'x\\left({a}-2x\\right)\\left({b}-2x\\right)').step(f'$V=x\\left({a}-2x\\right)\\left({b}-2x\\right)$', 'A1A1').slip(x*(a-x)*(b-x), 'A square is removed from both ends of each side, so subtract 2x.').note('Each side loses x at both ends. The height is x.')
        B = q.part('<p>State the possible values of $x$.</p>', 1).ans('interval', (sp.Integer(0), R(a, 2)), f'0{LT}x{LT}{tx(R(a, 2))}').step(f'$0{LT}x{LT}{tx(R(a, 2))}$', 'A1').note('Every length must be positive. The shorter side gives the limit.')
        C = q.part('<p>Find the value of $x$ that gives the greatest volume, and find this greatest volume.</p>', 4).ans('tuple', (x0, f(x0)), f'x={sf3(x0)},\\;V={sf3(f(x0))}', sf=True, names=('x', 'V'))
        C.step(r'$\frac{\mathrm{d}V}{\mathrm{d}x}=0$, or uses the maximum point of the graph', '(M1)').step(f'$x={approx(x0)}$', 'A1').step('attempt to substitute into $V$', '(M1)').step(f'$x={sf3(x0)},\\;V={sf3(f(x0))}$ &nbsp; $({dots(f(x0))})$', 'A1').note('Set the window to the possible values of x first, so that you pick the correct turning point.', 'Grapher → Calculate → Find → Maximum.')
        T = int(round(float(f(x0))*r.uniform(.45, .9), -1))
        g = lambda v: f(v) - T
        u, w = root(g, mp.mpf('1e-6'), x0), root(g, x0, mp.mpf(a)/2 - mp.mpf('1e-6'))
        D = q.part(f'<p>Find the set of values of $x$ for which the volume is greater than ${q.g("T", T)}$ cm$^{S("3")}$.</p>', 2).ans('interval', (u, w), f'{sf3(u)}{LT}x{LT}{sf3(w)}', sf=True).step(f'attempt to solve $V={T}$', '(M1)').step(f'${sf3(u)}{LT}x{LT}{sf3(w)}$ &nbsp; $({dots(u)},\\;{dots(w)})$', 'A1').note('Draw the horizontal line and read where the curve is above it, inside the possible values of x only.')
    else:
        f, dom = r.choice([(x**2/r.int(1, 4) + r.int(0, 3), 0), (sp.exp(x/r.int(1, 3)), 0), (ln(x) + r.int(1, 4), 1), (sp.sqrt(x) + r.int(0, 2), 1), (R(r.int(4, 16))/x, 1)])
        X, Y = r.int(2, 8), r.int(-3, 3)
        lo, hi = (mp.mpf('.02') if dom else mp.mpf(-6)), mp.mpf(14)
        fl = lam(f)
        s2 = lambda v: (v-X)**2 + (fl(v)-Y)**2
        ds = lam(sp.diff((x-X)**2 + (f-Y)**2, x))
        z = zeros(ds, lo, hi)
        need(len(z) == 1)
        x0 = z[0]
        L = mp.sqrt(s2(x0))
        need(L > .8 and abs(x0 - mp.nint(x0)) > .01)
        q.stem = f'<p>The point $P$ lies on the curve $y={q.g("f", f)}$' + (f', where $x>{S("0")}$' if dom else '') + f'. The point $A$ has coordinates $({q.g("X", X)},\\,{q.g("Y", Y)})$.</p>'
        ex = sp.sqrt((x-X)**2 + (f-Y)**2)
        inner = f'{tx(f)}{signed(-Y) if Y else ""}'
        A = q.part('<p>Write down an expression, in terms of $x$, for the distance $AP$.</p>', 2).ans('expr', ex, rf'\sqrt{{\left(x-{X}\right)^2+\left({inner}\right)^2}}').step(rf'$AP=\sqrt{{\left(x-{X}\right)^2+\left({inner}\right)^2}}$', 'A1A1').note('P has coordinates (x, f(x)). Use the distance formula.')
        B = q.part('<p>Find the coordinates of $P$ when $AP$ is as short as possible.</p>', 4).ans('tuple', (x0, fl(x0)), f'\\left({sf3(x0)},\\,{sf3(fl(x0))}\\right)', sf=True).step('attempt to find the minimum of $AP$ (or of $AP^2$), using a graph or a derivative', '(M1)').step(f'$x={approx(x0)}$', 'A1').step('attempt to find the $y$-coordinate', '(M1)').step(f'$\\left({sf3(x0)},\\,{sf3(fl(x0))}\\right)$ &nbsp; (from $y={dots(fl(x0))}$)', 'A1').note('The square of the distance is least at the same x, and is easier to work with.', 'Grapher: enter the distance as a function, then Find → Minimum. Put x into the curve to get y.')
        C = q.part('<p>Find the shortest distance.</p>', 1).ans('value', L, sf=True).step(f'$AP={approx(L)}$', 'A1').slip(L*L, 'That is the square of the distance.').note('Read the y-value of the minimum of the distance graph.')


@family('calc.revolution', 'Areas and volumes of revolution', {'about_y': ['AHL5.17', 'SL5.11'], 'between_curves': ['AHL5.17', 'SL5.11', 'SL2.4'], 'unknown_height': ['AHL5.17', 'SL2.10']}, (2,), 'A', {'about_y': 3, 'between_curves': 3, 'unknown_height': 4}, points='')
def revolution(q, r, route):
    if route == 'about_y':
        a, b = r.int(1, 4), r.int(1, 6)
        f, inv, lo, hi = r.choice([(x**2/a - b, sp.sqrt(a*(y + b)), -b, r.int(1, 7)), (sp.exp(x) - b, ln(y + b), 1 - b, r.int(2, 8)), (a*ln(x), sp.exp(y/a), 0, r.int(1, 3)), (x**3/a, (a*y)**R(1, 3), 0, r.int(2, 9)), (a*sp.sqrt(x), (y/a)**2, 0, r.int(1, 5))])
        need(hi > lo + 1)
        g = lam(inv, y)
        Ar = mp.quad(g, mp.linspace(lo, hi, 6))
        V = mp.pi*mp.quad(lambda u: g(u)**2, mp.linspace(lo, hi, 6))
        need(.5 < V < 5000)
        dom = f'$x>{S("0")}$' if f.has(sp.log) else f'$x\\geq {S("0")}$'
        q.stem = f'<p>The region $R$ is enclosed by the curve $y={q.g("f", f)}$, for {dom}, the $y$-axis and the line{"s" if lo == 0 and f.has(sp.log) else ""} ' + (f'$y={q.g("lo", lo)}$ and ' if f.has(sp.log) else '') + f'$y={q.g("hi", hi)}$.</p>'
        it = tx(inv) if f != x**3/a else r'\sqrt[3]{' + ('' if a == 1 else str(a)) + 'y}'
        A = q.part('<p>Express $x$ in terms of $y$.</p>', 2).ans('expr', inv, it).step('attempt to make $x$ the subject', '(M1)').step(f'$x={it}$', 'A1', (sp.simplify(f.subs(x, inv.subs(y, sp.Rational(3, 2)))), R(3, 2))).note('Undo the operations in reverse order. Take the positive root, since x is not negative.')
        B = q.part('<p>Find the area of $R$.</p>', 2).ans('value', Ar, sf=True).step(rf'$\int_{{{lo}}}^{{{hi}}}{it if not inv.is_Add else chr(92)+"left("+it+chr(92)+"right)"}\,\mathrm{{d}}y$', '(M1)').step(f'$={approx(Ar)}$', 'A1').note('For a region next to the y-axis, integrate x with respect to y, with y-values as limits.', 'Toolbox → Calculus → int(f(x), x, a, b). Use x on the calculator in place of y.')
        C = q.part(f'<p>The region $R$ is rotated through $' + S('2') + '\\pi$ about the $y$-axis. Find the volume of the solid formed.</p>', 3).ans('value', V, sf=True).step(r'attempt to use $\pi\int x^2\,\mathrm{d}y$', '(M1)').step(rf'$\pi\int_{{{lo}}}^{{{hi}}}\left({it}\right)^2\mathrm{{d}}y$', 'A1').step(f'$={approx(V)}$', 'A1').slip(V/mp.pi, 'You left out π.').note('About the y-axis: V = π∫x² dy. Write the integral with its limits before you use the calculator.')
    elif route == 'between_curves':
        a, b = r.int(2, 5), r.int(1, 4)
        f, g = r.choice([(a*sp.sqrt(x), x**2/b), (sp.Integer(a) + 2 - x**2/b, sp.exp(x/a)), (a*sp.sin(x), x/b), (a + ln(x+1), x**2/(2*b)), (sp.Integer(a+3)/(x+1), x/b + R(1, 2)), (a*sp.exp(-x/2) + 1, x**2/b)])
        need(f.subs(x, sp.Float('.05')) > g.subs(x, sp.Float('.05')) or f.subs(x, sp.Float('.3')) > g.subs(x, sp.Float('.3')))
        fl, gl = lam(f), lam(g)
        z = zeros(lambda v: fl(v) - gl(v), mp.mpf('.0301'), mp.mpf(3.1) if f.has(sp.sin) else mp.mpf(12), 600)
        need(len(z) == 1 and z[0] > .7)
        X = z[0]
        need(all(fl(X*i/40) > gl(X*i/40) > -1e-9 for i in range(1, 40)))
        need(abs(X - mp.nint(X)) > .005)
        q.stem = f'<p>The region $R$ is enclosed by the $y$-axis and the curves $y={q.g("f", f)}$ and $y={q.g("g", g)}$, for ' + (f'${S("0")}\\leq x\\leq\\pi$' if f.has(sp.sin) else f'$x\\geq {S("0")}$') + '.</p>'
        if abs(fl(0) - gl(0)) < 1e-12:
            q.stem = q.stem.replace('is enclosed by the $y$-axis and the curves', 'is enclosed by the curves')
        A = q.part(f'<p>Find the $x$-coordinate of the point where the curves intersect, for $x>{S("0")}$.</p>', 2).ans('value', X, f'x={sf3(X)}', sf=True).step('attempt to solve for the point of intersection', '(M1)').step(f'$x={approx(X)}$', 'A1').note('Store the unrounded value: it is a limit of the next integrals.', 'Grapher → Calculate → Find → Intersection.')
        Ar = mp.quad(lambda v: fl(v)-gl(v), mp.linspace(0, X, 6))
        V = mp.pi*mp.quad(lambda v: fl(v)**2-gl(v)**2, mp.linspace(0, X, 6))
        X3 = F_(sf3(X))
        B = q.part('<p>Find the area of $R$.</p>', 2).ans('value', Ar, sf=True, band=mp.quad(lambda v: fl(v)-gl(v), mp.linspace(0, X3, 6))).step(rf'$\int_0^{{{dots(X)}}}\left({tx(f)}-{tx(g) if not g.is_Add else chr(92)+"left("+tx(g)+chr(92)+"right)"}\right)\mathrm{{d}}x$', '(M1)').step(f'$={approx(Ar)}$', 'A1').note('Upper curve minus lower curve, between the limits.')
        bad = mp.pi*mp.quad(lambda v: (fl(v)-gl(v))**2, mp.linspace(0, X, 6))
        C = q.part(f'<p>The region $R$ is rotated through $' + S('360') + r'^\circ$ about the $x$-axis. Find the volume of the solid formed.</p>', 3).ans('value', V, sf=True, band=mp.pi*mp.quad(lambda v: fl(v)**2-gl(v)**2, mp.linspace(0, X3, 6))).step('recognises that the volume is the difference of two solids', '(M1)').step(rf'$\pi\int_0^{{{dots(X)}}}\left(\left({tx(f)}\right)^2-\left({tx(g)}\right)^2\right)\mathrm{{d}}x$', 'A1').step(f'$={approx(V)}$', 'A1').slip(bad, 'You squared the difference. Square each function first, then subtract.')
        C.note('π∫(upper² − lower²) dx. Never square the difference.', 'Toolbox → Calculus → int(…). Keep the limit unrounded.')
    else:
        a, c = r.int(2, 6), r.int(1, 5)
        f, x2, H = r.choice([(x**2/a, a*y, r.int(6, 20)), (x**2/a - c, a*(y+c), r.int(4, 14)), (ln(x), sp.exp(2*y), r.int(1, 3)), (x**4/a, sp.sqrt(a*y), r.int(4, 16))])
        lo = sp.Integer(-c) if f == x**2/a - c else sp.Integer(0)
        g = lam(x2, y)
        vol = lambda h: mp.pi*mp.quad(g, mp.linspace(mp.mpf(int(lo)), mp.mpf(int(lo)) + h, 5))
        full = vol(mp.mpf(H))
        need(10 < full < 9000)
        what = r.choice(['bowl', 'vase', 'glass'])
        q.stem = f'<p>The inside of a {what} is modelled by rotating the curve $y={q.g("f", f)}$, for ${q.g("lo", lo)}\\leq y\\leq {q.g("top", lo+H)}$ and $x\\geq {S("0")}$, through $' + S('360') + r'^\circ$ about the $y$-axis. The $y$-axis is vertical, and all lengths are in centimetres.</p>'
        A = q.part(f'<p>Find the volume of water that the {what} can hold.</p>', 4).ans('value', full, sf=True).step(f'$x^2={tx(x2)}$', 'A1').step(r'attempt to use $\pi\int x^2\,\mathrm{d}y$', '(M1)').step(rf'$\pi\int_{{{lo}}}^{{{lo+H}}}{tx(x2) if not sp.expand(x2).is_Add else tx(sp.factor(x2)) if sp.factor(x2).is_Mul else chr(92)+"left("+tx(x2)+chr(92)+"right)"}\,\mathrm{{d}}y$', '(A1)').step(f'$={approx(full)}$ (cm$^3$)', 'A1').slip(full/mp.pi, 'You left out π.').note('About the y-axis you need x² in terms of y. You do not need x itself.')
        pc = r.choice([25, 30, 40, 50, 60, 75])
        T = full*pc/100
        h = root(lambda u: vol(u) - T, mp.mpf('.001'), mp.mpf(H))
        need(abs(h - mp.nint(h)) > .004)
        B = q.part(f'<p>Water is poured in until the {what} is ${q.g("pc", pc)}\\%$ full, by volume. Find the depth of the water.</p>', 4).ans('value', h, sf=True).step(rf'$\pi\int_{{{lo}}}^{{{"d" if lo == 0 else "d"+signed(lo)}}}{tx(x2) if not sp.expand(x2).is_Add else tx(sp.factor(x2))}\,\mathrm{{d}}y={sf3(T)}\ldots$'.replace(sf3(T)+r'\ldots', dots(T)), 'M1A1').step('attempt to solve for the depth $d$', '(M1)').step(f'$d={approx(h)}$ (cm)', 'A1').slip(H*mp.mpf(pc)/100, 'The sides are curved, so the depth is not in proportion to the volume.')
        B.note('Set the integral up to an unknown depth equal to the required volume, then solve.', 'Grapher: enter int(f(t), t, a, x) and use Intersection, or solve the equation after integrating by hand.')
