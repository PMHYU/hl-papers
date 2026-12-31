import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root, thousands
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_geometry import V, co, col, plane, norm, deg, posn, prim
from .e_statistics import back, F_, inv
from .d_statistics import table
from .i_calculator import vec, dstr, TH, lam, ln_

R, pi, E = sp.Rational, sp.pi, sp.E
x, y, t, n, k = sp.symbols('x y t n k')
LT, GT = '&lt;', '&gt;'
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
br = lambda s: rf'\left({s}\right)'
L1 = lambda m, c, v='x': lin([(m, v), (c, '')])
DASH = "'"
Phi = lambda z: (1 + mp.erf(z/mp.sqrt(2)))/2


def zeros(f, a, b, m=240):
    p = [mp.mpf(a) + (mp.mpf(b)-a)*i/m for i in range(m+1)]
    v = [f(s) for s in p]
    return [root(f, p[i], p[i+1]) for i in range(m) if v[i]*v[i+1] < 0]


@family('func.solve_calc', 'Functions studied with a graph', {'inverse_values': ['SL2.5', 'SL2.10', 'SL5.2'], 'number_of_solutions': ['SL2.4', 'SL2.10', 'SL2.3'], 'composite': ['SL2.5', 'SL2.10', 'SL2.2']}, (2,), 'A', {'inverse_values': 4, 'number_of_solutions': 3, 'composite': 4}, points='')
def solve_calc(q, r, route):
    fi = 'f^{-' + S('1') + '}'
    f1 = 'f^{-1}'
    if route == 'inverse_values':
        kind = r.choice(['cubic', 'exp', 'log'])
        a, c = r.int(2, 9), r.nz(-12, 12)
        if kind == 'cubic':
            f, ft, dom = x**3 + a*x + c, lin([(1, 'x^3'), (a, 'x'), (c, '')]), r'\mathbb{R}'
            d1, why = f'3x^2+{a}', rf'$3x^2\geq0$, so $f{DASH}(x)\geq{a}{GT}0$ for all $x\in\mathbb{{R}}$'
        elif kind == 'exp':
            b = r.int(1, 5)
            f, ft, dom = a*x + b*sp.exp(x) + c, lin([(a, 'x'), (b, r'\mathrm{e}^x'), (c, '')]), r'\mathbb{R}'
            d1, why = lin([(a, ''), (b, r'\mathrm{e}^x')]), rf'${b if b > 1 else ""}\mathrm{{e}}^x{GT}0$, so $f{DASH}(x){GT}{a}{GT}0$ for all $x\in\mathbb{{R}}$'
        else:
            b = r.int(1, 6)
            f, ft, dom = a*x + b*sp.log(x) + c, lin([(a, 'x'), (b, r'\ln x'), (c, '')]), None
            d1, why = rf'{a}+\frac{{{b}}}{{x}}', rf'$\frac{{{b}}}{{x}}{GT}0$ because $x{GT}0$, so $f{DASH}(x){GT}{a}{GT}0$ for all $x$ in the domain'
        q.stem = T(f'<p>The function $f$ is defined by $f(x)=§$, for ${"x&gt;0" if dom is None else "x" + chr(92) + "in" + dom}$.</p>', q.g('f', f, ft))
        fl = lam(f)
        P = q.part("<p>Show that $f'(x)&gt;" + S('0') + "$ for all $x$ in the domain of $f$.</p>", 2).proof()
        P.step(f"$f'(x)={d1}$", 'A1').step(why, 'R1').step('given result', 'AG').note('Differentiate, then explain why each term cannot make the sum negative. A function that is always increasing has an inverse.')
        d = r.int(-15, 40)
        lo, hi = (mp.mpf('0.0001'), mp.mpf(40)) if dom is None else (mp.mpf(-12), mp.mpf(12))
        need(fl(lo) < d < fl(hi))
        u = root(lambda s: fl(s) - d, lo, hi)
        need(abs(u - mp.nint(u)) > .02 and abs(u) > .05)
        P = q.part(T(f'<p>Find the value of ${fi}(§)$.</p>', q.g('d', d)), 2).ans('value', u, sf=True).step(f'attempt to solve $f(x)={d}$', '(M1)').step(f'${approx(u)}$', 'A1')
        P.note('The inverse gives the input that has this output, so solve f(x) = the number. You do not need a formula for the inverse.', 'Grapher → add the horizontal line → Calculate → Intersection.')
        z = root(lambda s: fl(s) - s, lo, hi)
        need(abs(z - mp.nint(z)) > .02 and abs(z) > .05 and abs(z - u) > .05)
        P = q.part(f'<p>The graphs of $y=f(x)$ and $y={fi}(x)$ meet at one point. Find the coordinates of this point.</p>', 3).ans('tuple', (z, z), f'({sf3(z)},\\,{sf3(z)})', sf=True)
        P.step(r'recognises that the point lies on the line $y=x$', '(M1)').step(f'attempt to solve $f(x)=x$ &nbsp; $(x={dots(z)})$', '(M1)').step(f'$({sf3(z)},\\,{sf3(z)})$', 'A1').note('The graph of an inverse is a reflection in y = x. For an increasing function the two graphs can only meet on that line.', 'Grapher → add y = x → Calculate → Intersection.')
    elif route == 'number_of_solutions':
        a, b, c, d = r.int(-4, 4), r.int(-12, 6), r.nz(-6, 6), r.int(-5, 5)
        osc, ot = r.choice([(sp.sin(x), r'\sin x'), (sp.cos(x), r'\cos x')])
        f = x**3 + a*x**2 + b*x + c*osc + d
        fl, g1 = lam(f), lam(sp.diff(f, x))
        st = zeros(g1, -8, 8, 160)
        need(len(st) == 2)
        s1, s2 = st
        M, m = fl(s1), fl(s2)
        need(M - m > 3 and s2 - s1 > 1 and all(abs(v) > .06 for v in (s1, s2, M, m)) and max(abs(M), abs(m)) < 90)
        q.stem = T(r'<p>Consider the function $f(x)=§$, for $x\in\mathbb{R}$, where $x$ is in radians.</p>', q.g('f', f, lin([(1, 'x^3'), (a, 'x^2'), (b, 'x'), (c, ot), (d, '')])))
        pt = lambda u, v: f'({sf3(u)},\\,{sf3(v)})'
        P = q.part('<p>Find the coordinates of the local maximum point and the coordinates of the local minimum point on the graph of $f$.</p>', 4).ans('tuple', (s1, M), pt(s1, M), sf=True).ans('tuple', (s2, m), pt(s2, m), sf=True)
        P.step(f'local maximum ${pt(s1, M)}$ &nbsp; $({dots(s1)},\\;{dots(M)})$', 'A1A1').step(f'local minimum ${pt(s2, m)}$ &nbsp; $({dots(s2)},\\;{dots(m)})$', 'A1A1').note('Draw the graph in radians and use the maximum and minimum tools. Give both coordinates.', 'Settings → Angle measure → Radians. Then Grapher → Calculate → Maximum, and Minimum.')
        P = q.part('<p>Find the set of values of $k$ for which the equation $f(x)=k$ has exactly three solutions.</p>', 2).ans('interval', (m, M), f'{sf3(m)}{LT}k{LT}{sf3(M)}', sf=True)
        P.step('recognises that the line $y=k$ must lie between the two turning points', '(M1)').step(f'${sf3(m)}{LT}k{LT}{sf3(M)}$', 'A1').slip((s1, s2), 'These are x-coordinates. The line y = k is horizontal, so use the y-coordinates.').note('Imagine a horizontal line moving up. It meets the graph three times only between the two turning points.')
        e = r.int(int(mp.ceil(M)) + 3, int(mp.ceil(M)) + 25) if r.random() < .5 else r.int(int(mp.floor(m)) - 25, int(mp.floor(m)) - 3)
        z = zeros(lambda s: fl(s) - e, -9, 9, 180)
        need(len(z) == 1 and abs(z[0]) > .1 and abs(z[0] - mp.nint(z[0])) > .02)
        P = q.part(T('<p>Solve the equation $f(x)=§$.</p>', q.g('e', e)), 2).ans('value', z[0], f'x={sf3(z[0])}', sf=True).step(f'attempt to find where the graph meets $y={e}$', '(M1)').step(f'$x={approx(z[0])}$', 'A1').note('Your answer to part (b) tells you that there is only one solution here.', 'Grapher → add the horizontal line → Calculate → Intersection.')
    else:
        a, b, c = r.int(1, 6), r.nz(-7, 7), r.nz(-9, 6)
        C = c + a
        D = b*b - 4*C
        need(D > 0 and math.isqrt(D)**2 != D)
        x1, x2 = [(-b + s*mp.sqrt(D))/2 for s in (-1, 1)]
        f, g = sp.log(x + a), x**2 + b*x + c
        gt = lin([(1, 'x^2'), (b, 'x'), (c, '')])
        q.stem = T(rf'<p>Let $f(x)=§$, for $x&gt;§$, and $g(x)=§$, for $x\in\mathbb{{R}}$.</p>', q.g('f', f, rf'\ln\left({L1(1, a)}\right)'), q.g('la', -a), q.g('g', g, gt))
        d = r.int(1, 9)
        v = lam(g)(mp.log(d + a))
        need(abs(v) > .05)
        P = q.part(T(r'<p>Find the value of $(g\circ f)(§)$.</p>', q.g('d', d)), 2).ans('value', v, sf=True).step(rf'attempt to find $f({d})$ first: $\ln {d+a}={dots(mp.log(d+a))}$', '(M1)').step(f'${approx(v)}$', 'A1')
        wr = lam(g)(d) + a
        if wr > 0 and abs(mp.log(wr)) > .01:
            P.slip(mp.log(wr), 'This is f(g(x)). In g∘f the function f acts first.')
        P.note('In g∘f, f acts first. Put its unrounded result into g.')
        tt = rf'x{LT}{sf3(x1)}\;\text{{or}}\;x{GT}{sf3(x2)}'
        P = q.part(r'<p>Find the set of values of $x$ for which $(f\circ g)(x)$ is defined.</p>', 3).ans('region', [(-sp.oo, x1), (x2, sp.oo)], tt, sf=True)
        P.step(rf'recognises that $g(x){GT}{-a}$', '(M1)').step(f'critical values ${dots(x1)}$ and ${dots(x2)}$', '(A1)').step(f'${tt}$', 'A1').note('The output of g must be in the domain of f. Solve that inequality.', 'Equations → quadratic for the critical values, or the zeros of the graph.')
        h = lambda s: mp.log(s*s + b*s + C) - mp.exp(s) + a if s*s + b*s + C > 0 else mp.mpf(-10**6)
        e = mp.mpf('1e-9')
        z = zeros(h, -60, x1 - e, 200) + zeros(h, x2 + e, 6, 200)
        z = [s for s in z if abs(h(s)) < 1e-12]
        need(1 <= len(z) <= 2 and all(abs(s) > .05 and -14 < s and min(abs(s - x1), abs(s - x2)) > .01 for s in z))
        P = q.part(r'<p>Solve the equation $(f\circ g)(x)=' + fi + '(x)$.</p>', 4)
        zt = r',\;'.join(f'x={sf3(s)}' for s in z)
        P.ans(*(('value', z[0]) if len(z) == 1 else ('set', z)), zt, sf=True)
        P.step(rf'${f1}(x)={lin([(1, chr(92) + "mathrm{e}^x"), (-a, "")])}$', 'A1').step(rf'attempt to solve $\ln\left({lin([(1, "x^2"), (b, "x"), (C, "")])}\right)={lin([(1, chr(92) + "mathrm{e}^x"), (-a, "")])}$', 'M1')
        P.step(f'${zt}$' + (f' &nbsp; $({",".join((chr(92)+";" if i else "") + dots(s) for i, s in enumerate(z))})$'), 'A2' if len(z) == 1 else 'A1A1').note('Find the inverse of f, then draw both graphs and look on both sides of the gap in the domain.', 'Grapher → add both functions → Calculate → Intersection.')


@family('func.fitted_models', 'Lines, parabolas and growth models', {'arch': ['SL2.6', 'SL2.10'], 'road': ['SL2.1', 'SL2.10'], 'logistic': ['SL2.9', 'SL1.7', 'SL2.10']}, (2,), 'A', {'arch': 3, 'road': 2, 'logistic': 3}, points='ABCD')
def fitted_models(q, r, route):
    if route == 'arch':
        W, H = r.int(8, 24), R(r.int(9, 20), 2)
        need(R(2, 5) <= H/W <= R(4, 5))
        a, b = -4*H/W**2, 4*H/W
        what, vehicle = r.choice([('The entrance to a road tunnel', 'lorry'), ('The opening under a bridge', 'boat'), ('The entrance to a railway tunnel', 'train carriage')])
        q.stem = T('<p>§ has the shape of a parabola. It is $§$ metres wide at its base and $§$ metres high at its highest point. The height of the arch, $y$ metres, at a horizontal distance of $x$ metres from the left end of the base is modelled by $y=ax^2+bx$, where $a,\\,b\\in\\mathbb{R}$.</p>', what, q.g('W', W), q.g('H', H, dstr(H)))
        pic = Axes(-W*.06, W*1.08, -float(H)*.08, float(H)*1.15, 330, 200)
        pic.plot(lambda s: float(a)*s*s + float(b)*s, 0, W).xtick(W, str(W))
        q.figure = pic.svg()
        q.stem += '{FIG}'
        P = q.part('<p>Find the value of $a$ and the value of $b$.</p>', 4)
        same_ = lambda v: sf3(F_(v)) if sp.fraction(v)[1] not in (1, 2, 4, 5, 8, 10) else dstr(v)
        P.ans('tuple', (F_(a), F_(b)), f'a={same_(a)},\\;b={same_(b)}', names=('a', 'b'), sf=True)
        P.step(rf'${W*W}a+{W}b=0$', 'A1', (W*W*a + W*b, 0)).step(rf'uses the highest point, $x={dstr(R(W, 2))}$: &nbsp; ${dstr(R(W*W, 4))}a+{dstr(R(W, 2))}b={dstr(H)}$', 'M1A1', (R(W*W, 4)*a + R(W, 2)*b, H)).step(rf'$a={same_(a)},\;b={same_(b)}$', 'A1').alt('Using the factorised form').step(rf'$y=ax(x-{W})$', 'M1').step(rf'uses the highest point: ${dstr(H)}=a\times {dstr(R(W, 2))}\times\left(-{dstr(R(W, 2))}\right)$', 'M1', (H, a*R(W, 2)*R(-W, 2))).step(rf'$a={same_(a)},\;b={same_(b)}$', 'A1A1').step(rf'<i>Accept the exact values $a={tx(a)}$ and $b={tx(b)}$.</i>').note('The highest point is halfway between the two ends. Two points on the curve give two equations.', 'Equations → system of two equations.')
        w = R(r.int(4, 10), 2)
        need(w < W*R(3, 4))
        xe = (W - w)/2
        he = a*xe**2 + b*xe
        hv = R(round(float(he)*10 + r.choice([-9, -6, -4, -3, 3, 4, 6])), 10)
        need(hv > R(3, 2) and abs(hv - he) > R(1, 5) and hv < H and hv <= R(8, 5)*w)
        P = q.part(T('<p>A § has a rectangular cross-section that is $§$ metres wide and $§$ metres high. It moves through the opening along the middle, and its base is level with the base of the arch. Determine whether the § can pass through.</p>', vehicle, q.g('w', w, dstr(w)), q.g('hv', hv, dstr(hv)), vehicle), 3).proof()
        ok = he > hv
        P.step(f'the edge of the {vehicle} is at $x={dstr(xe)}$', '(A1)', (xe, (W-w)/2)).step(f'$y={approx(F_(he))}$', 'A1', (he, a*xe**2 + b*xe)).step(f'${sf3(F_(he))}{GT if ok else LT}{dstr(hv)}$, so the {vehicle} {"can" if ok else "cannot"} pass through', 'R1').note('The top corners touch first, so test the height of the arch above an edge, not above the middle.')
        lv = R(r.int(int(H), int(2*H) - 3), 2)
        wd = W*mp.sqrt(F_(1 - lv/H))
        ra, rb = [mp.mpf(same_(v)) for v in (a, b)]
        P = q.part(T('<p>Find the width of the arch at a height of $§$ metres above the base.</p>', q.g('lv', lv, dstr(lv))), 2).ans('value', wd, sf=True, band=mp.sqrt(rb**2 + 4*ra*F_(lv))/abs(ra))
        xs = [(W + s*wd)/2 for s in (-1, 1)]
        P.step(f'attempt to solve $y={dstr(lv)}$ &nbsp; $(x={dots(xs[0])},\\;x={dots(xs[1])})$', '(M1)').step(f'${approx(wd)}$ (m)', 'A1', (wd, xs[1]-xs[0])).slip(xs[1], 'This is one of the two x-values. The width is the difference between them.').note('Solve for both values of x at this height and subtract them.', 'Grapher → add the horizontal line → Calculate → Intersection.')
    elif route == 'road':
        A, B, C = [(r.int(-9, 12), r.int(-9, 12)) for _ in range(3)]
        dx, dy = B[0]-A[0], B[1]-A[1]
        need(dx and dy and abs(dx) + abs(dy) >= 8)
        g0 = math.gcd(dx, dy)
        a, b = dy//g0, -dx//g0
        if a < 0:
            a, b = -a, -b
        c = -(a*A[0] + b*A[1])
        e = a*C[0] + b*C[1] + c
        n2 = a*a + b*b
        D = (R(C[0]) - R(a*e, n2), R(C[1]) - R(b*e, n2))
        s = R((D[0]-A[0]), dx)
        need(R(1, 6) < s < R(5, 6) and abs(e) >= 2*math.sqrt(n2) and c != 0 and n2 > 2)
        dist = abs(e)/mp.sqrt(n2)
        need(all(v != 0 for v in D))
        what, link = r.choice([('straight road joins town $A$ to town $B$', 'road'), ('straight railway line joins station $A$ to station $B$', 'path'), ('straight water pipe joins tank $A$ to tank $B$', 'pipe')])
        third = {'road': 'a third town, $C$,', 'path': 'a village, $C$,', 'pipe': 'a farm, $C$,'}[link]
        q.stem = T('<p>On a map, one unit represents one kilometre. A §. The coordinates are $A§$ and $B§$, and § has coordinates $§$.</p>', what, q.g('A', A, co(A)), q.g('B', B, co(B)), third, q.g('C', C, co(C)))
        ln = lin([(a, 'x'), (b, 'y'), (c, '')])
        m = R(dy, dx)
        P = q.part(T('<p>Find the equation of the line $AB$. Give your answer in the form $ax+by+d=0$, where $a,\\,b,\\,d\\in\\mathbb{Z}$.</p>'), 3).ans('eqn', a*x + b*y + c, ln + '=0')
        P.step(f'gradient $={tx(m)}$', '(A1)', (m, R(B[1]-A[1], B[0]-A[0]))).step('attempt to use a point and the gradient', '(M1)').step(f'${ln}=0$', 'A1', (a*A[0]+b*A[1]+c, 0), (a*B[0]+b*B[1]+c, 0)).note('Find the gradient first. Then multiply by the denominator so that every coefficient is an integer.')
        ds = tuple(F_(v) for v in D)
        nice = all(v.q in (1, 2, 4, 5, 10) for v in D)
        dt = '(' + r',\,'.join(dstr(v) if nice else sf3(F_(v)) for v in D) + ')'
        P = q.part(T('<p>A new straight § is built from $C$. It meets the line $AB$ at right angles at the point $D$. Find the coordinates of $D$.</p>', link), 4).ans('tuple', ds, dt, sf=True)
        m2 = -1/m
        l2 = lin([(b, 'x'), (-a, 'y'), (-(b*C[0] - a*C[1]), '')])
        P.step(f'gradient of $CD={tx(m2)}$', 'A1', (m*m2, -1)).step(f'line $CD$: ${l2}=0$', 'A1', (b*C[0] - a*C[1] - (b*C[0] - a*C[1]), 0)).step('attempt to solve the two equations', '(M1)').step(f'$D{dt}$' + ('' if nice else f' &nbsp; $({dots(ds[0])},\\;{dots(ds[1])})$'), 'A1').note('Perpendicular gradients multiply to −1. Write the line through C and find where the two lines meet.', 'Equations → system of two equations.')
        P = q.part(T('<p>Find the length of the new §, in kilometres.</p>', link), 2).ans('value', dist, sf=True, band=mp.hypot(*[mp.mpf(back(u)) - w for u, w in zip(ds, C)])).step('attempt to use the distance formula with $C$ and $D$', '(M1)').step(f'${approx(dist)}$ (km)', 'A1', (dist, mp.hypot(ds[0]-C[0], ds[1]-C[1]))).note('Use the unrounded coordinates of D.')
    else:
        what, var, unit, full = r.choice([('The number of fish in a lake', 'fish', 'months', 'fish in the lake'), ('The number of rabbits on an island', 'rabbits', 'months', 'rabbits on the island'), ('The number of people in a town who have heard a rumour', 'people', 'days', 'people who have heard the rumour'), ('The number of users of a new website', 'users', 'weeks', 'users of the website'), ('The number of plants in a field that have a disease', 'plants', 'days', 'plants that have the disease')])
        L = r.int(12, 95)*100
        C_ = r.int(5, 49)
        need(L % (C_+1) == 0)
        N0 = L//(C_+1)
        t1 = r.int(2, 9)
        k_ = r.uniform(.12, .6)
        N1 = int(round(L/(1 + C_*math.exp(-k_*t1))))
        need(N0*1.4 < N1 < .7*L)
        K = mp.log(mp.mpf(C_)*N1/(L-N1))/t1
        q.stem = T(rf'<p>§, $N$, is modelled by $N(t)=\dfrac{{§}}{{1+a\mathrm{{e}}^{{-kt}}}}$, where $t$ is the time in § and $a$ and $k$ are positive constants. When $t=0$ the value of $N$ is $§$, and when $t=§$ the value of $N$ is $§$.</p>', what, q.g('L', L, TH(L)), unit, q.g('N0', N0, TH(N0)), q.g('t1', t1), q.g('N1', N1, TH(N1)))
        P = q.part('<p>Find the value of $a$.</p>', 2).ans('value', sp.Integer(C_), f'a={C_}').step(rf'$\frac{{{TH(L)}}}{{1+a}}={TH(N0)}$', '(M1)', (R(L, 1+C_), N0)).step(f'$a={C_}$', 'A1').slip(sp.Integer(C_+1), 'This is 1 + a.').note('Put t = 0. The power of e becomes 1.')
        P = q.part('<p>Find the value of $k$.</p>', 2).ans('value', K, f'k={sf3(K)}', sf=True).step(rf'$\frac{{{TH(L)}}}{{1+{C_}\mathrm{{e}}^{{-{t1}k}}}}={TH(N1)}$', '(M1)', (L/(1 + C_*mp.exp(-t1*K)), N1)).step(f'$k={approx(K)}$', 'A1').note('Substitute the second pair of values and solve with technology or with logarithms.', 'Grapher → draw both sides → Calculate → Intersection.')
        pc = r.choice([50, 60, 75, 80, 90, 95])
        tt = mp.log(mp.mpf(C_)*pc/(100-pc))/K
        need(tt > t1 + 1)
        tb = mp.log(mp.mpf(C_)*pc/(100-pc))/back(K)
        P = q.part(T(rf'<p>Find the value of $t$ when the number of § reaches $§\%$ of $§$.</p>', full, q.g('pc', pc), q.g('L', L, TH(L))), 3).ans('value', tt, f't={sf3(tt)}', sf=True, band=tb)
        P.step(rf'$N={TH(int(L*pc/100)) if L*pc % 100 == 0 else dstr(R(L*pc, 100))}$', '(A1)').step('attempt to solve their equation for $t$', '(M1)').step(f'$t={approx(tt)}$', 'A1').note('Keep the unrounded value of k. A rounded value can change the third figure of the time.', 'Grapher → add the horizontal line → Calculate → Intersection.')
        P = q.part(T('<p>Interpret the value $§$ in the context of the model.</p>', q.g('L', L, TH(L))), 1).proof().step(f'it is the number of {full} that the model approaches after a long time (the limiting number, which is never reached)', 'A1').note('As t increases, the power of e approaches 0, so N approaches the number on top.')


@family('stat.samples', 'Samples and summaries of data', {'stratified': ['SL4.1', 'SL4.3'], 'unknown_frequencies': ['SL4.3', 'SL4.2'], 'box_plot': ['SL4.2', 'SL4.3', 'SL4.1']}, (2,), 'A', {'stratified': 2, 'unknown_frequencies': 3, 'box_plot': 2}, points='')
def samples(q, r, route):
    if route == 'stratified':
        place, gr, who, what, unit, lo, hi = r.choice([
            ('A sports club', ('juniors', 'adults', 'seniors'), 'members', 'the number of hours that they train each week', 'hours', 2, 9),
            ('A company', ('engineers', 'salespeople', 'managers'), 'employees', 'the time that they take to travel to work', 'minutes', 15, 55),
            ('A school', ('beginners', 'improvers', 'experts'), 'chess players', 'the number of games that they play each month', 'games', 6, 28),
            ('A hospital', ('nurses', 'doctors', 'technicians'), 'members of staff', 'the number of hours that they sleep each night', 'hours', 5, 8)])
        s = r.choice([20, 24, 30, 40, 50, 60])
        f = r.choice([4, 5, 6, 8, 10])
        m = [r.int(3, s-6) for _ in range(2)]
        m.append(s - sum(m))
        need(m[2] >= 3 and len(set(m)) == 3)
        N = [i*f for i in m]
        tot = s*f
        q.stem = T('<p>§ has $§$ §: $§$ §, $§$ § and $§$ §. A researcher wants to choose a sample of $§$ of them.</p>', place, q.g('tot', tot), who, q.g('N1', N[0]), gr[0], q.g('N2', N[1]), gr[1], q.g('N3', N[2]), gr[2], q.g('s', s))
        P = q.part('<p>The researcher first considers choosing people at regular intervals from an alphabetical list of all the names, after a random starting point. Write down the name of this sampling method.</p>', 1).proof().step('systematic sampling', 'A1').note('Regular intervals from a list means systematic. Random numbers for everyone would be simple random sampling.')
        P = q.part(T('<p>The researcher decides to use stratified sampling. Find the number of §, § and § in the sample.</p>', *gr), 3).ans('tuple', tuple(sp.Integer(i) for i in m), r',\;'.join(rf'\text{{{g}}}={i}' for g, i in zip(gr, m)), names=tuple(gr))
        P.step(rf'$\frac{{{s}}}{{{tot}}}={tx(R(s, tot))}$', '(M1)').step(f'${P.answers[0].tex}$', 'A2').step('<i>Award <b>A1</b> if only one or two of the numbers are correct.</i>').note('Each group has the same fraction in the sample as in the whole population. Check that the three numbers add up to the sample size.')
        mu = [R(r.int(lo*10, hi*10), 10) for _ in range(3)]
        need(len(set(mu)) == 3)
        M = sum(a*b for a, b in zip(m, mu))/s
        need(abs(F_(M) - F_(sum(mu)/3)) > .05*(1 if hi < 10 else 4))
        P = q.part(T('<p>The researcher asks the people in the stratified sample about §. The mean is $§$ § for the §, $§$ § for the § and $§$ § for the §. Find the mean for the whole sample.</p>', what, q.g('mu1', mu[0], dstr(mu[0])), unit, gr[0], q.g('mu2', mu[1], dstr(mu[1])), unit, gr[1], q.g('mu3', mu[2], dstr(mu[2])), unit, gr[2]), 3).ans('value', F_(M), sf=True)
        P.step('attempt to find the total for at least one group', '(M1)').step(rf'$\frac{{{"+".join(f"{a}" + chr(92) + f"times {dstr(b)}" for a, b in zip(m, mu))}}}{{{s}}}$', '(A1)', (sum(a*b for a, b in zip(m, mu))/s, M)).step(f'$={approx(F_(M))}$ ({unit})', 'A1').slip(F_(sum(mu)/3), 'The groups have different sizes, so you cannot average the three means.').note('Turn each mean into a total, add the totals and divide by the size of the whole sample.')
    elif route == 'unknown_frequencies':
        what, unit, v0 = r.choice([('The number of goals scored by a team in each match of a season', 'goals', 0), ('The number of books read by each student in a class during the holidays', 'books', 0), ('The number of people in each car that passes a school', 'people', 1), ('The number of letters delivered to each house in a street', 'letters', 0), ('The score of each player in a game', 'points', 1)])
        c = r.int(5, 6)
        f = [r.int(2, 14) for _ in range(c)]
        vals = [v0 + i for i in range(c)]
        i, j = sorted(r.sample(range(1, c), 2))
        N = sum(f)
        need(N in (20, 25, 30, 32, 40, 50))
        s1, s2 = sum(a*b for a, b in zip(vals, f)), sum(a*a*b for a, b in zip(vals, f))
        mean = R(s1, N)
        need(f[i] != f[j] and v0 + i > 0 and (1000*mean).q == 1 and mean.q > 1)
        sd = mp.sqrt(F_(R(s2, N) - mean**2))
        noun = {'goals': 'matches', 'books': 'students', 'people': 'cars', 'letters': 'houses', 'points': 'players'}[unit]
        head = {'goals': 'Number of goals', 'books': 'Number of books', 'people': 'Number of people', 'letters': 'Number of letters', 'points': 'Score'}[unit]
        cells = ['$p$' if h == i else '$q$' if h == j else '$' + q.g(f'f{h}', f[h]) + '$' for h in range(c)]
        q.stem = f'<p>{what} is recorded. The results are shown in the table, where $p$ and $q$ are unknown frequencies.</p>' + table([head] + ['$' + q.g(f'v{h}', vals[h]) + '$' for h in range(c)], ['Frequency'] + cells) + T('<p>There are $§$ § in total, and the mean is $§$.</p>', q.g('N', N), noun, q.g('mean', mean, dstr(mean)))
        rest, rs = N - f[i] - f[j], s1 - vals[i]*f[i] - vals[j]*f[j]
        P = q.part('<p>Find the value of $p$ and the value of $q$.</p>', 4).ans('tuple', (sp.Integer(f[i]), sp.Integer(f[j])), f'p={f[i]},\\;q={f[j]}', names=('p', 'q'))
        P.step(f'${lin([(1, "p"), (1, "q")])}+{rest}={N}$', 'A1', (f[i]+f[j]+rest, N)).step(rf'$\frac{{{lin([(vals[i], "p"), (vals[j], "q")])}+{rs}}}{{{N}}}={dstr(mean)}$', 'M1A1', (R(vals[i]*f[i] + vals[j]*f[j] + rs, N), mean)).step(rf'$p={f[i]},\;q={f[j]}$', 'A1').note('The total number gives one equation and the mean gives another. Multiply the mean by the total number first.', 'Equations → system of two equations.')
        P = q.part('<p>Find the standard deviation of these data.</p>', 2).ans('value', sd, sf=True).step('attempt to use the frequencies in a calculator', '(M1)').step(f'${approx(sd)}$', 'A1').slip(sd**2, 'This is the variance. Take the square root.').slip(sd*mp.sqrt(mp.mpf(N)/(N-1)), 'Use the standard deviation σ, not the sample standard deviation s.').note('Enter the values and frequencies as two lists. Use the symbol σ, not s.', 'Statistics → Data → Stats → Standard deviation.')
        a, b = r.int(2, 6), r.nz(-3, 12)
        P = q.part(T('<p>Each value $x$ in the data is replaced by $§$. Find the mean and the standard deviation of the new data.</p>', q.g('new', a*x + b)), 2).ans('value', F_(a*mean + b), sf=True, tex=(dstr(a*mean+b) if len(dstr(a*mean+b)) < 8 else sf3(F_(a*mean+b)))).ans('value', a*sd, sf=True, band=a*back(sd))
        P.step(rf'mean $={a}\times {dstr(mean)}{signed(b)}={P.answers[0].tex}$', 'A1', (a*mean+b, a*R(s1, N)+b)).step(rf'standard deviation $={a}\times {dots(sd)}={approx(a*sd)}$', 'A1').slip(a*sd + b, 'Adding a constant moves all the data but does not change the spread.').note('Multiplying changes both the mean and the standard deviation. Adding a constant changes only the mean.')
    else:
        what, unit, conv, new, ca, cb, lo, st = r.choice([
            ('midday temperatures, in degrees Celsius, in a city', '°C', 'converted to degrees Fahrenheit using $F=§C§$', '°F', R(9, 5), 32, 6, 1),
            ('distances, in kilometres, of the journeys made by a taxi', 'km', 'used to find the cost of each journey in euros, $C$, with the formula $C=§d§$, where $d$ is the distance in kilometres', 'euros', R(r.choice([12, 14, 15, 18]), 10), r.choice([3, 4, 5]), 2, 1),
            ('masses, in kilograms, of parcels sent by a shop', 'kg', 'used to find the cost of sending each parcel in euros, $C$, with the formula $C=§m§$, where $m$ is the mass in kilograms', 'euros', R(r.choice([6, 8, 12, 15]), 10), r.choice([2, 3, 4]), 1, 1)])
        a0 = r.int(lo, lo + 4)
        q1 = a0 + r.int(2, 5)
        md = q1 + r.int(1, 5)
        q3 = md + r.int(1, 5)
        iqr = q3 - q1
        fence = q3 + R(3, 2)*iqr
        mx = int(fence) + r.choice([-2, -1, 1, 2, 3, 4])
        need(mx > q3 + 2 and iqr >= 3 and q1 - R(3, 2)*iqr < a0 and mx != fence)
        N = r.choice([40, 48, 60, 80, 100, 120])
        ax = Axes(a0 - 2, mx + 2, 0, 3, 360, 120)
        X = lambda v: ax.X(v)
        o = []
        ln = lambda x0, y0, x1, y1: o.append(f'<line x1="{x0:.1f}" y1="{y0}" x2="{x1:.1f}" y2="{y1}" stroke="#111" stroke-width="1.4"/>')
        ln(X(a0), 40, X(q1), 40); ln(X(q3), 40, X(mx), 40); ln(X(a0), 32, X(a0), 48); ln(X(mx), 32, X(mx), 48); ln(X(md), 26, X(md), 54)
        o.append(f'<rect x="{X(q1):.1f}" y="26" width="{X(q3)-X(q1):.1f}" height="28" fill="none" stroke="#111" stroke-width="1.4"/>')
        ln(X(a0-2), 74, X(mx+2), 74)
        for v in range(a0-2, mx+3):
            ln(X(v), 74, X(v), 79 if v % 5 else 82)
        for v in range(a0-2, mx+3):
            if v % 5 == 0:
                o.append(f'<text x="{X(v):.1f}" y="97" text-anchor="middle" font-family="Times New Roman,serif" font-size="13" fill="#111">{v}</text>')
        q.figure = f'<svg class="fig" viewBox="0 0 384 104" width="384">{"".join(o)}</svg>'
        q.stem = T('<p>The box-and-whisker diagram shows the §. There are $§$ values. The smallest value is $§$, the lower quartile is $§$, the median is $§$, the upper quartile is $§$ and the largest value is $§$.</p>', what, q.g('N', N), q.g('a0', a0), q.g('q1', q1), q.g('md', md), q.g('q3', q3), q.g('mx', mx)) + '{FIG}'
        out = mx > fence
        P = q.part('<p>Determine whether the largest value is an outlier.</p>', 3).proof()
        P.step(f'interquartile range $={q3}-{q1}={iqr}$', '(A1)').step(rf'${q3}+1.5\times {iqr}={dstr(fence)}$', 'M1', (fence, q3 + R(3, 2)*iqr)).step(f'${mx}{GT if out else LT}{dstr(fence)}$, so the largest value is {"" if out else "not "}an outlier', 'R1').note('An outlier is more than 1.5 × IQR above the upper quartile or below the lower quartile. Show the limit and the comparison.')
        P = q.part(T('<p>Estimate the number of values that are greater than $§$.</p>', q.g('q1', q1)), 2).ans('value', sp.Integer(N*3//4)).step(rf'recognises that about $75\%$ of the values are greater than the lower quartile', '(M1)').step(f'${N*3//4}$', 'A1').slip(sp.Integer(N//4), 'This is the number below the lower quartile.').note('Each of the four parts of the diagram holds about a quarter of the data.')
        P = q.part(T('<p>The values are ' + conv + '. Find the median and the interquartile range of the new values.</p>', q.g('ca', ca, dstr(ca)), q.g('cb', cb, signed(cb))), 3).ans('value', ca*md + cb, dstr(ca*md + cb)).ans('value', ca*iqr, dstr(ca*iqr))
        P.step(rf'median $={dstr(ca)}\times {md}+{cb}={dstr(ca*md+cb)}$', 'A1', (ca*md + cb, ca*md + cb)).step(rf'interquartile range $={dstr(ca)}\times {iqr}$', '(M1)').step(f'$={dstr(ca*iqr)}$', 'A1').slip(ca*iqr + cb, 'The added constant moves both quartiles, so it cancels in the difference.').note('The median follows the whole formula. A spread, such as the interquartile range, is changed only by the multiplier.')


@family('stat.standardised', 'Standardised values and regression lines', {'two_tests': ['SL4.12', 'SL4.9'], 'quartiles': ['SL4.12', 'SL4.9', 'SL4.2'], 'two_lines': ['SL4.10', 'SL4.4']}, (2,), 'A', {'two_tests': 3, 'quartiles': 4, 'two_lines': 3}, points='')
def standardised(q, r, route):
    if route == 'two_tests':
        name, he, s1, s2 = r.choice([('Ana', 'her', 'mathematics', 'physics'), ('Leo', 'his', 'history', 'geography'), ('Sara', 'her', 'chemistry', 'biology'), ('Noah', 'his', 'economics', 'French')])
        m1, sd1 = r.int(48, 68), r.int(6, 14)
        a = m1 + r.nz(-20, 24)
        z = R(a - m1, sd1)
        need(R(2, 5) < abs(z) < R(11, 5) and a <= 97 and z.q > 1)
        m2 = r.int(45, 72)
        b = m2 + (1 if z > 0 else -1)*r.int(4, 24)
        sd2 = (b - m2)/z
        need(5 < sd2 < 16 and b <= 97 and m2 != m1)
        q.stem = T('<p>The marks in a § test are normally distributed with mean $§$ and standard deviation $§$. § has a mark of $§$ in this test.</p>', s1, q.g('m1', m1), q.g('sd1', sd1), name, q.g('a', a))
        zt = dstr(z) if z.q in (1, 2, 4, 5, 8, 10, 20) else sf3(F_(z))
        P = q.part(T("<p>Find the standardised value ($z$-value) of §'s mark.</p>", name), 2).ans('value', F_(z), zt, sf=True).step(rf'$\frac{{{a}-{m1}}}{{{sd1}}}$', '(M1)').step(f'$={approx(F_(z))}$' if zt == sf3(F_(z)) else f'$={zt}$', 'A1').note('Subtract the mean and divide by the standard deviation. A negative value means below the mean.')
        P = q.part(T("<p>The marks in a § test are normally distributed with mean $§$. § has a mark of $§$ in this test, and the standardised value of § mark is the same as in the § test. Find the standard deviation of the marks in the § test.</p>", s2, q.g('m2', m2), name, q.g('b', b), he, s1, s2), 2).ans('value', F_(sd2), sf=True, band=(b-m2)/back(F_(z))).step(rf'$\frac{{{b}-{m2}}}{{\sigma}}={dots(F_(z))}$', '(M1)').step(rf'$\sigma={approx(F_(sd2))}$', 'A1', ((b-m2)/sd2, z)).note('Write the same formula with the numbers of the second test and solve for σ.')
        c = r.int(40, 85)
        pr = Phi((c - m2)/F_(sd2))
        need(.06 < pr < .94)
        P = q.part(T('<p>Find the probability that a randomly chosen student has a mark of less than $§$ in the § test.</p>', q.g('c', c), s2), 2).ans('value', pr, sf=True, band=Phi((c-m2)/back(F_(sd2)))).step(rf'attempt to use the normal distribution with mean ${m2}$ and standard deviation ${dots(F_(sd2))}$', '(M1)').step(f'${approx(pr)}$', 'A1').slip(1 - pr, 'This is the probability of a higher mark.').note('Use the unrounded standard deviation.', 'Distributions → Normal → set μ and σ → area to the left.')
        pc = r.choice([5, 8, 10, 12, 15, 20])
        w = m1 + sd1*inv(1 - mp.mpf(pc)/100)
        P = q.part(T(r'<p>In the § test, the top $§\%$ of the students receive a prize. Find the lowest mark that receives a prize. Give your answer to three significant figures.</p>', s1, q.g('pc', pc)), 2).ans('value', w, sf=True).step(rf'attempt to solve $\mathrm{{P}}(X{LT}w)={dstr(R(100-pc, 100))}$', '(M1)').step(f'$w={approx(w)}$', 'A1').slip(m1 - sd1*inv(1 - mp.mpf(pc)/100), 'This mark cuts off the lowest students. The prize is for the highest.').note('The top part is on the right, so the area on the left is 1 minus that proportion.', 'Distributions → Normal → enter the area and read the value of x.')
    elif route == 'quartiles':
        what, unit, lo, hi = r.choice([('The lengths, $X$ cm, of the fish in a lake', 'cm', 18, 45), ('The masses, $X$ grams, of the apples from a farm', 'grams', 110, 210), ('The times, $X$ minutes, that visitors spend in a museum', 'minutes', 50, 120), ('The heights, $X$ cm, of the sunflowers in a field', 'cm', 140, 230)])
        m = R(r.int(2*lo, 2*hi), 2)
        h = R(r.int(4, 30), 2)
        need(m/10 > h > m/40)
        a, b = m - h, m + h
        sd = F_(h)/inv(mp.mpf(3)/4)
        q.stem = T('<p>§ are normally distributed. The lower quartile is $§$ and the upper quartile is $§$.</p>', what, q.g('a', a, dstr(a)), q.g('b', b, dstr(b)))
        P = q.part('<p>Write down the mean of $X$.</p>', 1).ans('value', m, dstr(m)).step(f'${dstr(m)}$ ({unit})', 'A1').note('A normal distribution is symmetrical, so the mean is halfway between the quartiles.')
        P = q.part('<p>Find the standard deviation of $X$.</p>', 3).ans('value', sd, sf=True).step(rf'$z={dots(inv(mp.mpf(3)/4))}$', '(A1)').step(rf'$\frac{{{dstr(b)}-{dstr(m)}}}{{\sigma}}={dots(inv(mp.mpf(3)/4))}$', '(M1)').step(rf'$\sigma={approx(sd)}$ ({unit})', 'A1').slip(F_(2*h), 'This is the interquartile range, not the standard deviation.').note('A quarter of the values are above the upper quartile. Find its z-value, then solve for σ.', 'Distributions → Normal with μ = 0 and σ = 1 → area to the left 0.75.')
        nn = r.choice([500, 800, 1000, 1200, 2000, 2500, 3000, 4000])
        up = b + 3*h
        p = 2*(1 - Phi((F_(up) - F_(m))/sd))
        P = q.part(T('<p>A value is an outlier if it is more than $§$ times the interquartile range below the lower quartile or above the upper quartile. A random sample of $§$ values is taken. Find the expected number of outliers in the sample.</p>', q.g('of', R(3, 2), '1.5'), q.g('nn', nn, TH(nn))), 4).ans('value', nn*p, sf=True, band=nn*2*(1 - Phi((F_(up)-F_(m))/back(sd))))
        P.step(f'limits ${dstr(a - 3*h)}$ and ${dstr(up)}$', '(A1)', (a - R(3, 2)*(b-a), a - 3*h), (b + R(3, 2)*(b-a), up)).step(f'attempt to find the probability of a value outside the limits', '(M1)').step(f'${dots(p)}$', '(A1)').step(rf'${TH(nn)}\times {dots(p)}={approx(nn*p)}$', 'A1').slip(nn*p/2, 'Outliers can be at both ends. Double the probability.').note('Find the two limits, then the probability outside both. The expected number is the size of the sample multiplied by this probability.', 'Distributions → Normal → area outside the two limits.')
    else:
        ctx = r.choice([('height, $x$ cm, and the arm span, $y$ cm,', 'basketball players', 'arm span', 'height', 'cm', 'cm', 165, 195, (1, 2)),
                        ('age, $x$ years, and the maximum heart rate, $y$ beats per minute,', 'runners', 'maximum heart rate', 'age', 'beats per minute', 'years', 25, 55, (-1, 180)),
                        ('daily temperature, $x$ °C, and the number of ice creams sold that day, $y$,', 'days', 'number of ice creams sold', 'temperature', '', '°C', 16, 29, (6, 0)),
                        ('floor area, $x$ m², and the monthly rent, $y$ euros,', 'flats', 'monthly rent', 'floor area', 'euros', 'm²', 40, 95, (11, 150))])
        big, who, yn, xn, yu, xu, lo, hi, (sl, off) = ctx
        xm = r.int(lo, hi)
        a = R(round(sl*r.uniform(.75, 1.15)*100), 100)
        r2 = r.uniform(.72, .95)
        c = R(round(r2/float(a)*(1000 if abs(a) < 3 else 10000)), 1000 if abs(a) < 3 else 10000)
        ym0 = {'arm span': xm + r.int(-2, 6), 'maximum heart rate': 220 - xm + r.int(-5, 5), 'number of ice creams sold': 6*xm + r.int(-20, 30), 'monthly rent': 11*xm + r.int(50, 300)}[yn]
        b, d = ym0 - a*xm, xm - c*ym0
        b, d = R(round(float(b)*10), 10), R(round(float(d)*10), 10)
        need(R(7, 10) < a*c < R(24, 25) and b != 0 and d != 0 and a.q > 1)
        ys = (a*d + b)/(1 - a*c)
        xs = c*ys + d
        need(abs(xs - xm) < 4*max(1, xm//40) and abs(ys - ym0) < max(6, ym0*.06))
        nn = r.int(9, 30)
        dl = lambda co_, v, k0: ('-' if co_ < 0 else '') + dstr(abs(co_)) + v + ('+' if k0 > 0 else '-') + dstr(abs(k0))
        q.stem = T('<p>The § are recorded for $§$ §. The regression line of $y$ on $x$ is $y=§$, and the regression line of $x$ on $y$ is $x=§$.</p>', big, q.g('nn', nn), who, q.g('L1', a*x + b, dl(a, 'x', b)), q.g('L2', c*y + d, dl(c, 'y', d)))
        xf, yf = F_(xs), F_(ys)
        P = q.part(r'<p>Find the mean value of $x$ and the mean value of $y$.</p>', 3).ans('tuple', (xf, yf), rf'\bar{{x}}={sf3(xf)},\;\bar{{y}}={sf3(yf)}', names=('mean of x', 'mean of y'), sf=True)
        P.step('recognises that both lines pass through the mean point and attempts to find where they meet', '(M1)').step(rf'$\bar{{x}}={sf3(xf)},\;\bar{{y}}={sf3(yf)}$ &nbsp; $({dots(xf)},\;{dots(yf)})$', 'A1A1').note('Both regression lines always pass through the point of the two means, so find the intersection.', 'Equations → system of two equations.')
        y0 = int(round(float(ys)*r.uniform(.94, 1.06)))
        ex = F_(c*y0 + d)
        need(y0 != round(float(ys)))
        wrong = F_((y0 - b)/a)
        one = {'basketball players': 'player', 'runners': 'runner', 'days': 'day', 'flats': 'flat'}[who]
        say = {'player': 'Another player has an arm span of $§$ cm. Use the more suitable line to estimate the height of this player.', 'runner': 'Another runner has a maximum heart rate of $§$ beats per minute. Use the more suitable line to estimate the age of this runner.',
               'day': 'On another day, $§$ ice creams are sold. Use the more suitable line to estimate the temperature on this day.', 'flat': 'Another flat has a monthly rent of $§$ euros. Use the more suitable line to estimate the floor area of this flat.'}[one]
        P = q.part(T(f'<p>{say}</p>', q.g('y0', y0)), 2).ans('value', ex, sf=True).step(f'uses the line of $x$ on $y$ with $y={y0}$', '(M1)').step(f'${approx(ex)}$' + (f' ({xu})' if xu else ''), 'A1')
        if abs(wrong - ex) > .006*abs(ex):
            P.slip(wrong, 'You used the line of y on x. To estimate x from y, use the line of x on y.')
        P.note('Choose the line by what you want to find: to estimate x, use the line of x on y.')
        P = q.part('<p>Find the sum of the $x$-values in the original data.</p>', 1).ans('value', nn*xf, sf=True, band=nn*back(xf)).step(rf'${nn}\times {dots(xf)}={approx(nn*xf)}$', 'A1').note('The sum is the number of values multiplied by the mean.')
        y9 = int(round(float(ys)*r.choice([1.6, 1.8, 2.1])))
        P = q.part(T('<p>All the values of $y$ in the original data are between $§$ and $§$. Explain why it would not be reliable to use either line for a § with $y=§$.</p>', q.g('ylo', int(float(ys)*.8)), q.g('yhi', int(float(ys)*1.25)), one, q.g('y9', y9)), 1).proof().step(f'${y9}$ is outside the range of the data, so this would be extrapolation', 'R1').note('Say that the value is outside the range of the data. The word “extrapolation” is enough with that reason.')


@family('vec.planes_calc', 'Planes, angles and reflections', {'two_planes': ['AHL3.18', 'AHL3.17', 'AHL3.14'], 'reflection': ['AHL3.18', 'AHL3.14'], 'pyramid': ['AHL3.17', 'AHL3.16', 'AHL3.18']}, (2,), 'A', {'two_planes': 3, 'reflection': 4, 'pyramid': 4}, points='ABCFV')
def planes_calc(q, r, route):
    ang = lambda a, b: deg(mp.acos(abs(F_(a.dot(b)))/(norm(a)*norm(b))))
    if route == 'two_planes':
        n1, n2 = vec(r, 5), vec(r, 5)
        n1, n2 = posn(prim(n1)), posn(prim(n2))
        d = n1.cross(n2)
        need(any(d) and all(n1) and list(n2).count(0) <= 1)
        d = prim(d)
        need(max(map(abs, d)) <= 25)
        A = vec(r, 5, 3)
        c1, c2 = n1.dot(A), n2.dot(A)
        an = ang(n1, n2)
        need(8 < an < 87 and c1 and c2)
        q.stem = T(r'<p>The planes $\Pi_1$ and $\Pi_2$ have equations $§$ and $§$.</p>', plq(q, 'n1', 'c1', n1, c1), plq(q, 'n2', 'c2', n2, c2))
        P = q.part(r'<p>Find the acute angle between $\Pi_' + S('1') + r'$ and $\Pi_' + S('2') + '$.</p>', 4).ans('value', an, sf3(an) + r'^\circ', sf=True)
        P.step(f'normal vectors ${col(n1)}$ and ${col(n2)}$', '(A1)').step('attempt to find the angle between the normal vectors', '(M1)').step(rf'$\cos\theta=\frac{{{abs(n1.dot(n2))}}}{{\sqrt{{{n1.dot(n1)}}}\sqrt{{{n2.dot(n2)}}}}}$', '(A1)').step(rf'${sf3(an)}^\circ$ &nbsp; $({dots(an)}^\circ)$ &nbsp; (or ${sf3(mp.radians(an))}$ radians)', 'A1').slip(90 - an, 'The angle between two planes is the angle between their normals. Do not subtract it from 90°.').note('The angle between two planes equals the angle between their normals. Use the modulus of the scalar product to get the acute angle.')
        lt = ln_(A, d)
        P = q.part(r'<p>Find a vector equation of the line in which $\Pi_' + S('1') + r'$ and $\Pi_' + S('2') + '$ meet.</p>', 4).ans('line', (tuple(A), tuple(d)), lt)
        P.step('attempt to find a point that is in both planes', '(M1)').step(f'for example $({",".join((chr(92)+"," if i else "") + str(c) for i, c in enumerate(A))})$', 'A1').step(rf'direction ${col(n1)}\times{col(n2)}={col(n1.cross(n2))}$', 'A1').step(f'${lt}$ &nbsp; (or equivalent)', 'A1').note('The direction is the vector product of the normals. For a point, choose a value for one coordinate and solve for the other two. Begin your answer with r =.', 'Equations → system of equations with three unknowns gives the whole line.')
    elif route == 'reflection':
        n_, A = posn(prim(vec(r, 4))), vec(r, 7)
        need(all(n_))
        c = r.nz(-20, 20)
        n2 = n_.dot(n_)
        s = R(c - n_.dot(A), n2)
        F = A + s*n_
        A2 = A + 2*s*n_
        need(s != 0 and abs(s) < 4 and s.q in (1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 14) and abs(s) > R(1, 4))
        q.stem = T(r'<p>The plane $\Pi$ has equation $§$, and the point $A$ has coordinates $§$.</p>', plq(q, 'n', 'c', n_, c), q.g('A', tuple(A), co(A)))
        lt = ln_(A, n_)
        nice = lambda W: all(v.q in (1, 2, 4, 5, 10) for v in W)
        show = lambda W: co(W) if nice(W) else r'\left(' + r',\,'.join(tx(v) if v.q == 1 else sf3(F_(v)) for v in W) + r'\right)'
        more = lambda W: '' if nice(W) else ' &nbsp; (exact values $' + r',\;'.join(tx(v) for v in W) + '$)'
        P = q.part(r'<p>Write down a vector equation of the line through $A$ that is perpendicular to $\Pi$.</p>', 2).ans('line', (tuple(A), tuple(n_)), lt).step(f'${lt}$', 'A1A1').step(r'<i>Award <b>A1</b> for the point and <b>A1</b> for the direction. Award at most <b>A1A0</b> if “$\boldsymbol{r}=$” is missing.</i>').note('The normal vector of the plane is the direction of the line. Read it from the coefficients of x, y and z.')
        P = q.part(r'<p>Hence find the coordinates of the point $F$ where this line meets $\Pi$.</p>', 3).ans('tuple', tuple(F), show(F), sf=True)
        bits = ''.join((('-' if n_[i] < 0 else '+' if i else '') + ('' if abs(n_[i]) == 1 else str(abs(n_[i]))) + br(lin([(A[i], ''), (n_[i], r'\lambda')]))) for i in range(3))
        P.step(f'${bits}={c}$', 'M1', (sum(n_[i]*(A[i] + s*n_[i]) for i in range(3)), c)).step(rf'$\lambda={tx(s)}$', 'A1').step(f'$F{show(F)}${more(F)}', 'A1').note('Put the coordinates of a general point of the line into the equation of the plane and solve for λ.')
        P = q.part(r'<p>Find the coordinates of the reflection of $A$ in $\Pi$.</p>', 2).ans('tuple', tuple(A2), show(A2), sf=True, band=None if nice(F) else tuple(2*(v if v.q == 1 else R(sf3(F_(v)))) - A[i] for i, v in enumerate(F))).step(rf'attempt to use $\lambda={tx(2*s)}$, or that $F$ is the midpoint', '(M1)').step(f'${show(A2)}${more(A2)}', 'A1').slip(tuple(F_(v) for v in F), 'This is the point in the plane. Go the same distance again on the other side.').note('The plane is halfway between a point and its image, so use twice the value of λ.')
    else:
        A, u, v = vec(r, 4, 2), vec(r, 5), vec(r, 5)
        B, C = A + u, A + v
        N = u.cross(v)
        need(any(N))
        nn = posn(prim(N))
        V_ = vec(r, 9, 1)
        w = V_ - A
        need(all(nn) and max(map(abs, list(B) + list(C))) <= 8 and max(map(abs, N)) <= 40)
        c = nn.dot(A)
        h = abs(F_(nn.dot(w)))/norm(nn)
        need(h > 3 and any(w))
        an = deg(mp.asin(h/norm(w)))
        need(20 < an < 82)
        vol = R(abs(N.dot(w)), 6)
        q.stem = f'<p>A pyramid has a triangular base with vertices $A{q.g("A", tuple(A), co(A))}$, $B{q.g("B", tuple(B), co(B))}$ and $C{q.g("C", tuple(C), co(C))}$. Its top vertex is $V{q.g("V", tuple(V_), co(V_))}$.</p>'
        P = q.part(r'<p>Find $\overrightarrow{AB}\times\overrightarrow{AC}$.</p>', 2).ans('tuple', tuple(N), col(N)).step(f'attempt to find the vector product of ${col(u)}$ and ${col(v)}$', '(M1)').step(f'${col(N)}$', 'A1').note('Subtract the coordinates of A from B and from C. Then use the formula for the vector product.', 'Calculation → Toolbox → Matrices and vectors → cross.')
        P = q.part('<p>Hence find the Cartesian equation of the plane that contains the base.</p>', 2).ans('eqn', nn.dot(V(*sp.symbols('x y z'))) - c, f'{plane(nn)}={c}').step('attempt to use a point of the base in the equation', '(M1)').step(f'${plane(nn)}={c}$', 'A1', (nn.dot(B), c), (nn.dot(C), c)).note('The components of the normal are the coefficients. You may divide them by a common factor.')
        P = q.part('<p>Find the angle between the edge $[AV]$ and the base.</p>', 4).ans('value', an, sf3(an) + r'^\circ', sf=True)
        P.step(rf'$\overrightarrow{{AV}}={col(w)}$', '(A1)').step(r'attempt to find the angle between $\overrightarrow{AV}$ and the normal vector', '(M1)').step(rf'$\frac{{{abs(nn.dot(w))}}}{{\sqrt{{{w.dot(w)}}}\sqrt{{{nn.dot(nn)}}}}}$', '(A1)').step(rf'${sf3(an)}^\circ$ &nbsp; $({dots(an)}^\circ)$ &nbsp; (or ${sf3(mp.radians(an))}$ radians)', 'A1').slip(90 - an, 'This is the angle with the normal. The angle with the plane is 90° minus this.').note('The scalar product gives the angle with the normal. Subtract it from 90°, or use the sine directly.')


def plq(q, nn, cn, N, c):
    e = N.dot(V(x, y, sp.Symbol('z')))
    return q.g(nn, e, plane(N)) + '=' + q.g(cn, c)


@family('calc.gradient_calc', 'Gradients with a calculator', {'chords': ['SL5.1', 'SL5.4'], 'steepest': ['SL5.7', 'SL5.8', 'SL2.10'], 'parallel': ['SL5.4', 'SL5.3', 'SL2.10']}, (2,), 'A', {'chords': 2, 'steepest': 4, 'parallel': 4}, points='PQ')
def gradient_calc(q, r, route):
    if route == 'chords':
        a, b = r.int(2, 6), r.nz(-6, 6)
        f, ft, p = r.choice([(a**x + b*x, lin([(1, f'{a}^x'), (b, 'x')]), r.int(1, 2)), (a*sp.sqrt(x**3 + abs(b)), rf'{a}\sqrt{{x^3+{abs(b)}}}', r.int(1, 3)), (a*x*sp.log(x) + b, lin([(a, r'x\ln x'), (b, '')]), r.int(2, 5)),
                             (x**2*sp.exp(-x/sp.Integer(a)), rf'x^2\mathrm{{e}}^{{-\frac{{x}}{{{a}}}}}', r.int(1, 4)), (a*sp.sin(x**2), rf'{a}\sin\left(x^2\right)', r.int(1, 2)), (sp.log(x**2 + a) + b*x, lin([(1, rf'\ln\left(x^2+{a}\right)'), (b, 'x')]), r.int(1, 4))])
        fl = lam(f)
        P0 = fl(p)
        ch = lambda h: (fl(p + mp.mpf(h)) - P0)/mp.mpf(h)
        g0 = mp.re(mp.diff(fl, p))
        h1, h2 = '0.1', r.choice(['0.01', '0.001'])
        need(abs(g0) > .3 and abs(P0) > .1 and abs(ch(h1) - g0) > .02*abs(g0) and abs(g0) < 200 and abs(ch(h1)) > .05)
        trig = f.has(sp.sin)
        q.stem = T(f'<p>Let $f(x)=§$, for $x&gt;0${", where $x$ is in radians" if trig else ""}. The points $P$ and $Q$ lie on the graph of $f$. The $x$-coordinate of $P$ is $§$ and the $x$-coordinate of $Q$ is $§+h$, where $h&gt;0$.</p>', q.g('f', f, ft), q.g('p', p), q.g('p', p))
        P = q.part(T('<p>Find the gradient of the chord $[PQ]$ when $h=§$.</p>', q.g('h1', h1)), 2).ans('value', ch(h1), sf=True).step(rf'$\frac{{f({dstr(p + R(h1))})-f({p})}}{{{h1}}}$', '(M1)').step(f'$={approx(ch(h1))}$', 'A1').note('Gradient is the change in y divided by the change in x. Do not round the two y-values.' + (' Use radians.' if trig else ''))
        P = q.part(T('<p>Find the gradient of the chord $[PQ]$ when $h=§$.</p>', q.g('h2', h2)), 1).ans('value', ch(h2), sf=True).step(f'${approx(ch(h2))}$', 'A1').note('Repeat the calculation with the smaller value. Store the function so that you only change one number.')
        P = q.part(T("<p>Write down the limit of the gradient of $[PQ]$ as $h$ tends to $0$, and explain what this limit represents on the graph of $f$.</p>"), 2).ans('value', g0, sf=True).step(f"limit $=f'({p})={approx(g0)}$", 'A1').step('it is the gradient of the tangent to the graph (the gradient of the graph) at $P$', 'A1').note('As Q moves towards P, the chord turns into the tangent. The calculator can give the derivative at a point.', 'Calculation → Toolbox → Calculus → derivative at a point.')
        xi = p - P0/g0
        need(abs(xi) > .05 and abs(xi) < 60)
        P = q.part('<p>Find the $x$-coordinate of the point where the tangent to the graph at $P$ meets the $x$-axis.</p>', 3).ans('value', xi, sf=True, band=p - back(P0)/back(g0))
        P.step(f'$f({p})={dots(P0)}$', '(A1)').step(rf'$0-{dots(P0) if P0 > 0 else br(dots(P0))}={dots(g0) if g0 > 0 else br(dots(g0))}(x-{p})$', '(M1)').step(f'$x={approx(xi)}$', 'A1').note('Write the tangent with the gradient and the point P. Then put y = 0.')
    elif route == 'steepest':
        what, Q, tu, qu, ex, A, k0 = r.choice([
            ('The concentration of a medicine in the blood of a patient, $C$ mg per litre,', 'C', 'hours', 'mg per litre', 1, r.int(4, 30), R(r.int(15, 60), 100)),
            ('The mass of leaves on a compost heap, $C$ kg,', 'C', 'weeks', 'kg', 2, r.int(3, 15), R(r.int(20, 50), 100)),
            ('The number of people, $C$, in a queue,', 'C', 'hours', 'people', 2, r.int(40, 160), R(r.int(60, 130), 100)),
            ('The number of visits to a news page in thousands, $C$,', 'C', 'days', 'thousand visits', 1, r.int(5, 60), R(r.int(30, 90), 100))])
        f = A*t**ex*sp.exp(-k0*t)
        kt = dstr(k0)
        tp = '' if ex == 1 else '^2'
        ends = int(mp.ceil((ex + mp.sqrt(ex))/F_(k0)*r.uniform(1.4, 2.2)))
        fl, g = lam(f, t), lam(sp.diff(f, t), t)
        tm = F_(ex/k0)
        ti = (ex + mp.sqrt(ex))/F_(k0)
        need(ends > ti + 1 and abs(tm - mp.nint(tm)) > .02)
        need(min(g(mp.mpf(ends)), g(mp.mpf('0.0001'))) > g(ti))
        q.stem = T(rf'<p>§ is modelled by $C(t)=§t{tp}\,\mathrm{{e}}^{{-§t}}$, for $0\leq t\leq §$, where $t$ is the time in §.</p>', what, q.g('A', A), q.g('k', k0, kt), q.g('T', ends), tu)
        P = q.part('<p>Find the maximum value of $C$.</p>', 2).ans('value', fl(tm), sf=True).step(f'attempt to find the maximum point of the graph &nbsp; $(t={dots(tm)})$', '(M1)').step(f'${approx(fl(tm))}$', 'A1').slip(tm, 'This is the time. The question asks for the value of C.').note('Draw the graph on the given domain and read the y-coordinate of the maximum.', 'Grapher → Calculate → Maximum.')
        P = q.part('<p>Find the value of $t$ when $C$ is decreasing most rapidly.</p>', 3).ans('value', ti, f't={sf3(ti)}', sf=True).step(r"recognises that $\frac{\mathrm{d}C}{\mathrm{d}t}$ must be a minimum (or uses the zero of $\frac{\mathrm{d}^2C}{\mathrm{d}t^2}$ at which $C$ is decreasing)", '(M1)').step(r'attempt to find the minimum point of the graph of $\frac{\mathrm{d}C}{\mathrm{d}t}$', '(M1)').step(f'$t={approx(ti)}$', 'A1').slip(tm, 'At the maximum point C is not changing. Look for the steepest downward slope.').note('Draw the graph of the derivative. Its lowest point is where the original graph falls most steeply.', 'Grapher → define the derivative with diff → Calculate → Minimum.')
        P = q.part('<p>Find the rate at which $C$ is decreasing at this time.</p>', 2).ans('value', -g(ti), sf=True, band=-g(back(ti))).step(rf'$\frac{{\mathrm{{d}}C}}{{\mathrm{{d}}t}}={dots(g(ti))}$', '(M1)').step(f'${approx(-g(ti))}$ ({qu} per {tu[:-1]})', 'A1').note('The derivative is negative because C falls. A rate of decrease is given as a positive number.')
    else:
        a, m, b, c, d = r.int(1, 6), r.int(2, 5), r.int(2, 12), r.int(2, 12), r.nz(-6, 6)
        f = a*sp.exp(x/sp.Integer(m)) + c
        g = b*sp.log(x) + d
        fl, gl = lam(f), lam(g)
        h = lambda s: fl(s) - gl(s)
        dh = lambda s: a*mp.exp(s/m)/m - b/s
        z = root(dh, mp.mpf('0.001'), mp.mpf(30))
        need(h(z) > 1 and abs(z - mp.nint(z)) > .02 and .4 < z < 9)
        q.stem = T('<p>Let $f(x)=§$ and $g(x)=§$, for $x&gt;0$.</p>', q.g('f', f, lin([(a, rf'\mathrm{{e}}^{{\frac{{x}}{{{m}}}}}'), (c, '')])), q.g('g', g, lin([(b, r'\ln x'), (d, '')])))
        P = q.part('<p>The tangent to the graph of $f$ at $x=a$ is parallel to the tangent to the graph of $g$ at $x=a$. Find the value of $a$.</p>', 4).ans('value', z, f'a={sf3(z)}', sf=True)
        P.step(r"recognises that $f'(a)=g'(a)$", '(M1)').step(rf"$f'(x)={'' if a == m else tx(R(a, m))}\mathrm{{e}}^{{\frac{{x}}{{{m}}}}}$ and $g'(x)=\frac{{{b}}}{{x}}$", 'A1', (sp.diff(f, x), R(a, m)*sp.exp(x/sp.Integer(m)))).step('attempt to solve their equation with technology', '(M1)').step(f'$a={approx(z)}$', 'A1').note('Parallel lines have equal gradients. Set the two derivatives equal and solve with a graph.', 'Grapher → draw both derivatives → Calculate → Intersection.')
        gr = b/z
        P = q.part('<p>Find the gradient of each of these tangents.</p>', 1).ans('value', gr, sf=True, band=b/back(z)).step(f'${approx(gr)}$', 'A1', (gr, a*mp.exp(z/m)/m)).note('Put the unrounded value of x into either derivative. Both give the same number.')
        P = q.part('<p>Find the shortest vertical distance between the graph of $f$ and the graph of $g$.</p>', 2).ans('value', h(z), sf=True, band=h(back(z))).step(f'attempt to find the minimum value of $f(x)-g(x)$', '(M1)').step(f'${approx(h(z))}$', 'A1').note('The vertical distance is f(x) − g(x). It is smallest where the gradients are equal, so use your value of x.', 'Grapher → draw f(x) − g(x) → Calculate → Minimum.')
