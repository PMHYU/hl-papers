import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_statistics import back, F_, inv, bpmf, btail
from .e_geometry import V, co, col
from .d_statistics import table
from .i_calculator import dstr, lam, nth
from .j_calculator import zeros, L1, br, fr, DASH, LT, GT
from .k_exact import R, pi, x, y, n, k, t, cf, EX, square
from .l_calc import deg, D

Pr = r'\mathrm{P}'
z = sp.Symbol('z')
pc = lambda v: sf3(v) + r'\%'
dg = lambda v: sf3(v) + r'^\circ'


@family('calc.series_calc', 'Maclaurin series as approximations', {'integral': ['AHL5.19', 'SL5.11', 'SL1.6'], 'solve': ['AHL5.19', 'SL2.10', 'SL5.6'], 'from_product': ['AHL5.19', 'SL5.6', 'SL5.11']}, (2,), 'A', {'integral': 4, 'solve': 3, 'from_product': 4}, points='')
def series_calc(q, r, route):
    qt = lambda c, v='x': lin([(c[i], '' if i == 0 else v if i == 1 else f'{v}^{i}') for i in range(len(c))])
    if route == 'integral':
        a = r.choice([1, 2, 3])
        kind = r.choice(['exp', 'cos', 'sin'])
        u = a*x**2
        ut = f'{cf(a)}x^2'
        if kind == 'exp':
            f, ft = sp.exp(-u), EX('-'+ut)
            ser = 1 - u + u**2/2
            base = r'\mathrm{e}^x=1+x+\frac{x^2}{2}+\ldots'
        elif kind == 'cos':
            f, ft = sp.cos(u), rf'\cos{br(ut)}'
            ser = 1 - u**2/2 + u**4/24
            base = r'\cos x=1-\frac{x^2}{2}+\frac{x^4}{24}-\ldots'
        else:
            f, ft = sp.sin(u), rf'\sin{br(ut)}'
            ser = u - u**3/6
            base = r'\sin x=x-\frac{x^3}{6}+\ldots'
        nt = 2 if kind == 'sin' else 3
        w = {2: 'two', 3: 'three'}[nt]
        up = R(r.int(4, 10), 10)
        po = sp.Poly(ser, x)
        st = lin([(c, '' if m[0] == 0 else f'x^{{{m[0]}}}') for m, c in reversed(po.terms())])
        ap = F_(sp.integrate(ser, (x, 0, up)))
        ex = mp.quad(lam(f), [0, F_(up)])
        er = 100*abs(ap-ex)/ex
        need(.02 < er < 30)
        q.stem = T('<p>Let $f(x)=§$, for $x\\in\\mathbb{R}$, where the angle is in radians.</p>' if kind != 'exp' else '<p>Let $f(x)=§$, for $x\\in\\mathbb{R}$.</p>', q.g('f', f, ft))
        P = q.part(f'<p>Find the first {w} non-zero terms of the Maclaurin series of $f$.</p>', 2).ans('expr', sp.expand(ser), st)
        P.step(rf'attempt to replace $x$ with ${"-" if kind == "exp" else ""}{ut}$ in ${base}$', '(M1)').step(f'${st}$', 'A1').note('Start with the series in the formula booklet and replace x with the new inside.')
        P = q.part(T(r'<p>Use these terms to find an approximate value of $\displaystyle\int_{0}^{§}f(x)\,\mathrm{d}x$.</p>', q.g('up', up, dstr(up))), 3).ans('value', ap, sf=True)
        F = sp.integrate(ser, x)
        po2 = sp.Poly(F, x)
        P.step('attempt to integrate the terms', '(M1)').step('$' + lin([(c, f'x^{{{m[0]}}}' if m[0] > 1 else 'x') for m, c in reversed(po2.terms())]) + '$', 'A1').step(f'${approx(ap)}$', 'A1').note('Integrate each term and put in the limits.')
        P = q.part('<p>Find the percentage error in this approximation, using unrounded values.</p>', 3).ans('value', er, pc(er), sf=True)
        P.step(rf'$\int_0^{{{dstr(up)}}}f(x)\,\mathrm{{d}}x={dots(ex, 9)}$', '(A1)').step(rf'$\left|\frac{{{dots(ap, 9)}-{dots(ex, 9)}}}{{{dots(ex, 9)}}}\right|\times100$', '(M1)').step(f'${approx(er, chr(92)+"%")}$', 'A1').slip(100*abs(ap-ex)/ap, 'Divide by the exact value, not by the approximate one.').note('Find the accurate value with technology. Do not round before you subtract, because the two numbers are very close.', 'Calculation → integral.')
    elif route == 'solve':
        a, b = r.int(1, 3), r.int(1, 4)
        kind = r.choice(['ex', 'ln', 'cs'])
        if kind == 'ex':
            f, ft = sp.exp(a*x) + b*x, f'{EX(cf(a)+"x")}+{cf(b)}x'
            ser = [1, a+b, R(a*a, 2)]
        elif kind == 'ln':
            f, ft = sp.log(1+a*x) + b, rf'\ln{br(f"1+{cf(a)}x")}+{b}'
            ser = [b, a, -R(a*a, 2)]
        else:
            f, ft = sp.cos(a*x) + b*x, rf'\cos {cf(a)}x+{cf(b)}x'
            ser = [1, b, -R(a*a, 2)]
        g_ = sum(c*x**i for i, c in enumerate(ser))
        c = ser[0] + R(r.int(1, 9), 10)
        xa = zeros(lam(g_-c), mp.mpf(0), mp.mpf(1), 200)
        xe = zeros(lam(f-c), mp.mpf(0), mp.mpf(1), 200)
        need(len(xa) == 1 and len(xe) == 1 and sf3(xa[0]) != sf3(xe[0]) and xa[0] > .06 and abs(xa[0]-xe[0]) > .001)
        q.stem = T(r'<p>Let $f(x)=§$, for $x&gt;§$.</p>', q.g('f', f, ft), S(rf'-{fr(1, a)}' if a > 1 else '-1')) if kind == 'ln' else T(r'<p>Let $f(x)=§$, for $x\in\mathbb{R}$' + (', where the angle is in radians' if kind == 'cs' else '') + '.</p>', q.g('f', f, ft))
        P = q.part(T('<p>Find the Maclaurin series of $f$, up to and including the term in $x^{§}$.</p>', S('2')), 3).ans('expr', g_, qt(ser))
        d1, d2 = sp.diff(f, x).subs(x, 0), sp.diff(f, x, 2).subs(x, 0)
        P.step('attempt to use a series from the formula booklet, or to differentiate twice', '(M1)').step(f"$f(0)={ser[0]},\\;f{DASH}(0)={tx(d1)},\\;f{DASH*2}(0)={tx(d2)}$", '(A1)').step(f'${qt(ser)}$', 'A1').note('Use the known series, or find f(0), f′(0) and f″(0).')
        P = q.part(T('<p>Use this series to find an approximate solution of the equation $f(x)=§$, for $§&lt;x&lt;§$.</p>', q.g('c', c, dstr(c)), S('0'), S('1')), 2).ans('value', xa[0], f'x={sf3(xa[0])}', sf=True).step(f'${qt(ser)}={dstr(c)}$', '(M1)').step(f'$x={approx(xa[0])}$', 'A1').note('Replace f by the quadratic and solve it.')
        P = q.part('<p>Find the actual solution of this equation, and find the difference between the two solutions.</p>', 2).ans('tuple', (xe[0], abs(xe[0]-xa[0])), rf'x={sf3(xe[0])},\;\text{{difference }}{sf3(abs(xe[0]-xa[0]))}', names=('x', 'difference'), sf=True).step(rf'$x={sf3(xe[0])},\;\text{{difference }}{sf3(abs(xe[0]-xa[0]))}$ &nbsp; $({dots(xe[0])},\;{dots(abs(xe[0]-xa[0]))})$', 'A1A1').note('Solve the original equation with technology, and subtract the unrounded values.', 'Grapher → Intersection.')
    else:
        a, b = r.nz(-3, 3), r.int(1, 3)
        kind = r.choice(['es', 'el', 'ec'])
        g_, gt_ = {'es': (sp.sin(b*x), rf'\sin {cf(b)}x'), 'el': (sp.log(1+b*x), rf'\ln{br(f"1+{cf(b)}x")}'), 'ec': (sp.cos(b*x), rf'\cos {cf(b)}x')}[kind]
        f = sp.exp(a*x)*g_
        c = [sp.diff(f, x, i).subs(x, 0)/sp.factorial(i) for i in range(4)]
        need(sum(1 for v in c if v == 0) <= (0 if kind == 'ec' else 1))
        ser = sum(v*x**i for i, v in enumerate(c))
        s1, s2 = sp.series(sp.exp(a*x), x, 0, 4).removeO(), sp.series(g_, x, 0, 4).removeO()
        lw = lambda e: lin([(sp.Poly(e, x).coeff_monomial(x**i), '' if i == 0 else 'x' if i == 1 else f'x^{i}') for i in range(4)])
        q.stem = T(r'<p>Let $f(x)=§$, for $§\leq x&lt;§$' + (', where the angle is in radians' if kind != 'el' else '') + '.</p>', q.g('f', f, EX(cf(a)+'x') + (r'\,' if kind != 'el' else '') + gt_), S('0'), S('1'))
        P = q.part(T('<p>Find the Maclaurin series of $f$, up to and including the term in $x^{§}$.</p>', S('3')), 4).ans('expr', ser, qt(c)).step(f'${lw(s1)}$ and ${lw(s2)}$', 'A1A1').step('attempt to multiply the two series', '(M1)').step(f'${qt(c)}$', 'A1').note('Take both series from the formula booklet and multiply. Ignore powers that are too high.')
        up = R(r.int(3, 8), 10)
        df = lambda s: abs(lam(ser)(s)-lam(f)(s))
        v = df(F_(up))
        need(.0008 < v < 2)
        P = q.part(T('<p>Find the difference between the value of the series and the value of $f(x)$ when $x=§$.</p>', q.g('up', up, dstr(up))), 2).ans('value', v, sf=True).step(f'${dots(lam(ser)(F_(up)), 9)}$ and ${dots(lam(f)(F_(up)), 9)}$', '(A1)').step(f'${approx(v)}$', 'A1').note('Keep all the digits, because the two numbers are close to each other.')
        A = mp.quad(lam(f), [0, F_(up)])
        need(abs(A) > .01)
        P = q.part(T(r'<p>Find the value of $\displaystyle\int_{0}^{§}f(x)\,\mathrm{d}x$.</p>', q.g('up', up, dstr(up))), 1).ans('value', A, sf=True).step(f'${approx(A)}$', 'A1').note('Use the integral tool with the original function.', 'Calculation → integral.')


@family('func.rational_calc', 'Rational functions as models', {'medicine': ['SL2.8', 'SL2.10', 'SL5.8', 'AHL2.13'], 'mixture': ['SL2.8', 'AHL2.13', 'SL2.2'], 'ratio': ['AHL2.13', 'SL2.10', 'SL5.11']}, (2,), 'A', {'medicine': 3, 'mixture': 3, 'ratio': 4}, points='')
def rational_calc(q, r, route):
    if route == 'medicine':
        a, b = r.int(4, 40), r.int(2, 16)
        need(not square(b))
        f = a*t/(t**2+b)
        fl = lam(f, t)
        tm = mp.sqrt(b)
        M = fl(tm)
        need(1 < M < 12)
        q.stem = T(r'<p>A patient takes a medicine. The concentration, $C$ mg per litre, of the medicine in the blood after $t$ hours is modelled by $C(t)=§$, for $t\geq0$.</p>', q.g('f', f, rf'\frac{{{a}t}}{{t^2+{b}}}'))
        P = q.part('<p>Find the greatest concentration, and find the time at which it occurs.</p>', 3).ans('tuple', (M, tm), f'C={sf3(M)},\\;t={sf3(tm)}', names=('C', 't'), sf=True).step('attempt to find the maximum of the graph', '(M1)').step(f'$C={sf3(M)},\\;t={sf3(tm)}$ &nbsp; $({dots(M)},\\;{dots(tm)})$', 'A1A1').note('Draw the graph for positive t and use the maximum tool.', 'Grapher → Calculate → Maximum.')
        c = R(round(float(M)*2*r.int(3, 8)/10), 2)
        need(0 < c < F_(M)*mp.mpf('.9'))
        ts = [(a - s*mp.sqrt(a*a - 4*F_(c)**2*b))/(2*F_(c)) for s in (1, -1)]
        need(ts[1] < 40 and ts[1]-ts[0] > .5)
        P = q.part(T('<p>The medicine is effective when the concentration is at least $§$ mg per litre. Find the length of time for which it is effective.</p>', q.g('c', c, dstr(c))), 3).ans('value', ts[1]-ts[0], sf=True, band=back(ts[1])-back(ts[0])).step(f'attempt to solve $C(t)={dstr(c)}$', '(M1)').step(f'$t={dots(ts[0])}$ and $t={dots(ts[1])}$', 'A1').step(f'${approx(ts[1]-ts[0])}$ (hours)', 'A1').slip(ts[1], 'It is not effective from the start. Subtract the first time.').note('Find both times and subtract.', 'Grapher → Calculate → Intersection.')
        q.part('<p>Describe what happens to the concentration in the long term, according to the model.</p>', 1).proof().step('it approaches zero', 'A1').note('The power of t is higher in the denominator.')
    elif route == 'mixture':
        V0, p0, ad = r.int(2, 12), r.int(1, 6)*5, r.int(6, 19)*5
        need(ad > p0 + 15)
        s0 = R(V0*p0, 100)
        f = 100*(s0 + R(ad, 100)*x)/(V0+x)
        ft = rf'\frac{{{lin([(R(V0*p0), ""), (R(ad), "x")])}}}{{{V0}+x}}'
        q.stem = T(r'<p>A tank contains $§$ litres of a drink that is $§\%$ fruit juice. Then $x$ litres of a second drink, which is $§\%$ fruit juice, are added. The new mixture is $P\%$ fruit juice.</p>', q.g('V0', V0), q.g('p0', p0), q.g('ad', ad))
        P = q.part('<p>Show that $P=§$.</p>'.replace('§', q.g('f', f, ft)), 3).proof().step(rf'amount of juice: ${dstr(s0)}+{dstr(R(ad, 100))}x$ litres', 'A1').step(f'total volume: ${V0}+x$ litres', 'A1').step(rf'$P=\frac{{{dstr(s0)}+{dstr(R(ad, 100))}x}}{{{V0}+x}}\times100$', 'M1').step(f'$P={ft}$', 'AG').note('Find the total amount of juice and the total volume, and divide.')
        c = r.int(p0+5, ad-5)
        X = R(V0*(c-p0), ad-c)
        need(X.q > 1 and X < 100)
        P = q.part(T(r'<p>Find the value of $x$ for which the mixture is $§\%$ fruit juice.</p>', q.g('c', c)), 2).ans('value', F_(X), f'x={sf3(F_(X))}', sf=True).step(f'attempt to solve $P={c}$', '(M1)').step(f'$x={approx(F_(X))}$', 'A1').note('Put the expression equal to the percentage and solve.')
        q.part(r'<p>Write down the equation of the horizontal asymptote of the graph of $P$ against $x$, and explain what it means in this context.</p>', 2).proof().step(f'$P={ad}$', 'A1').step('when a very large amount of the second drink is added, the mixture is almost the same as the second drink', 'R1').note('For large x, compare the coefficients of x. Then say what this means for the mixture.')
    else:
        a, b, c, d = r.int(1, 3), r.nz(-6, 6), r.nz(-7, 7), r.nz(-5, 5)
        q1 = a*d + b
        rem = a*d*d + b*d + c
        need(rem > 0 and q1 != 0)
        f = (a*x**2+b*x+c)/(x-d)
        nt_ = lin([(a, 'x^2'), (b, 'x'), (c, '')])
        ft = rf'\frac{{{nt_}}}{{{L1(1, -d)}}}'
        q.stem = T(r'<p>Let $f(x)=§$, for $x\in\mathbb{R}$, $x\neq§$.</p>', q.g('f', f, ft), q.g('d', d))
        P = q.part(T('<p>Find the equation of the oblique asymptote of the graph of $f$.</p>'), 3).ans('eqn', y-a*x-q1, f'y={L1(a, q1)}').step('attempt to divide', '(M1)').step(rf'${L1(a, q1)}+\frac{{{rem}}}{{{L1(1, -d)}}}$', 'A1').step(f'$y={L1(a, q1)}$', 'A1').note('Divide the numerator by the denominator. The remainder becomes very small for large x.')
        s = mp.sqrt(mp.mpf(rem)/a)
        need(abs(s-mp.nint(s)) > .02)
        lo, hi = lam(f)(d-s), lam(f)(d+s)
        P = q.part('<p>Find the set of values that $f(x)$ can take.</p>', 4).ans('region', [(-sp.oo, lo), (hi, sp.oo)], rf'y\leq{sf3(lo)}\;\text{{ or }}\;y\geq{sf3(hi)}', sf=True).step('attempt to find the local maximum and the local minimum', '(M1)').step(f'${dots(lo)}$ and ${dots(hi)}$', 'A1A1').step(rf'$y\leq{sf3(lo)}\;\text{{ or }}\;y\geq{sf3(hi)}$', 'A1').note('Draw the graph. No value between the maximum of one branch and the minimum of the other branch is possible.', 'Grapher → Calculate → Minimum and Maximum.')


@family('func.inverse_calc', 'Inverse and composite functions with a calculator', {'meets_inverse': ['SL2.5', 'SL2.10', 'AHL2.14'], 'restricted': ['AHL2.14', 'SL2.5', 'SL2.10'], 'gradient': ['SL2.5', 'SL5.4', 'SL2.10']}, (2,), 'A', {'meets_inverse': 3, 'restricted': 3, 'gradient': 4}, points='ABPQ')
def inverse_calc(q, r, route):
    if route == 'meets_inverse':
        a, b, c = R(r.int(2, 9), 10), r.int(1, 4), r.int(1, 6)
        f = sp.exp(a*x) - c
        ft = f'{EX(dstr(a)+"x")}-{c}'
        zz = zeros(lam(f-x), mp.mpf(-20), mp.mpf(20), 800)
        need(len(zz) == 2 and zz[1]-zz[0] > 1 and max(map(abs, zz)) < 12)
        q.stem = T(r'<p>Let $f(x)=§$, for $x\in\mathbb{R}$.</p>', q.g('f', f, ft))
        P = q.part('<p>Find $f^{-1}(x)$.</p>'.replace('-1', S('-1')), 2).ans('expr', sp.log(x+c)/a, rf'\frac{{\ln(x+{c})}}{{{dstr(a)}}}').step(rf'${EX(dstr(a)+"y")}=x+{c}$', '(M1)').step(rf'$f^{{-1}}(x)=\frac{{\ln(x+{c})}}{{{dstr(a)}}}$', 'A1').note('Exchange x and y and solve for y.')
        P = q.part('<p>Find the coordinates of the two points where the graphs of $f$ and $f^{-1}$ meet.</p>'.replace('-1', S('-1')), 3)
        P.ans('tuple', (zz[0], zz[0], zz[1], zz[1]), rf'({sf3(zz[0])},\,{sf3(zz[0])}),\;({sf3(zz[1])},\,{sf3(zz[1])})', names=('x₁', 'y₁', 'x₂', 'y₂'), sf=True)
        P.step('recognises that the points are on the line $y=x$, or draws both graphs', '(M1)').step(rf'$({sf3(zz[0])},\,{sf3(zz[0])}),\;({sf3(zz[1])},\,{sf3(zz[1])})$ &nbsp; $({dots(zz[0])}$ and ${dots(zz[1])})$', 'A1A1').note('The graph of the inverse is the reflection in y = x, so solve f(x) = x.', 'Grapher → Calculate → Intersection.')
        A = 2*mp.quad(lambda s: s-lam(f)(s), [zz[0], zz[1]])
        P = q.part('<p>Find the area of the region between the two graphs.</p>', 3).ans('value', A, sf=True).step(rf'$2\int_{{{dots(zz[0])}}}^{{{dots(zz[1])}}}\left(x-f(x)\right)\,\mathrm{{d}}x$', '(M1)(A1)').step(f'${approx(A)}$', 'A1').slip(A/2, 'This is only the part on one side of the line y = x.').note('Use the symmetry in the line y = x. You can also integrate the difference of the two functions.')
    elif route == 'restricted':
        a, b = r.nz(-4, 4), r.int(1, 6)
        c = r.nz(-5, 5)
        f = sp.expand((x-a)**2+c)
        q.stem = T(r'<p>Let $f(x)=§$, for $x\geq k$, where $k\in\mathbb{R}$. The function $f$ has an inverse.</p>', q.g('f', f, lin([(1, 'x^2'), (-2*a, 'x'), (a*a+c, '')])))
        need(a*a+c != 0)
        P = q.part('<p>Find the least possible value of $k$.</p>', 2).ans('value', sp.Integer(a), f'k={a}').step('attempt to find the vertex of the graph', '(M1)').step(f'$k={a}$', 'A1').note('A function has an inverse only if no value appears twice. The graph turns at its vertex.')
        X = r.int(1, 12)
        P = q.part(T(r'<p>For this value of $k$, solve the equation $f(x)=§$.</p>', q.g('v', c+X)), 2).ans('value', a+mp.sqrt(X), f'x={sf3(a+mp.sqrt(X))}', sf=True).step(f'attempt to solve $f(x)={c+X}$', '(M1)').step(f'$x={approx(a+mp.sqrt(X))}$', 'A1').slip(a-mp.sqrt(X), 'This solution is outside the domain.').note('The quadratic has two solutions. Only one of them is in the domain.')
        need(not square(X))
        zz = [s for s in zeros(lam(f-x), mp.mpf(a), mp.mpf(a+40), 800)]
        need(len(zz) == 1 and abs(zz[0]-mp.nint(zz[0])) > .01)
        P = q.part(T('<p>For this value of $k$, find the $x$-coordinate of the point where the graph of $f$ meets the graph of its inverse.</p>'), 3).ans('value', zz[0], f'x={sf3(zz[0])}', sf=True).step('recognises that the graphs meet on the line $y=x$', '(M1)').step(f'attempt to solve $f(x)=x$', '(M1)').step(f'$x={approx(zz[0])}$', 'A1').note('An increasing function meets its inverse on the line y = x.')
    else:
        a, b = r.int(1, 5), r.int(1, 6)
        kind = r.choice(['xe', 'cub', 'ln'])
        f, ft = {'xe': (sp.exp(x)+a*x, rf'\mathrm{{e}}^x+{cf(a)}x'), 'cub': (x**3+a*x+b, f'x^3+{cf(a)}x+{b}'), 'ln': (x+a*sp.log(x), rf'x+{cf(a)}\ln x')}[kind]
        dom = r'x&gt;0' if kind == 'ln' else r'x\in\mathbb{R}'
        q.stem = T(rf'<p>Let $f(x)=§$, for ${dom}$. It is given that $f$ has an inverse function, $g$.</p>', q.g('f', f, ft))
        v = r.int(int({'xe': 2, 'cub': b+1, 'ln': 2}[kind]), 14)
        xs = zeros(lam(f-v), mp.mpf('0.01'), mp.mpf(20), 400)
        need(len(xs) == 1 and abs(xs[0]-mp.nint(xs[0])) > .02)
        X = xs[0]
        P = q.part(T('<p>Find the value of $g(§)$.</p>', q.g('v', v)), 2).ans('value', X, sf=True).step(f'attempt to solve $f(x)={v}$', '(M1)').step(f'${approx(X)}$', 'A1').note('The inverse answers the question: which x gives this value?', 'Grapher → Calculate → Intersection.')
        df = lam(sp.diff(f, x))
        m = 1/df(X)
        P = q.part(T('<p>The point $P$ on the graph of $g$ has $x$-coordinate $§$. Find the gradient of the graph of $g$ at $P$.</p>', q.g('v', v)), 3).ans('value', m, sf=True, band=1/df(back(X))).step(f"attempt to find $f{DASH}({dots(X)})$", '(M1)').step(f'${dots(df(X))}$', '(A1)').step(f'gradient ${approx(m)}$', 'A1').slip(df(X), 'This is the gradient of the graph of f. The reflection in y = x turns the gradient upside down.').note('The graph of g is the reflection of the graph of f in y = x. Take the reciprocal of the gradient.')
        need(m > .02)


@family('trig.ratios_calc', 'Angles from trigonometric ratios', {'angle_sum': ['AHL3.10', 'SL3.6', 'AHL3.9'], 'arctan': ['AHL3.9', 'AHL3.10', 'SL3.3'], 'reciprocal_equation': ['AHL3.9', 'SL3.6', 'SL3.8']}, (2,), 'A', {'angle_sum': 3, 'arctan': 4, 'reciprocal_equation': 3}, points='ABCDP')
def ratios_calc(q, r, route):
    if route == 'angle_sum':
        s, c = R(r.int(15, 90), 100), -R(r.int(15, 90), 100)
        A = mp.pi - mp.asin(F_(s))
        B = mp.acos(F_(c))
        al, be = r'\alpha', r'\beta'
        q.stem = T(rf'<p>The angles $\alpha$ and $\beta$ are both obtuse. It is given that $\sin\alpha=§$ and $\cos\beta=§$.</p>', q.g('s', s, dstr(s)), q.g('c', c, dstr(c)))
        ca = -mp.sqrt(1-F_(s)**2)
        sb = mp.sqrt(1-F_(c)**2)
        P = q.part(r'<p>Find the value of $\cos\alpha$.</p>', 2).ans('value', ca, rf'\cos\alpha={sf3(ca)}', sf=True).step(rf'$\cos^2\alpha=1-{dstr(s)}^2$, or finds the angle ${dots(D(A))}^\circ$', '(M1)').step(rf'$\cos\alpha={approx(ca)}$', 'A1').slip(-ca, 'The cosine of an obtuse angle is negative.').note('Use the identity with squares and choose the sign for an obtuse angle.')
        v = F_(s)*F_(c)+ca*sb
        P = q.part(r'<p>Find the value of $\sin(\alpha+\beta)$.</p>', 3).ans('value', v, sf=True, band=F_(s)*F_(c)+back(ca)*back(sb)).step(rf'$\sin\beta={dots(sb)}$', '(A1)').step(rf'${dstr(s)}\times{br(dstr(c))}+{br(dots(ca))}\times{dots(sb)}$', '(M1)').step(f'${approx(v)}$', 'A1').note('Use the compound angle formula with all four ratios, or find both angles.')
        need(abs(v) > .02)
        w = 1/ca
        P = q.part(r'<p>Find the value of $\sec\alpha$.</p>', 1).ans('value', w, sf=True, band=1/back(ca)).step(f'${approx(w)}$', 'A1').note('Secant is one divided by cosine.')
    elif route == 'arctan':
        h1, h2, d = r.int(2, 6), r.int(3, 9), r.int(3, 20)
        what, how = r.choice([('screen', 'A screen'), ('painting', 'A large painting'), ('sign', 'A sign')])
        e = R(r.int(4, 18), 10)
        a, b = e, e+h1
        f = lambda s: mp.atan(F_(b)/s)-mp.atan(F_(a)/s)
        xm = mp.sqrt(F_(a)*F_(b))
        need(abs(xm-mp.nint(xm)) > .02)
        q.stem = T(rf'<p>{how} of height $§$ m is on a vertical wall. Its lowest point is $§$ m above the eye level of a person who stands $x$ m from the wall. At the person’s eye, the angle between the lines to the highest and the lowest point of the {what} is $\theta$.</p>', q.g('h', h1), q.g('e', e, dstr(e)))
        P0 = Plane(260, 190).seg((0, 0), (6, 0), True).seg((6, 0), (6, 1.6), True).seg((6, 1.6), (6, 5)).seg((0, 0), (6, 1.6)).seg((0, 0), (6, 5)).angle((0, 0), (6, 1.6), (6, 5), 'θ', 34).mid((0, 0), (6, 0), 'x').text((6, .8), dstr(e), 14, 0).text((6, 3.3), str(h1), 12, 0)
        q.figure = P0.svg()
        q.stem += '{FIG}'
        ft = rf'\arctan\left(\frac{{{dstr(b)}}}{{x}}\right)-\arctan\left(\frac{{{dstr(a)}}}{{x}}\right)'
        P = q.part(r'<p>Show that $\theta=§$.</p>'.replace('§', q.g('f', sp.atan(b/x)-sp.atan(a/x), ft)), 2).proof().step(rf'angle to the highest point: $\arctan\left(\frac{{{dstr(b)}}}{{x}}\right)$, because ${dstr(e)}+{h1}={dstr(b)}$', 'M1', (e+h1, b)).step(rf'angle to the lowest point: $\arctan\left(\frac{{{dstr(a)}}}{{x}}\right)$', 'A1').step(rf'$\theta={ft}$', 'AG').note('There are two right-angled triangles with the same base x. Subtract their angles.')
        P = q.part(r'<p>Find the value of $x$ for which $\theta$ is greatest, and find this greatest angle in degrees.</p>', 3).ans('tuple', (xm, D(f(xm))), rf'x={sf3(xm)},\;\theta={dg(D(f(xm)))}', names=('x', 'θ in degrees'), sf=True).step('attempt to find the maximum of the graph', '(M1)').step(rf'$x={sf3(xm)},\;\theta={dg(D(f(xm)))}$ &nbsp; $({dots(xm)},\;{dots(D(f(xm)))}^\circ)$', 'A1A1').note('Draw the graph of θ for positive x and use the maximum tool.', 'Settings → Angle measure → Degrees. Grapher → Calculate → Maximum.')
        x1 = r.int(int(xm)+2, int(xm)+9)
        tn = (F_(b)-F_(a))*x1/(x1**2+F_(a)*F_(b))
        P = q.part(T(r'<p>Find the value of $\tan\theta$ when $x=§$.</p>', q.g('x1', x1)), 2).ans('value', tn, sf=True).step(rf'$\theta={dots(D(f(mp.mpf(x1))))}^\circ$, or uses a compound angle formula', '(M1)').step(f'${approx(tn)}$', 'A1').note('Find the angle first, or use the formula for the tangent of a difference.')
    else:
        a, b, c = r.int(1, 4), r.nz(-7, 7), r.int(1, 9)
        fn_ = r.choice(['tan', 'cot'])
        disc = b*b - 4*a*(a-c)
        need(disc > 0 and not square(disc) and a != c)
        rs = sorted([(-b-mp.sqrt(disc))/(2*a), (-b+mp.sqrt(disc))/(2*a)])
        need(all(abs(s) > .1 for s in rs))
        sq, tt = (r'\sec^2', r'\tan') if fn_ == 'tan' else (r'\mathrm{cosec}^2', r'\cot')
        q.stem = T(rf'<p>Consider the equation $§{sq}\theta§{tt}\theta=§$, for $0^\circ&lt;\theta&lt;180^\circ$.</p>', q.g('a', a) if a > 1 else '', q.g('b', b, signed(b)) if abs(b) > 1 else signed(b).replace('1', ''), q.g('c', c))
        need(a > 1 and abs(b) > 1)
        qd = lin([(a, r'u^2'), (b, 'u'), (a-c, '')])
        P = q.part(T(rf'<p>Show that $§{tt}^2\theta§{tt}\theta§=0$.</p>', q.g('a', a), q.g('b', b, signed(b)), q.g('e', a-c, signed(a-c))), 2).proof().step(rf'uses ${sq}\theta=1+{tt}^2\theta$', 'M1').step(rf'${a}{br(rf"1+{tt}^2"+chr(92)+"theta")}{signed(b)}{tt}\theta={c}$', 'A1').step(rf'${a}{tt}^2\theta{signed(b)}{tt}\theta{signed(a-c)}=0$', 'AG').note('Use the Pythagorean identity from the formula booklet to leave only one ratio.')
        th = sorted((D(mp.atan(v if fn_ == 'tan' else 1/v)) % 180) for v in rs)
        need(all(1 < v < 179 for v in th))
        P = q.part('<p>Hence solve the equation.</p>', 4).ans('set', th, r',\;'.join(rf'\theta={dg(v)}' for v in th), sf=True).step('attempt to solve the quadratic equation', '(M1)').step(rf'${tt}\theta={dots(rs[0])}$ and ${tt}\theta={dots(rs[1])}$', 'A1').step('$' + r',\;'.join(rf'\theta={dg(v)}' for v in th) + rf'$ &nbsp; $({dots(th[0])}^\circ,\;{dots(th[1])}^\circ)$', 'A1A1').note('Solve the quadratic, then find an angle between 0° and 180° for each value. A negative ratio gives an obtuse angle.', 'Settings → Angle measure → Degrees.')


@family('stat.scatter_calc', 'Correlation and linear models', {'two_phases': ['SL4.4', 'SL2.1'], 'units': ['SL4.4', 'SL4.10', 'SL4.3'], 'judge': ['SL4.4', 'SL4.10', 'SL4.1']}, (2,), 'A', {'two_phases': 3, 'units': 3, 'judge': 3}, points='AB')
def scatter_calc(q, r, route):
    def fit(X, Y):
        nn = len(X)
        mx, my = R(sum(X), nn), R(sum(Y), nn)
        sxy = sum((a-mx)*(b-my) for a, b in zip(X, Y))
        sxx, syy = sum((a-mx)**2 for a in X), sum((b-my)**2 for b in Y)
        need(sxy != 0 and syy != 0)
        return F_(sxy/sxx), F_(my-sxy/sxx*mx), F_(sxy)/mp.sqrt(F_(sxx*syy)), F_(sxy/syy), F_(mx-sxy/syy*my)
    abt = lambda a, b: rf'a={sf3(a)},\;b={sf3(b)}'
    if route == 'two_phases':
        m1, m2 = R(r.int(3, 9), 10), R(r.int(12, 30), 10)
        if r.choice([0, 1]):
            m1, m2 = m2, m1
        X = r.int(8, 30)
        c1 = r.int(2, 20)
        c2 = c1 + (m1-m2)*X
        what, xs, ys = r.choice([('the cost, $y$ euros, of a taxi ride of $x$ km', 'km', 'euros'), ('the depth, $y$ cm, of water in a pool after $x$ minutes', 'minutes', 'cm'), ('the height, $y$ cm, of a plant after $x$ days', 'days', 'cm')])
        l1, l2 = lin([(m1, 'x'), (c1, '')]), lin([(m2, 'x'), (c2, '')])
        dl = lambda m, c: f'{dstr(m)}x' + ('' if c == 0 else ('+' if c > 0 else '-') + dstr(abs(c)))
        q.stem = T(rf'<p>A model for {what} has two parts. For $0\leq x\leq k$ the model is $y=§$, and for $x&gt;k$ the model is $y=§$. The two parts give the same value when $x=k$.</p>', q.g('l1', m1*x+c1, dl(m1, sp.Integer(c1))), q.g('l2', m2*x+c2, dl(m2, c2)))
        need(m1 != 1 and m2 != 1 and c2 != 0)
        P = q.part('<p>Find the value of $k$.</p>', 2).ans('value', sp.Integer(X), f'k={X}').step(f'${dl(m1, sp.Integer(c1))}={dl(m2, c2)}$', '(M1)').step(f'$k={X}$', 'A1').note('Both formulas must give the same value at the point where they meet.')
        q.part(f'<p>Interpret the coefficient of $x$ in the first part of the model.</p>', 1).proof().step(f'for the first ${X}$ {xs}, the value of $y$ increases by ${dstr(m1)}$ {ys} for each extra {xs[:-1] if xs != "km" else "km"}', 'A1').note('The gradient is the change in y when x increases by 1. Say it with the units.')
        x2 = X + r.int(3, 20)
        y2 = m2*x2+c2
        av = y2/x2
        P = q.part(T('<p>Find the value of $y$ when $x=§$.</p>', q.g('x2', x2)), 2).ans('value', y2, dstr(y2)).step(f'uses the second part of the model, because ${x2}{GT}{X}$', '(M1)').step(f'$y={dstr(y2)}$', 'A1').slip(m1*x2+c1, 'This uses the first part of the model.').note('First check which part of the model is valid for this value of x.')
        y3 = m1*r.int(2, X-2)+c1
        need(y2.q in (1, 2, 5, 10))
        P = q.part(T('<p>Find the value of $x$ when $y=§$.</p>', q.g('y3', y3, dstr(y3))), 2).ans('value', (y3-c1)/m1, tx((y3-c1)/m1)).step(f'${dl(m1, sp.Integer(c1))}={dstr(y3)}$', '(M1)').step(f'$x={tx((y3-c1)/m1)}$', 'A1').note('Compare the given value with the value at the change point, to choose the correct part.')
    elif route == 'units':
        nn = r.int(6, 8)
        X = sorted(r.sample(range(4, 38), nn))
        g_ = R(r.int(8, 25), 10)*r.choice([1, -1])
        Y = [int(round(float(g_*v))) + r.int(-6, 6) + (110 if g_ < 0 else 10) for v in X]
        need(min(Y) > 3)
        a, b, rr, *_ = fit(X, Y)
        need(.75 < abs(rr) < .995)
        what, xn, yn = r.choice([('The table shows the temperature, $x$ °C, and the number of drinks sold, $y$, on some days.', 'temperature', 'drinks'), ('The table shows the age, $x$ months, of some machines, and the number, $y$, of items that each machine makes in an hour.', 'age', 'items'), ('The table shows the distance, $x$ km, of some schools from the coast, and the number of hours of rain, $y$, in one month.', 'distance', 'hours')])
        q.stem = T('<p>§</p>', what) + table(['$x$'] + [f'${q.g(f"x{i}", v)}$' for i, v in enumerate(X)], ['$y$'] + [f'${q.g(f"y{i}", v)}$' for i, v in enumerate(Y)])
        P = q.part("<p>Find Pearson’s product-moment correlation coefficient, $r$.</p>", 2).ans('value', rr, f'r={sf3(rr)}', sf=True).step(f'$r={approx(rr)}$', 'A2').note('Enter both lists and read r.', 'Regression → enter the lists → Stats.')
        P = q.part('<p>The equation of the regression line of $y$ on $x$ is $y=ax+b$. Find the value of $a$ and the value of $b$.</p>', 2).ans('tuple', (a, b), abt(a, b), names=('a', 'b'), sf=True).step(f'${abt(a, b)}$ &nbsp; $({dots(a)},\\;{dots(b)})$', 'A1A1').note('Choose the linear regression y on x.', 'Regression → Graph → Regression → y = a·x + b.')
        c, s = r.choice([(R(9, 5), 32), (60, 0), (12, 0)]) if 'temperature' == xn else (R(1, 12), 0) if xn == 'age' else (R(5, 8), 0)
        if xn == 'temperature':
            c, s = R(9, 5), 32
        nw = {'temperature': (r'the temperature $u$ in °F, where $u=1.8x+32$', a/F_(c)), 'age': (r'the age $u$ in years, where $x=12u$', a*12), 'distance': (r'the distance $u$ in metres, where $u=1000x$', a/1000)}[xn]
        q.part(f'<p>The values of $x$ are now changed to {T(nw[0].replace("$ in", "$, in").replace(", where", ", where"))}.</p><p>Write down the correlation coefficient between $u$ and $y$.</p>', 1).ans('value', rr, sf=True).step(f'${sf3(rr)}$, because a change of units does not change $r$', 'A1').note('Correlation does not depend on the units.')
        P = q.part('<p>Find the gradient of the regression line of $y$ on $u$.</p>', 2).ans('value', nw[1], sf=True).step({'temperature': rf'$\frac{{{dots(a)}}}{{1.8}}$', 'age': rf'${dots(a)}\times12$', 'distance': rf'$\frac{{{dots(a)}}}{{1000}}$'}[xn], '(M1)').step(f'${approx(nw[1])}$', 'A1').note('Think how much y changes when u changes by 1.')
    else:
        nn = 7
        X = sorted(r.sample(range(10, 60), nn))
        g_ = R(r.int(4, 15), 10)
        Y = [int(round(float(g_*v))) + r.int(-5, 5) + 12 for v in X]
        a, b, rr, c, d = fit(X, Y)
        need(.8 < rr < .99 and len(set(Y)) == nn)
        ctx, xn, yn = r.choice([('the number of hours, $x$, that they studied and their mark, $y$, in a test', 'hours', 'mark'), ('their mark in physics, $x$, and their mark in chemistry, $y$', 'mark in physics', 'mark in chemistry')])
        q.stem = T('<p>For a group of $§$ students, the table shows §.</p>', q.g('nn', nn), ctx) + table(['$x$'] + [f'${q.g(f"x{i}", v)}$' for i, v in enumerate(X)], ['$y$'] + [f'${q.g(f"y{i}", v)}$' for i, v in enumerate(Y)])
        v = r.int(X[1], X[-2], X)
        w = r.int(min(Y)+3, max(Y)-3, Y)
        P = q.part(T('<p>Another student has $x=§$. Use the regression line of $y$ on $x$ to estimate the value of $y$ for this student.</p>', q.g('v', v)), 3).ans('value', a*v+b, sf=True, band=back(a)*v+back(b)).step(f'$y={dots(a)}\\,x{"+" if b > 0 else "-"}{dots(abs(b))}$', '(A1)').step(f'substitutes $x={v}$', '(M1)').step(f'${approx(a*v+b)}$', 'A1').note('Find the line of y on x, because you want to estimate y.', 'Regression → Graph → Calculate → Prediction given x.')
        P = q.part(T('<p>A third student has $y=§$. Use an appropriate regression line to estimate the value of $x$ for this student.</p>', q.g('w', w)), 3).ans('value', c*w+d, sf=True, band=back(c)*w+back(d)).step(f'uses the regression line of $x$ on $y$: $x={dots(c)}\\,y{"+" if d > 0 else "-"}{dots(abs(d))}$', '(M1)(A1)').step(f'${approx(c*w+d)}$', 'A1').slip((w-b)/a, 'This uses the line of y on x. To estimate x, use the line of x on y.').note('To estimate x, exchange the two lists and find the line of x on y.', 'Regression → enter y in the first column.')
        need(sf3(c*w+d) != sf3((w-b)/a))
        far = X[-1] + r.int(25, 60)
        q.part(T('<p>Explain why the regression line of $y$ on $x$ should not be used when $x=§$.</p>', q.g('far', far)), 1).proof().step(f'${far}$ is outside the values of $x$ in the table (${X[0]}$ to ${X[-1]}$), so this would be extrapolation', 'R1').note('A regression line is reliable only inside the interval of the data.')


@family('calc.volume_calc', 'Volumes of revolution with a calculator', {'vase': ['AHL5.17', 'SL5.11', 'SL2.10'], 'ring': ['AHL5.17', 'SL2.10', 'SL5.11'], 'fill': ['AHL5.17', 'SL5.11', 'AHL5.14']}, (2,), 'A', {'vase': 3, 'ring': 4, 'fill': 4}, points='')
def volume_calc(q, r, route):
    if route == 'vase':
        a, b, w = r.int(3, 7), r.int(1, 2), R(r.int(2, 6), 10)
        need(a > b+1)
        H = r.int(12, 30)
        f = a + b*sp.sin(w*x)
        fl = lam(f)
        ft = rf'{a}+{cf(b)}\sin {dstr(w)}x'
        what = r.choice(['vase', 'glass bottle', 'wooden table leg'])
        V_ = mp.pi*mp.quad(lambda s: fl(s)**2, mp.linspace(0, H, 5))
        q.stem = T(rf'<p>The curve $y=§$, for $0\leq x\leq§$, is rotated through $2\pi$ about the $x$-axis to make the shape of a {what}. The units are centimetres and the angle is in radians.</p>', q.g('f', f, ft), q.g('H', H))
        P = q.part('<p>Find the volume of the solid.</p>', 3).ans('value', V_, sf=True).step(rf'$\pi\int_0^{{{H}}}{br(ft)}^2\,\mathrm{{d}}x$', '(M1)(A1)').step(f'${approx(V_)}$ (cm$^3$)', 'A1').slip(V_/mp.pi, 'The factor π is missing.').note('Square the function, integrate it, and multiply by π.', 'Calculation → integral.')
        zz = zeros(lambda s: fl(s)-a-mp.mpf(b)/2, mp.mpf(0), mp.mpf(H), 400)
        xm = mp.pi/2/F_(w)
        need(xm < H-1)
        P = q.part('<p>Find the greatest radius of the solid, and write down the smallest value of $x$ at which it occurs.</p>', 2).ans('tuple', (sp.Integer(a+b), xm), rf'{a+b},\;x={sf3(xm)}', names=('radius', 'x'), sf=True).step(rf'${a+b},\;x={sf3(xm)}$ &nbsp; $({dots(xm)})$', 'A1A1').note('Use the graph, or the greatest value of the sine.')
        den = R(r.int(6, 27), 10)
        P = q.part(T('<p>The solid is made of a material with a mass of $§$ g per cm$§$. Find the mass in kilograms.</p>', q.g('den', den, dstr(den)), '^{' + S('3') + '}'), 2).ans('value', V_*F_(den)/1000, sf=True, band=back(V_)*F_(den)/1000).step(rf'$\frac{{{dots(V_)}\times{dstr(den)}}}{{1000}}$', '(M1)').step(f'${approx(V_*F_(den)/1000)}$ (kg)', 'A1').note('Multiply the volume by the mass of one cubic centimetre, and divide by 1000.')
    elif route == 'ring':
        a, b = r.int(2, 6), r.int(1, 3)
        kind = r.choice(['log', 'exp', 'root'])
        f, ft = {'log': (a*sp.log(x+1), rf'{a}\ln(x+1)'), 'exp': (a*(1-sp.exp(-x)), rf'{a}\left(1-\mathrm{{e}}^{{-x}}\right)'), 'root': (a*sp.sqrt(x), rf'{a}\sqrt{{x}}')}[kind]
        g_ = R(r.int(3, 9), 10)*b*x
        c = g_.coeff(x, 1)
        need(c != 1)
        zz = zeros(lam(f-g_), mp.mpf('0.05'), mp.mpf(60), 900)
        need(len(zz) == 1 and 1 < zz[0] < 15 and abs(zz[0]-mp.nint(zz[0])) > .02)
        X = zz[0]
        fl, gl = lam(f), lam(g_)
        A = mp.quad(lambda s: fl(s)-gl(s), [0, X])
        q.stem = T(r'<p>The region $R$ is enclosed by the curve $y=§$ and the line $y=§$.</p>', q.g('f', f, ft), q.g('g', g_, f'{dstr(c)}x'))
        P = q.part('<p>Find the area of $R$.</p>', 3).ans('value', A, sf=True).step(f'the graphs meet at $x=0$ and $x={dots(X)}$', '(A1)').step(rf'$\int_0^{{{dots(X)}}}{br(rf"{ft}-{dstr(c)}x")}\,\mathrm{{d}}x$', '(M1)').step(f'${approx(A)}$', 'A1').note('Find where the graphs meet, and integrate the upper function minus the lower one.', 'Grapher → Calculate → Intersection.')
        V_ = mp.pi*mp.quad(lambda s: fl(s)**2-gl(s)**2, [0, X])
        P = q.part(T(r'<p>Find the volume of the solid formed when $R$ is rotated through $2\pi$ about the $x$-axis.</p>'), 3).ans('value', V_, sf=True).step(rf'$\pi\int_0^{{{dots(X)}}}\left({br(ft)}^2-{br(f"{dstr(c)}x")}^2\right)\,\mathrm{{d}}x$', '(M1)(A1)').step(f'${approx(V_)}$', 'A1').slip(mp.pi*mp.quad(lambda s: (fl(s)-gl(s))**2, [0, X]), 'Square each function first, and then subtract. Do not square the difference.').note('The solid has a hole. Subtract the inner volume from the outer volume.')
    else:
        a, b = r.int(2, 9), r.int(2, 6)
        kind = r.choice(['quad', 'exp'])
        if kind == 'quad':
            H = r.int(6, 16)
            f, ft = x**2/a, rf'\frac{{x^2}}{{{a}}}'
            inv2, it = a*y, f'{a}y'
            lo = 0
        else:
            H = r.int(6, 20)
            f, ft = b*sp.exp(x/a)-b, rf'{b}\mathrm{{e}}^{{\frac{{x}}{{{a}}}}}-{b}'
            inv2, it = (a*sp.log((y+b)/sp.Integer(b)))**2, rf'\left({a}\ln\left(\frac{{y+{b}}}{{{b}}}\right)\right)^2'
        il = lam(inv2, y)
        V_ = mp.pi*mp.quad(il, [0, H/mp.mpf(4), H])
        what = r.choice(['bowl', 'fountain basin', 'glass'])
        q.stem = T(rf'<p>The part of the curve $y=§$ with $x\geq0$ and $0\leq y\leq§$ is rotated through $2\pi$ about the $y$-axis to make the inside of a {what}. The units are centimetres.</p>', q.g('f', f, ft), q.g('H', H))
        P = q.part(f'<p>Find the volume of water that the {what} can hold.</p>', 4).ans('value', V_, sf=True).step('attempt to write $x^2$ in terms of $y$', '(M1)').step(f'$x^2={it}$', 'A1').step(rf'$\pi\int_0^{{{H}}}{it}\,\mathrm{{d}}y$', '(M1)').step(f'${approx(V_)}$ (cm$^3$)', 'A1').note('For a rotation about the y-axis, integrate x² with respect to y.')
        frac = r.choice([25, 40, 50, 60, 75])
        fn2 = lambda s: mp.pi*mp.quad(il, [0, s/4, s]) - V_*frac/100
        h = root(fn2, mp.mpf('0.1'), mp.mpf(H))
        P = q.part(T(rf'<p>Water is poured in until the {what} is $§\%$ full. Find the depth of the water.</p>', q.g('frac', frac)), 3).ans('value', h, sf=True).step(rf'$\pi\int_0^h{it}\,\mathrm{{d}}y={dstr(R(frac, 100))}\times{dots(V_)}$', '(M1)').step('attempt to solve for $h$ with technology', '(M1)').step(f'${approx(h)}$ (cm)', 'A1').slip(mp.mpf(H)*frac/100, 'The width changes with the height, so this percentage of the depth does not give this percentage of the volume.').note('Put the upper limit h into the integral and solve the equation.', 'Equations → solver.')


@family('calc.tangent_calc', 'Tangents and normals with a calculator', {'meets_again': ['SL5.4', 'SL2.10', 'SL5.6'], 'implicit': ['AHL5.14', 'SL5.4', 'SL2.10'], 'angle_between': ['SL5.4', 'SL5.6', 'SL3.2', 'SL2.10']}, (2,), 'A', {'meets_again': 3, 'implicit': 4, 'angle_between': 4}, points='ABPQ')
def tangent_calc(q, r, route):
    ln = lambda m, c: f'y={sf3(m)}x{"+" if c > 0 else "-"}{sf3(abs(c))}'
    if route == 'meets_again':
        a, b = r.int(1, 4), r.int(1, 6)
        kind = r.choice(['xe', 'cubic', 'trig'])
        f, ft = {'xe': (a*x**2*sp.exp(-x), rf'{cf(a)}x^2\mathrm{{e}}^{{-x}}'), 'cubic': (x**3-a*x**2-b*x, lin([(1, 'x^3'), (-a, 'x^2'), (-b, 'x')])), 'trig': (x+a*sp.cos(x), rf'x+{cf(a)}\cos x')}[kind]
        p = R(r.int(3, 25), 10)
        need(p.q != 1)
        fl, dl = lam(f), lam(sp.diff(f, x))
        p_ = F_(p)
        m, c = dl(p_), fl(p_)-dl(p_)*p_
        need(abs(m) > .1 and abs(c) > .1)
        lo, hi = (mp.mpf(-6), mp.mpf(6))
        zz = [s for s in zeros(lambda s: fl(s)-m*s-c, lo, hi, 700) if abs(s-p_) > .05]
        need(len(zz) == 1 and abs(zz[0]) < 5.5 and abs(zz[0]-p_) > .5)
        q.stem = T(r'<p>Consider the curve $y=§$, for $§\leq x\leq§$' + (', where the angle is in radians' if kind == 'trig' else '') + '. The tangent to the curve at the point $P$, where $x=§$, meets the curve again at the point $Q$.</p>', q.g('f', f, ft), q.g('lo', -6), q.g('hi', 6), q.g('p', p, dstr(p)))
        P = q.part('<p>Find the equation of the tangent to the curve at $P$.</p>', 3).ans('tuple', (m, c), ln(m, c), names=('gradient', 'y-intercept'), sf=True).step(f'gradient ${dots(m)}$', '(A1)').step(f'$P$ has $y$-coordinate ${dots(fl(p_))}$', '(A1)').step(f'${ln(m, c)}$ &nbsp; $({dots(m)},\\;{dots(c)})$', 'A1').note('Find the gradient and the point with technology.', 'Grapher → Calculate → Tangent.')
        P = q.part('<p>Find the $x$-coordinate of $Q$.</p>', 2).ans('value', zz[0], f'x={sf3(zz[0])}', sf=True).step('attempt to find where the tangent meets the curve', '(M1)').step(f'$x={approx(zz[0])}$', 'A1').note('Draw the curve and the tangent with unrounded numbers.', 'Grapher → Calculate → Intersection.')
        A = abs(mp.quad(lambda s: fl(s)-m*s-c, sorted([p_, zz[0]])))
        need(A > .01)
        P = q.part('<p>Find the area of the region between the curve and the line segment $PQ$.</p>', 2).ans('value', A, sf=True).step(rf'$\left|\int_{{{dots(min(p_, zz[0])) if min(p_, zz[0]) != p_ else dstr(p)}}}^{{{dots(max(p_, zz[0])) if max(p_, zz[0]) != p_ else dstr(p)}}}\left(\text{{curve}}-\text{{tangent}}\right)\,\mathrm{{d}}x\right|$', '(M1)').step(f'${approx(A)}$', 'A1').note('Integrate the difference between the curve and the line.')
    elif route == 'implicit':
        a, b, c = r.int(1, 3), r.nz(-3, 3), r.int(8, 40)
        X0 = r.int(1, 4)
        G = x**2 + b*x*y + a*y**3
        ys = zeros(lam(G.subs(x, X0)-c, y), mp.mpf(-8), mp.mpf(8), 800)
        need(len(ys) == 1 and abs(ys[0]-mp.nint(ys[0])) > .02 and abs(ys[0]) > .2)
        Y = ys[0]
        gx, gy = sp.lambdify((x, y), sp.diff(G, x), 'mpmath'), sp.lambdify((x, y), sp.diff(G, y), 'mpmath')
        m = -gx(mp.mpf(X0), Y)/gy(mp.mpf(X0), Y)
        need(abs(m) > .05 and abs(gy(mp.mpf(X0), Y)) > .5)
        ft = lin([(1, 'x^2'), (b, 'xy'), (a, 'y^3')])
        num, den = lin([(-2, 'x'), (-b, 'y')]), lin([(b, 'x'), (3*a, 'y^2')])
        q.stem = T('<p>A curve has equation $§=§$.</p>', q.g('G', G, ft), q.g('c', c))
        P = q.part(r'<p>Show that $\dfrac{\mathrm{d}y}{\mathrm{d}x}=§$.</p>'.replace('§', q.g('d', (-2*x-b*y)/(b*x+3*a*y**2), rf'\frac{{{num}}}{{{den}}}')), 3).proof().step('attempt to differentiate with respect to $x$, with the product rule', 'M1').step(rf'$2x{signed(b) if abs(b) > 1 else ("+" if b > 0 else "-")}{br(r"y+x\frac{\mathrm{d}y}{\mathrm{d}x}")}+{3*a}y^2\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}=0$', 'A1').step(rf'${br(den)}\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={num}$', 'A1').step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}=\frac{{{num}}}{{{den}}}$', 'AG').note('Each term with y gives a factor dy/dx. Use the product rule for xy.')
        P = q.part(T('<p>The point $P$ on the curve has $x$-coordinate $§$. Find the $y$-coordinate of $P$.</p>', q.g('X0', X0)), 2).ans('value', Y, f'y={sf3(Y)}', sf=True).step(f'attempt to solve ${lin([(a, "y^3"), (b*X0, "y"), (X0*X0-c, "")])}=0$', '(M1)').step(f'$y={approx(Y)}$', 'A1').note('Put the x-coordinate into the equation of the curve and solve for y.')
        P = q.part('<p>Find the gradient of the normal to the curve at $P$.</p>', 2).ans('value', -1/m, sf=True, band=gy(mp.mpf(X0), back(Y))/gx(mp.mpf(X0), back(Y))).step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={dots(m)}$', '(A1)').step(f'${approx(-1/m)}$', 'A1').slip(m, 'This is the gradient of the tangent.').note('Find the gradient of the tangent at P and take the negative reciprocal.')
    else:
        a, b = r.int(2, 8), r.int(1, 4)
        pr_ = r.choice([(a*sp.exp(-x), rf'{a}\mathrm{{e}}^{{-x}}', x**2, 'x^2'), (sp.log(x), r'\ln x', sp.Integer(a)/x, rf'\frac{{{a}}}{{x}}'), (sp.sqrt(x), r'\sqrt{x}', a-x**2, f'{a}-x^2'), (sp.exp(x)-1, r'\mathrm{e}^x-1', sp.Integer(a)/x, rf'\frac{{{a}}}{{x}}')])
        f, ft, g_, gt_ = pr_
        zz = zeros(lam(f-g_), mp.mpf('0.02'), mp.mpf(12), 700)
        need(len(zz) == 1)
        X = zz[0]
        need(abs(X-mp.nint(X)) > .02)
        m1, m2 = lam(sp.diff(f, x))(X), lam(sp.diff(g_, x))(X)
        q.stem = T('<p>The curves $y=§$ and $y=§$, for $x&gt;0$, meet at the point $P$.</p>', q.g('f', f, ft), q.g('g', g_, gt_))
        P = q.part('<p>Find the coordinates of $P$.</p>', 2).ans('tuple', (X, lam(f)(X)), rf'({sf3(X)},\,{sf3(lam(f)(X))})', sf=True).step(rf'$({sf3(X)},\,{sf3(lam(f)(X))})$ &nbsp; $({dots(X)},\;{dots(lam(f)(X))})$', 'A1A1').note('Draw both graphs and use the intersection tool.', 'Grapher → Calculate → Intersection.')
        an = abs(D(mp.atan(m1))-D(mp.atan(m2)))
        an = min(an, 180-an)
        need(5 < an < 88)
        P = q.part('<p>Find the acute angle between the tangents to the two curves at $P$, in degrees.</p>', 5).ans('value', an, dg(an), sf=True)
        P.step(f'attempt to find the gradient of each curve at $x={dots(X)}$', '(M1)').step(f'${dots(m1)}$ and ${dots(m2)}$', 'A1A1').step(rf'angles with the $x$-axis: ${dots(D(mp.atan(m1)))}^\circ$ and ${dots(D(mp.atan(m2)))}^\circ$', '(M1)').step(f'${approx(an, "^"+chr(92)+"circ")}$', 'A1').note('The gradient is the tangent of the angle that the line makes with the x-axis. Find both angles and compare them.', 'Settings → Angle measure → Degrees.')


@family('stat.bayes_calc', 'Bayes’ theorem with a calculator', {'two_tests': ['AHL4.13', 'SL4.6', 'SL4.11'], 'binomial_source': ['AHL4.13', 'SL4.8', 'SL4.11'], 'normal_source': ['AHL4.13', 'SL4.9', 'SL4.11']}, (2,), 'A', {'two_tests': 4, 'binomial_source': 4, 'normal_source': 4}, points='AB')
def bayes_calc(q, r, route):
    if route == 'two_tests':
        p, s, f = R(r.int(1, 12), 100), R(r.int(85, 99), 100), R(r.int(2, 12), 100)
        what, has, test = r.choice([('illness', 'a person', 'a test'), ('fault', 'a machine part', 'a scanner'), ('virus', 'an animal', 'a test')])
        who = {'illness': 'people', 'fault': 'machine parts', 'virus': 'animals'}[what]
        P_, S_, Fp = F_(p), F_(s), F_(f)
        q.stem = T(rf'<p>In a large population, $§\%$ of {who} have a certain {what}. {test[0].upper()+test[1:]} gives a positive result for $§\%$ of the {who} that have the {what}, and for $§\%$ of the {who} that do not have it. The results of repeated tests on the same {has.split(" ", 1)[1]} are independent.</p>', q.g('p', 100*p), q.g('s', 100*s), q.g('f', 100*f))
        pos = P_*S_+(1-P_)*Fp
        P = q.part(f'<p>{has[0].upper()+has[1:]} is chosen at random and tested once. Find the probability that the result is positive.</p>', 2).ans('value', pos, sf=True).step(rf'${dstr(p)}\times{dstr(s)}+{dstr(1-p)}\times{dstr(f)}$', '(M1)').step(f'$={approx(pos)}$', 'A1').note('Draw a tree diagram and add the two branches with a positive result.')
        w = P_*S_/pos
        P = q.part(f'<p>The result is positive. Find the probability that this {has.split(" ", 1)[1]} has the {what}.</p>', 2).ans('value', w, sf=True, band=P_*S_/back(pos)).step(rf'$\frac{{{dstr(p)}\times{dstr(s)}}}{{{dots(pos)}}}$', '(M1)').step(f'${approx(w)}$', 'A1').slip(S_, 'This is the probability of a positive result when the condition is already known. The question asks for the opposite direction.').note('Divide the branch that you want by the total from part (a).')
        w2 = P_*S_**2/(P_*S_**2+(1-P_)*Fp**2)
        P = q.part(f'<p>The same {has.split(" ", 1)[1]} is tested again, and the second result is also positive. Find the probability that it has the {what}, now that both results are known.</p>'.replace(' that it has', ' that this person has' if what == 'illness' else ' that it has'), 3).ans('value', w2, sf=True).step('attempt to use two positive results on both branches', '(M1)').step(rf'$\frac{{{dstr(p)}\times{dstr(s)}^2}}{{{dstr(p)}\times{dstr(s)}^2+{dstr(1-p)}\times{dstr(f)}^2}}$', '(A1)').step(f'${approx(w2)}$', 'A1').note('Each branch now has two positive results, so square the probability of a positive result on each branch.')
    elif route == 'binomial_source':
        p1, p2 = R(r.int(2, 9), 100)*5, R(r.int(10, 17), 100)*5
        nn = r.int(5, 12)
        c = r.int(1, nn-1)
        A, B = bpmf(nn, F_(p1), c), bpmf(nn, F_(p2), c)
        need(.02 < A < .5 and .02 < B < .5)
        w0 = R(r.choice([30, 40, 50, 60, 70]), 100)
        obj, ev = r.choice([('coin', 'heads'), ('spinner', 'red')])
        thr = {'coin': 'thrown', 'spinner': 'spun'}[obj]
        q.stem = T(rf'<p>A box contains two types of {obj}. For type $A$ the probability of {ev} is $§$ each time, and for type $B$ it is $§$. A {obj} is taken from the box at random. The probability that it is of type $A$ is $§$. This {obj} is {thr} $§$ times.</p>', q.g('p1', p1, dstr(p1)), q.g('p2', p2, dstr(p2)), q.g('w0', w0, dstr(w0)), q.g('nn', nn))
        times = T('exactly $§$ times', q.g('c', c)) if c > 1 else 'exactly once'
        P = q.part(f'<p>Given that the {obj} is of type $A$, find the probability that it lands on {ev} {times}.</p>', 2).ans('value', A, sf=True).step(rf'$X\sim\mathrm{{B}}({nn},\,{dstr(p1)})$, ${Pr}(X={c})$', '(M1)').step(f'${approx(A)}$', 'A1').note('The number of successes is binomial.', 'Distributions → Binomial.')
        tot = F_(w0)*A+(1-F_(w0))*B
        P = q.part(f'<p>Find the probability that the {obj} chosen lands on {ev} {times}.</p>', 3).ans('value', tot, sf=True, band=F_(w0)*back(A)+(1-F_(w0))*back(B)).step(f'probability for type $B$: ${dots(B)}$', '(A1)').step(rf'${dstr(w0)}\times{dots(A)}+{dstr(1-w0)}\times{dots(B)}$', '(M1)').step(f'${approx(tot)}$', 'A1').note('Weight the two binomial probabilities by the probabilities of the types.')
        w = F_(w0)*A/tot
        P = q.part(f'<p>Given that the {obj} lands on {ev} {times}, find the probability that it is of type $A$.</p>', 2).ans('value', w, sf=True, band=F_(w0)*back(A)/back(tot)).step(rf'$\frac{{{dstr(w0)}\times{dots(A)}}}{{{dots(tot)}}}$', '(M1)').step(f'${approx(w)}$', 'A1').note('Bayes’ theorem: the branch for type A divided by the total.')
        need(.03 < w < .97)
    else:
        from .j_calculator import Phi
        m1, m2 = r.int(18, 30), r.int(31, 45)
        s1, s2 = r.int(3, 6), r.int(3, 8)
        need(m2 - m1 > 3)
        c = r.int(m1+1, m2-1)
        sh = r.choice([30, 40, 60, 70, 80])
        tr, one, two = r.choice([('A person travels to work', 'by bus', 'by bicycle'), ('A student goes to school', 'by train', 'by car')])
        q.stem = T(r'<p>§ § on $§\%$ of days, and § on the other days. The journey time in minutes is normally distributed. § it has mean $§$ and standard deviation $§$, and § it has mean $§$ and standard deviation $§$.</p>', tr, one, q.g('sh', sh), two, one[0].upper()+one[1:], q.g('m1', m1), q.g('s1', s1), two, q.g('m2', m2), q.g('s2', s2))
        a, b = Phi(mp.mpf(c-m1)/s1), Phi(mp.mpf(c-m2)/s2)
        need(.01 < b and a < .995)
        tot = mp.mpf(sh)/100*a + mp.mpf(100-sh)/100*b
        w = mp.mpf(sh)/100*a/tot
        P = q.part(T('<p>Find the probability that the journey takes less than $§$ minutes on a day chosen at random.</p>', q.g('c', c)), 3).ans('value', tot, sf=True).step(f'${dots(a)}$ and ${dots(b)}$', '(A1)').step(rf'${dstr(R(sh, 100))}\times{dots(a)}+{dstr(R(100-sh, 100))}\times{dots(b)}$', '(M1)').step(f'${approx(tot)}$', 'A1').note('Find the normal probability for each way of travelling, and weight them.', 'Distributions → Normal.')
        P = q.part(T(f'<p>On one day the journey takes less than $§$ minutes. Find the probability that it was {one}.</p>', q.g('c', c)), 2).ans('value', w, sf=True, band=mp.mpf(sh)/100*back(a)/back(tot)).step(rf'$\frac{{{dstr(R(sh, 100))}\times{dots(a)}}}{{{dots(tot)}}}$', '(M1)').step(f'${approx(w)}$', 'A1').note('Divide the branch that you want by the total.')
        nn = r.int(4, 10)
        v = 1-(1-tot)**nn
        need(v < .9995)
        P = q.part(T('<p>Find the probability that the journey takes less than $§$ minutes on at least one of $§$ days. Assume that the days are independent.</p>', q.g('c', c), q.g('nn', nn)), 2).ans('value', v, sf=True, band=1-(1-back(tot))**nn).step(f'$1-{br("1-"+dots(tot))}^{{{nn}}}$', '(M1)').step(f'${approx(v)}$', 'A1').note('Subtract the probability that it never happens from 1.')


@family('vec.space_calc', 'Angles and distances in space with a calculator', {'cuboid': ['AHL3.12', 'AHL3.13', 'SL3.1'], 'point_to_line': ['AHL3.14', 'AHL3.13', 'AHL3.16'], 'box_volume': ['AHL3.16', 'AHL3.17', 'AHL3.18']}, (2,), 'A', {'cuboid': 3, 'point_to_line': 4, 'box_volume': 4}, points='ABCDEFGHOPM')
def space_calc(q, r, route):
    if route == 'cuboid':
        a, b, c = r.sample(range(3, 15), 3)
        q.stem = T(r'<p>A room has the shape of a cuboid. One corner is at the origin $O$, and three edges lie along the axes. The opposite corner is $G§$, where distances are in metres. The points $A§$, $B§$ and $C§$ are also corners of the room, and $M$ is the midpoint of $AG$.</p>', q.g('G', (a, b, c), co((a, b, c))), q.g('A', (a, 0, 0), co((a, 0, 0))), q.g('B', (0, b, 0), co((0, b, 0))), q.g('C', (0, 0, c), co((0, 0, c))))
        M = (sp.Integer(a), R(b, 2), R(c, 2))
        P = q.part('<p>Write down the coordinates of $M$.</p>', 1).ans('tuple', M, co(M)).step(f'${co(M)}$', 'A1').note('Take the mean of the coordinates of the two ends.')
        d1, d2 = V(a, b, c), V(-a, b, 0)
        cs = d1.dot(V(*M))/sp.sqrt(d1.dot(d1)*V(*M).dot(V(*M)))
        an = D(mp.acos(F_(cs)))
        P = q.part(r'<p>Find the size of $G\hat{O}M$, in degrees.</p>', 3).ans('value', an, dg(an), sf=True).step(rf'attempt to use the scalar product of $\overrightarrow{{OG}}$ and $\overrightarrow{{OM}}$', '(M1)').step(rf'scalar product ${dots(F_(d1.dot(V(*M))))}$, magnitudes ${dots(mp.sqrt(F_(d1.dot(d1))))}$ and ${dots(mp.sqrt(F_(V(*M).dot(V(*M)))))}$', '(A1)').step(f'${approx(an, "^"+chr(92)+"circ")}$', 'A1').note('Find the two vectors from O and use the scalar product.', 'Settings → Angle measure → Degrees.')
        u, v = V(M[0], M[1]-b, M[2]), V(0, -b, c)
        cp = u.cross(v)
        ar = mp.sqrt(F_(cp.dot(cp)))/2
        P = q.part('<p>Find the area of triangle $BCM$.</p>', 3).ans('value', ar, sf=True).step(rf'$\overrightarrow{{BM}}={col(u)}$ and $\overrightarrow{{BC}}={col(v)}$', '(A1)').step(rf'$\frac{{1}}{{2}}\left|\overrightarrow{{BM}}\times\overrightarrow{{BC}}\right|$', '(M1)').step(f'${approx(ar)}$ (m$^2$)', 'A1').note('Half the magnitude of a vector product gives the area of a triangle.')
    elif route == 'point_to_line':
        A, d = V(r.int(-6, 7), r.int(-6, 7), r.int(-6, 7)), V(r.nz(-5, 5), r.nz(-5, 5), r.nz(-5, 5))
        P0 = V(r.int(-6, 7), r.int(-6, 7), r.int(-6, 7))
        l0 = R((P0-A).dot(d), d.dot(d))
        need(l0.q > 1 and l0 != 0 and math.gcd(math.gcd(abs(int(d[0])), abs(int(d[1]))), abs(int(d[2]))) == 1)
        F = A+l0*d
        ds = mp.sqrt(F_((P0-F).dot(P0-F)))
        need(ds > 1)
        q.stem = T(r'<p>The line $L$ has equation $\boldsymbol{r}=§+\lambda§$. The point $P$ has coordinates $§$, and $F$ is the point on $L$ that is closest to $P$.</p>', q.g('A', tuple(A), col(A)), q.g('d', tuple(d), col(d)), q.g('P', tuple(P0), co(P0)))
        w = A-P0
        P = q.part(r'<p>Find the value of $\lambda$ at $F$.</p>', 3).ans('value', F_(l0), rf'\lambda={sf3(F_(l0))}', sf=True).step(rf'$\overrightarrow{{PF}}={col(w)}+\lambda{col(d)}$', 'A1').step(rf'$\overrightarrow{{PF}}\cdot{col(d)}=0$, so ${lin([(w.dot(d), ""), (d.dot(d), chr(92)+"lambda")])}=0$', 'M1', (w.dot(d)+d.dot(d)*l0, 0)).step(rf'$\lambda={approx(F_(l0))}$', 'A1').note('PF is perpendicular to the line, so its scalar product with the direction is zero.')
        P = q.part('<p>Find the distance from $P$ to $L$.</p>', 2).ans('value', ds, sf=True, band=mp.sqrt(sum((F_(a)+back(F_(l0))*F_(b))**2 for a, b in zip(w, d)))).step(r'attempt to find $\left|\overrightarrow{PF}\right|$', '(M1)').step(f'${approx(ds)}$', 'A1').note('Put the value of λ into the vector PF and find its length.')
        B = A + r.choice([2, 3, -2])*d
        k0 = (B-A)[0]//d[0]
        ar = mp.sqrt(F_((B-A).dot(B-A)))*ds/2
        P = q.part(T(rf'<p>The points $A$ and $B$ on $L$ are given by $\lambda=0$ and $\lambda=§$. Find the area of triangle $ABP$.</p>', q.g('k0', k0)), 2).ans('value', ar, sf=True, band=mp.sqrt(F_((B-A).dot(B-A)))*back(ds)/2).step(rf'$\frac{{1}}{{2}}\times{dots(mp.sqrt(F_((B-A).dot(B-A))))}\times{dots(ds)}$', '(M1)').step(f'${approx(ar)}$', 'A1').note('AB is the base, and the distance from P to the line is the height.')
    else:
        a, b, c = [V(r.int(-5, 7), r.int(-5, 7), r.int(-3, 7)) for _ in range(3)]
        N = a.cross(b)
        v = N.dot(c)
        need(N.norm() != 0 and abs(v) > 5 and all(N) and all(any(w) for w in (a, b, c)))
        L = mp.sqrt(F_(N.dot(N)))
        need(abs(L-mp.nint(L)) > .01)
        q.stem = T(r'<p>The points $A§$, $B§$ and $C§$ and the origin $O$ are the vertices of a solid with four triangular faces.</p>', q.g('A', tuple(a), co(a)), q.g('B', tuple(b), co(b)), q.g('C', tuple(c), co(c)))
        P = q.part(r'<p>Find $\overrightarrow{OA}\times\overrightarrow{OB}$.</p>', 2).ans('tuple', tuple(N), col(N)).step('attempt to find the vector product', '(M1)').step(f'${col(N)}$', 'A1').note('Use the formula in the booklet, one component at a time.')
        P = q.part('<p>Find the area of the face $OAB$.</p>', 2).ans('value', L/2, sf=True).step(rf'$\frac{{1}}{{2}}\sqrt{{{N.dot(N)}}}$', '(M1)').step(f'${approx(L/2)}$', 'A1').note('Half the magnitude of the vector product.')
        h = abs(F_(v))/L
        P = q.part('<p>Find the perpendicular distance from $C$ to the plane that contains $O$, $A$ and $B$.</p>', 3).ans('value', h, sf=True).step(r'attempt to use a projection of $\overrightarrow{OC}$ onto the normal vector', '(M1)').step(rf'$\frac{{\left|{v}\right|}}{{\sqrt{{{N.dot(N)}}}}}$', '(A1)').step(f'${approx(h)}$', 'A1').note('The vector product is normal to the plane. Project OC onto it.')
        P = q.part('<p>Hence find the volume of the solid.</p>', 1).ans('value', abs(R(v))/6).step(f'${tx(abs(R(v))/6)}$', 'A1').note('The volume is one third of the area of the base multiplied by the height.')
