import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from ..fig import Axes

R = sp.Rational
x, y, k = sp.symbols('x y k')
ln, pi = sp.log, sp.pi
br = lambda c: 'x' if c == 0 else rf'\left(x{signed(-c)}\right)'
pt = lambda a, b: rf'\left({tx(a)},\,{tx(b)}\right)'


def lab(v):
    v = sp.sympify(v)
    return str(v) if v.q == 1 else f'{v.p}/{v.q}'


@family('func.rational', 'Rational functions',
        {'two_vertical': ['AHL2.13', 'AHL1.11', 'SL5.8', 'SL5.11'], 'oblique': ['AHL2.13', 'SL5.8', 'SL5.11', 'SL2.7'],
         'range_by_discriminant': ['AHL2.13', 'SL2.7', 'AHL2.15', 'AHL5.15', 'AHL5.16']}, (1,), 'B', {'two_vertical': 3, 'oblique': 3, 'range_by_discriminant': 5})
def rational(q, r, route):
    if route == 'two_vertical':
        u, v, s = r.choice([(1, 4, 2), (4, 1, 2), (-1, -4, 2), (-4, -1, 2), (1, 9, 3), (-1, -9, 3), (2, 8, 4), (-2, -8, 4)])
        u, v = sorted((u, v))
        g = sp.gcd(u, v)
        K = sp.Integer((v-u)//g)
        x0 = r.nz(-6, 6)
        a, b = x0+u, x0+v
        need(a != 0 and b != 0 and 0 not in (x0-s, x0+s) and abs(a) <= 9 and abs(b) <= 9)
        f = K*(x-x0)/((x-a)*(x-b))
        A, B = R(-u, g), R(v, g)
        x1, x2 = x0-s, x0+s
        y1, y2 = f.subs(x, x1), f.subs(x, x2)
        p = max(a, b, x0) + r.int(1, 3)
        w = p + r.int(1, 4)
        base = R(w-a, p-a)**A * R(w-b, p-b)**B
        need(base.p < 3000 and base.q < 3000 and base > 0 and base != 1)
        ft = rf'\frac{{{lin([(K, "x"), (-K*x0, "")])}}}{{{br(a)}{br(b)}}}'
        yi = f.subs(x, 0)
        q.stem = rf'<p>The function $f$ is defined by $f(x)={q.g("f", f, ft)}$, where $x\in\mathbb{{R}},\;x\neq {q.g("a", min(a,b))},\;x\neq {q.g("b", max(a,b))}$.</p>'
        P = q.part('<p>Write down the equations of the vertical asymptotes and the equation of the horizontal asymptote of the graph of $f$.</p>', 3)
        P.ans('set', [a, b], f'x={min(a,b)},\\;x={max(a,b)}').ans('value', sp.Integer(0), 'y=0')
        P.step(f'$x={min(a,b)},\\;x={max(a,b)}$', 'A1A1').step('$y=0$', 'A1').note('An asymptote is a line, so write it as an equation. “y = 0” scores; “0” does not.')
        P = q.part('<p>Find the coordinates of the points where the graph of $f$ intersects the axes.</p>', 2)
        P.ans('tuple', (x0, 0), f'({x0},\\,0)').ans('tuple', (0, yi), pt(0, yi))
        P.step(f'$({x0},\\,0)$', 'A1', (f.subs(x, x0), 0)).step(f'${pt(0, yi)}$', 'A1')
        P = q.part(f"<p>Find the coordinates of the points where $f'(x)={S('0')}$.</p>", 6)
        P.ans('tuple', (x1, y1), pt(x1, y1)).ans('tuple', (x2, y2), pt(x2, y2))
        D = sp.expand((x-a)*(x-b))
        nq = sp.expand(D - (x-x0)*sp.diff(D, x))
        P.step('attempt to use the quotient rule (or the product rule)', 'M1')
        P.step(rf"$f'(x)=\frac{{{'' if K == 1 else K}\left({tx(D)}\right)-\left({lin([(K,'x'),(-K*x0,'')])}\right)\left({tx(sp.diff(D, x))}\right)}}{{{br(a)}^2{br(b)}^2}}$", 'A1', (sp.diff(f, x), K*nq/D**2))
        P.step('sets the numerator equal to zero', 'M1').step(f'${tx(sp.expand(-nq))}=0$', 'A1', (sp.expand(-nq), sp.expand((x-x1)*(x-x2))))
        P.step(f'${pt(x1, y1)}$', 'A1', (f.subs(x, x1), y1)).step(f'${pt(x2, y2)}$', 'A1', (f.subs(x, x2), y2))
        P.note('A fraction is zero only when its numerator is zero, so ignore the denominator once you have the derivative.')
        P = q.part('<p>Sketch the graph of $f$, clearly indicating the asymptotes with their equations, and the coordinates of the axis intercepts and of the points found in part (c).</p>', 5).proof()
        lo, hi = min(x1, a, 0) - 3, max(x2, b, 0) + 4
        top = 2.4*float(max(abs(y1), abs(y2)))
        F = sp.lambdify(x, f)
        ax = Axes(float(lo), float(hi), -top, top, 400, 270).plot(F).vline(float(a), f'x = {a}').vline(float(b), f'x = {b}')
        f2 = sp.diff(f, x, 2)
        for px_, py_ in ((x1, y1), (x2, y2)):
            ax.dot(float(px_), float(py_), f'({lab(px_)}, {lab(py_)})', 0, 17 if f2.subs(x, px_) > 0 else -9, 'middle')
        ax.dot(x0, 0).dot(0, float(yi))
        P.step('{FIG}').figure = ax.svg()
        P.step('three branches with correct shape', 'A1').step('all three asymptotes drawn and labelled with their equations', 'A1').step('correct behaviour on each side of both vertical asymptotes and at each end', 'A1').step(f'axis intercepts $({x0},\\,0)$ and ${pt(0, yi)}$ in approximately correct positions', 'A1').step('local maximum and local minimum labelled in the correct positions', 'A1')
        P.note('Draw asymptotes first as dashed lines, then plot intercepts and turning points, then join. Label everything with coordinates.')
        P = q.part('<p>Express $f(x)$ in partial fractions.</p>', 3)
        pf = lambda c, d: (rf'\frac{{{abs(c)}}}{{x{signed(-d)}}}')
        pt_ = ('-' if A < 0 else '') + pf(A, a) + ('-' if B < 0 else '+') + pf(B, b)
        if A < 0 < B:
            pt_ = pf(B, b) + '-' + pf(A, a)
        P.ans('expr', A/(x-a) + B/(x-b), pt_)
        P.step(rf'$\frac{{{lin([(K,"x"),(-K*x0,"")])}}}{{{br(a)}{br(b)}}}=\frac{{A}}{{x{signed(-a)}}}+\frac{{B}}{{x{signed(-b)}}}$', '(M1)')
        P.step(f'$A={A}$, $B={B}$', 'A1', (sp.together(A/(x-a)+B/(x-b)), f)).step(f'$f(x)={pt_}$', 'A1')
        P.slip(A/(x-b) + B/(x-a), 'You swapped the two numerators.')
        val = ln(base)
        P = q.part(f'<p>Hence find the area of the region enclosed by the graph of $f$, the $x$-axis and the lines $x={q.g("p", p)}$ and $x={q.g("w", w)}$. Give your answer in the form $\\ln q$, where $q\\in\\mathbb{{Q}}$.</p>', 4)
        P.ans('value', val, rf'\ln {tx(base)}' if base.q == 1 else rf'\ln\left({tx(base)}\right)')
        cf = lambda c: '' if abs(c) == 1 else str(abs(c))
        T = lambda h: ('-' if A < 0 else '') + f'{cf(A)}\\ln {abs(h-a)}' + ('-' if B < 0 else '+') + f'{cf(B)}\\ln {abs(h-b)}'
        an = ('-' if A < 0 else '') + rf'{cf(A)}\ln\left|x{signed(-a)}\right|' + ('-' if B < 0 else '+') + rf'{cf(B)}\ln\left|x{signed(-b)}\right|'
        P.step(rf'$\left[{an}\right]_{{{p}}}^{{{w}}}$', 'A1', (sp.diff(A*ln(x-a)+B*ln(x-b), x), f)).step('substitutes both limits', 'M1')
        P.step(rf'$\left({T(w)}\right)-\left({T(p)}\right)$', 'A1', (A*ln(w-a)+B*ln(w-b)-A*ln(p-a)-B*ln(p-b), val)).step(f'$={P.answers[0].tex}$', 'A1')
        P.note('Combine logarithms at the end: m ln a = ln aᵐ and ln a − ln b = ln(a/b).')

    elif route == 'oblique':
        a, w, p = r.nz(-4, 4), r.int(1, 4), r.nz(-5, 5)
        c = w*w*r.choice([1, 1, 1])
        need(p + a != 0)
        num = sp.expand((x+p)*(x-a) + c)
        b1, c1 = num.coeff(x, 1), num.coeff(x, 0)
        need(b1 != 0 and c1 != 0)
        f = num/(x-a)
        xm, xn = a-w, a+w
        ym, yn = a+p-2*w, a+p+2*w
        h1 = r.int(1, 3)
        h2 = h1*r.int(2, 5)
        q.stem = rf'<p>The function $f$ is defined by $f(x)={q.g("f", f, rf"{chr(92)}frac{{{tx(num)}}}{{x{signed(-a)}}}")}$, where $x\in\mathbb{{R}},\;x\neq {q.g("a", a)}$.</p>'
        frm = rf'x{signed(p)}+\frac{{{c}}}{{x{signed(-a)}}}'
        P = q.part(f'<p>Show that $f(x)={q.g("form", x+p+c/(x-a), frm)}$.</p>', 2).proof()
        P.step('attempt to use algebraic division, or to write the right-hand side as a single fraction', 'M1').step(rf'$\frac{{\left(x{signed(p)}\right)\left(x{signed(-a)}\right)+{c}}}{{x{signed(-a)}}}=\frac{{{tx(num)}}}{{x{signed(-a)}}}$', 'A1', (sp.expand((x+p)*(x-a)+c), num)).step(f'$f(x)={frm}$', 'AG')
        P = q.part('<p>Write down the equations of the two asymptotes of the graph of $f$.</p>', 2)
        P.ans('value', sp.Integer(a), f'x={a}').ans('expr', x+p, f'y=x{signed(p)}').step(f'$x={a}$', 'A1').step(f'$y=x{signed(p)}$', 'A1')
        P.note('Once f is written as (line) + (fraction that tends to 0), the line is the oblique asymptote.')
        P = q.part('<p>Find the coordinates of the local maximum point and the coordinates of the local minimum point of the graph of $f$.</p>', 6)
        P.ans('tuple', (xm, ym), f'({xm},\\,{ym})', names=('maximum',)).ans('tuple', (xn, yn), f'({xn},\\,{yn})', names=('minimum',))
        den = br(a)
        P.step(rf"$f'(x)=1-\frac{{{c}}}{{{den}^2}}$", 'M1A1', (sp.diff(f, x), 1-c/(x-a)**2)).step(f"sets $f'(x)=0$: ${den}^2={c}$", 'M1', ((xm-a)**2, c))
        P.step(rf"$f''(x)=\frac{{{2*c}}}{{{den}^3}}$, or a sign diagram for $f'$, is used to identify the maximum and the minimum", 'R1', (sp.diff(f, x, 2), 2*c/(x-a)**3))
        P.step(f'maximum $({xm},\\,{ym})$', 'A1', (f.subs(x, xm), ym)).step(f'minimum $({xn},\\,{yn})$', 'A1', (f.subs(x, xn), yn))
        P.note('Here the local maximum is lower than the local minimum. That is fine: “local” only compares nearby points. Differentiate the form from part (a), not the original quotient.')
        P = q.part('<p>Sketch the graph of $f$, clearly indicating the asymptotes with their equations, and the coordinates of the $y$-intercept and of the points found in part (c).</p>', 4).proof()
        sp_ = max(3*w, 5)
        F = sp.lambdify(x, f)
        ax = Axes(min(a-sp_, -1), max(a+sp_, 1), min(a+p-3.2*w-2, -1), max(a+p+3.2*w+2, 1), 380, 290).plot(F).vline(a, f'x = {a}').plot(lambda t: t+p, dash=True, width=1)
        ax.dot(xm, ym, f'({xm}, {ym})', 0, -9, 'middle').dot(xn, yn, f'({xn}, {yn})', 0, 18, 'middle')
        T_ = min(a+sp_, ax.y1-p)*.55 + a*.45
        ax.label(T_, T_+p, f'y = x{signed(p)}'.replace('+', ' + ').replace('-', ' - '), 8, 14, 'start')
        yi = f.subs(x, 0)
        ax.dot(0, float(yi))
        P.step('{FIG}').figure = ax.svg()
        P.step('two branches with correct shape, one on each side of the vertical asymptote', 'A1').step('correct behaviour approaching both asymptotes, which are drawn and labelled', 'A1').step('turning points in approximately correct positions', 'A1').step(f'$y$-intercept ${pt(0, yi)}$', 'A1', (f.subs(x, 0), yi))
        P = q.part('<p>Hence write down the set of values of $k$ for which the equation $f(x)=k$ has no real solutions.</p>', 2)
        P.ans('interval', (ym, yn), f'{ym}&lt;k&lt;{yn}').step(f'${ym}&lt;k&lt;{yn}$', 'A1A1', (sp.discriminant(sp.expand(num - ym*(x-a)), x), 0), (sp.discriminant(sp.expand(num - yn*(x-a)), x), 0))
        P.step('<i>Award <b>A1</b> for correct end points and <b>A1</b> for strict inequalities.</i>').note('Imagine sliding a horizontal line up the sketch. It misses the curve only in the gap between the two turning points.')
        lo, hi = a+h1, a+h2
        val = c*ln(R(h2, h1))
        P = q.part(f'<p>The region $R$ is enclosed by the graph of $f$, its oblique asymptote and the lines $x={q.g("lo", lo)}$ and $x={q.g("hi", hi)}$.</p><p>Find the exact area of $R$.</p>', 4)
        vt = ('' if c == 1 else str(c)) + r'\ln ' + tx(R(h2, h1)) if R(h2, h1).q == 1 else ('' if c == 1 else str(c)) + rf'\ln\left({tx(R(h2, h1))}\right)'
        P.ans('value', val, vt).step(rf'attempt to form the integral of the difference: $\int_{{{lo}}}^{{{hi}}}\left(f(x)-\left(x{signed(p)}\right)\right)\,\mathrm{{d}}x$', 'M1')
        P.step(rf'$=\int_{{{lo}}}^{{{hi}}}\frac{{{c}}}{{x{signed(-a)}}}\,\mathrm{{d}}x$', 'A1', (sp.simplify(f-(x+p)), c/(x-a))).step(rf'$=\left[{"" if c == 1 else c}\ln\left|x{signed(-a)}\right|\right]_{{{lo}}}^{{{hi}}}$', 'A1').step(f'$={vt}$', 'A1')
        P.note('Curve minus asymptote is exactly the fraction from part (a). Always check whether an earlier form makes the integral one line.')

    else:
        w, be, h = r.choice([(5, 3, 4), (5, 4, 3), (2, 1, sp.sqrt(3)), (13, 5, 12), (10, 6, 8), (10, 8, 6)])
        w, be = sp.Integer(w), sp.Integer(be)
        x0, K = r.nz(-4, 4), sp.Integer(r.choice([1, 2, 4, 6, 8, 12, 16, 18]))
        D = sp.expand((x-x0)**2 - 2*be*(x-x0) + w*w)
        num = sp.expand(K*(x-x0))
        y1, y2 = -K/(2*(w+be)), K/(2*(w-be))
        need(D.coeff(x, 1) != 0 and D.coeff(x, 0) < 200 and y1.q <= 18 and y2.q <= 9)
        f = num/D
        M = x0 + be
        q.stem = rf'<p>The function $f$ is defined by $f(x)={q.g("f", f, rf"{chr(92)}frac{{{tx(num)}}}{{{tx(D)}}}")}$, where $x\in\mathbb{{R}}$.</p>'
        P = q.part('<p>Explain why the graph of $f$ has no vertical asymptotes.</p>', 2).proof()
        ds = sp.discriminant(D, x)
        P.step(rf'the discriminant of the denominator is ${tx(ds)}$ &nbsp; <b>or</b> &nbsp; ${tx(D)}=\left(x{signed(-M)}\right)^2+{tx(h**2)}$', 'M1', (ds, -4*h**2), (sp.expand((x-M)**2 + h**2), D))
        P.step('this is negative' + (' (or the square plus a positive number is positive)') + ', so the denominator is never zero', 'R1', lambda: ds < 0)
        P = q.part(f'<p>For $y\\neq {S("0")}$, the equation $f(x)=y$ can be written as a quadratic equation in $x$.</p><p>Show that this quadratic equation has real roots if and only if ${q.g("ineq", sp.expand(4*h**2*y**2 - 4*K*be*y - K**2), lin([(4*h**2, "y^2"), (-4*K*be, "y"), (-K**2, "")]))}\\leq {S("0")}$.</p>', 5).proof()
        c0 = D.coeff(x, 0)
        B1 = -(D.coeff(x, 1))
        P.step(rf'$y\left({tx(D)}\right)={tx(num)}$', 'M1')
        inner = lin([(B1, 'y'), (K, '')])
        P.step(rf'$yx^2-\left({inner}\right)x+\left({lin([(c0, "y"), (K*x0, "")])}\right)=0$', 'A1', (sp.expand(y*D - num), sp.expand(y*x**2 - (B1*y+K)*x + c0*y + K*x0)))
        P.step('attempt to use discriminant $\\geq 0$', 'M1').step(rf'$\left({inner}\right)^2-4y\left({lin([(c0, "y"), (K*x0, "")])}\right)\geq 0$', 'A1', (sp.expand((B1*y+K)**2 - 4*y*(c0*y+K*x0)), sp.expand(-(4*h**2*y**2 - 4*K*be*y - K**2))))
        P.step('correct expansion leading to the given result', 'A1').step(f'${lin([(4*h**2, "y^2"), (-4*K*be, "y"), (-K**2, "")])}\\leq 0$', 'AG')
        P.note('A value y is in the range exactly when some real x produces it. So treat y as a constant and ask when the quadratic in x has real roots.')
        P = q.part(f'<p>The value ${S("0")}$ is in the range of $f$, since $f({S(x0)})={S("0")}$.</p><p>Use the result in part (b) to find the range of $f$.</p>', 3).ans('interval', (y1, y2), rf'{tx(y1)}\leq y\leq {tx(y2)}')
        P.step('attempt to solve the quadratic inequality', '(M1)').step(rf'critical values ${tx(y1)}$ and ${tx(y2)}$', 'A1', (4*h**2*y1**2 - 4*K*be*y1 - K**2, 0), (4*h**2*y2**2 - 4*K*be*y2 - K**2, 0)).step(rf'${tx(y1)}\leq y\leq {tx(y2)}$', 'A1')
        x1, x2 = x0-w, x0+w
        P = q.part('<p>Hence find the coordinates of the maximum point and the coordinates of the minimum point of the graph of $f$.</p>', 4)
        P.ans('tuple', (x2, y2), pt(x2, y2), names=('maximum',)).ans('tuple', (x1, y1), pt(x1, y1), names=('minimum',))
        P.step('recognises that the quadratic in $x$ has a repeated root at the end points of the range', '(M1)').step(rf'uses $x=\frac{{{inner}}}{{2y}}$ with $y={tx(y2)}$ or $y={tx(y1)}$', '(M1)', ((B1*y2+K)/(2*y2), x2), ((B1*y1+K)/(2*y1), x1))
        P.step(f'maximum ${pt(x2, y2)}$', 'A1', (f.subs(x, x2), y2)).step(f'minimum ${pt(x1, y1)}$', 'A1', (f.subs(x, x1), y1))
        P.note('At the edge of the range the discriminant is zero, so x = −b/2a. No differentiation is needed.')
        lo, hi = sp.Integer(M), M + h
        val = sp.expand(K/2*ln(2) + K*be*pi/(4*h))
        val = K/2*ln(2) + sp.radsimp(K*be*pi/(4*h))
        P = q.part(f'<p>Find the exact area of the region enclosed by the graph of $f$, the $x$-axis and the lines $x={q.g("lo", lo)}$ and $x={q.g("hi", hi)}$.</p>', 7).ans('value', val)
        kc = lambda c, s: (s if c == 1 else tx(c) + s)
        P.step(rf'attempt to split the numerator: ${tx(num)}={kc(K/2, "")or ""}\left({tx(sp.diff(D, x))}\right)+{tx(K*be)}$' if K != 2 else rf'attempt to split the numerator: ${tx(num)}=\left({tx(sp.diff(D, x))}\right)+{tx(K*be)}$', 'M1', (num, sp.expand(K/2*sp.diff(D, x) + K*be)))
        P.step(rf'$\int\frac{{{tx(sp.expand(K/2*sp.diff(D, x)))}}}{{{tx(D)}}}\,\mathrm{{d}}x={kc(K/2, "")}\ln\left({tx(D)}\right)$', 'A1', (sp.diff(K/2*ln(D), x), sp.expand(K/2*sp.diff(D, x))/D))
        P.step(rf'attempt to complete the square: $\int\frac{{{tx(K*be)}}}{{\left(x{signed(-M)}\right)^2+{tx(h**2)}}}\,\mathrm{{d}}x$', 'M1')
        at = sp.radsimp(K*be/h)
        P.step(rf'$={kc(at, "")}\arctan\left(\frac{{x{signed(-M)}}}{{{tx(h)}}}\right)$', 'A1', (sp.diff(at*sp.atan((x-M)/h), x), K*be/((x-M)**2+h**2)))
        P.step('substitutes both limits into their integrated expression', 'M1').step((lambda d: f'${d}' if K == 2 else rf'${kc(K/2, "")}\left({d}\right)')(rf'\ln {tx(2*h**2)}-\ln {tx(h**2)}') + f'+{kc(at, "")}\\arctan 1$', 'A1', (D.subs(x, hi).expand(), 2*h**2), (D.subs(x, lo), h**2)).step(f'$={tx(val)}$', 'A1')
        P.slip(K/2*ln(2), 'You have only the logarithm part. The constant left in the numerator gives an arctan term as well.')
        P.note('Quadratic denominator that doesn’t factorise: make a multiple of its derivative (gives ln), and what’s left over gives arctan.')
