import mpmath as mp
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from ..fig import Axes

x, n, C_ = sp.symbols('x n C')
R, pi, ln, E = sp.Rational, sp.pi, sp.log, sp.E
LT, GT = '&lt;', '&gt;'
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
ex = lambda t: rf'\mathrm{{e}}^{{{t}}}'
cf = lambda c: '' if c == 1 else '-' if c == -1 else tx(c)
px = lambda p, v='x': '' if p == 0 else v if p == 1 else f'{v}^{{{p}}}'
pt = lambda a, b: rf'\left({a},\,{b}\right)'
series = lambda cs: lin([(c, px(i)) for i, c in enumerate(cs)])


@family('calc.curve_study', 'Curves in depth',
        {'log_quotient': ['SL5.6', 'SL5.7', 'SL5.8', 'SL5.11', 'AHL5.16', 'SL2.9'], 'quadratic_exponential': ['SL5.6', 'SL5.7', 'SL5.8', 'AHL5.16', 'SL2.4'],
         'damped_wave': ['AHL5.16', 'SL5.8', 'SL5.11', 'SL1.8', 'SL3.8']}, (1,), 'B', {'log_quotient': 3, 'quadratic_exponential': 4, 'damped_wave': 5}, points='P')
def curve_study(q, r, route):
    if route == 'log_quotient':
        a, b, m = r.int(1, 6), r.choice([1, 1, 2, 3, 4]), r.int(1, 3)
        h = r.int(1, 3 if m == 1 else 2)
        L = r'\ln x' if b == 1 else rf'\ln\left({b}x\right)'
        LL = ln(b*x)
        f = a*LL/x**m
        q.stem = rf'<p>The function $f$ is defined by $f(x)={q.g("f", f, fr(cf(a) + L, px(m)))}$, where $x\in\mathbb{{R}},\;x>{S("0")}$.</p>'
        f1 = a*(1 - m*LL)/x**(m+1)
        br = rf'1-{cf(m)}{L}'
        f1t = fr(br if a == 1 else rf'{a}\left({br}\right)', px(m+1))
        A = q.part(rf"<p>Show that $f'(x)={q.g('f1', f1, f1t)}$.</p>", 3).proof()
        A.step('attempt to use the quotient rule or the product rule', 'M1')
        A.step(rf"$f'(x)=\frac{{{px(m)}\times\frac{{{a}}}{{x}}-{cf(a*m)}{px(m-1)}{L}}}{{{px(2*m)}}}$", 'A1', (sp.diff(f, x), (a*x**m/x - a*m*x**(m-1)*LL)/x**(2*m)))
        A.step(rf"$=\frac{{{cf(a) if m > 1 or a > 1 else ''}{px(m-1)}\left({br}\right)}}{{{px(2*m)}}}$", 'A1').step(f"$f'(x)={f1t}$", 'AG')
        A.note('The derivative of ln(bx) is 1/x for every b. Take the common factor out of the numerator before you cancel.')
        X, Y = sp.exp(R(1, m))/b, R(a*b**m, m)/E
        Xt = (ex(fr(1, m)) if m > 1 else r'\mathrm{e}')
        Xt = Xt if b == 1 else fr(Xt, b)
        num_, den_ = R(a*b**m, m).p, R(a*b**m, m).q
        Yt = fr(num_, (den_ if den_ > 1 else '') and f'{den_}' + r'\mathrm{e}' or r'\mathrm{e}')
        B = q.part('<p>The graph of $f$ has a maximum point $P$. Find the coordinates of $P$.</p>', 3).ans('tuple', (X, Y), pt(Xt, Yt))
        B.step(f"sets $f'(x)=0$: ${br}=0$", 'M1').step(f'$x={Xt}$', 'A1', (f1.subs(x, X), 0)).step(f'$y={Yt}$, so $P{pt(Xt, Yt)}$', 'A1', (f.subs(x, X), Y))
        B.slip((X, sp.Integer(0)), 'Put the x-coordinate into f, not into f′.').note('A fraction is zero when its numerator is zero. Then use the original function for the y-coordinate.')
        c0, c1 = 2*m+1, m*(m+1)
        f2 = a*(c1*LL - c0)/x**(m+2)
        b2 = rf'{c1}{L}-{c0}'
        f2t = fr(b2 if a == 1 else rf'{a}\left({b2}\right)', px(m+2))
        D = q.part(rf"<p>Show that $f''(x)={q.g('f2', f2, f2t)}$.</p>", 3).proof()
        D.step("attempt to differentiate $f'(x)$", 'M1')
        D.step(rf"$f''(x)=\frac{{{px(m+1)}\left(-\frac{{{a*m}}}{{x}}\right)-{m+1 if a == 1 else a*(m+1)}{px(m)}\left({br}\right)}}{{{px(2*m+2)}}}$", 'A1', (sp.diff(f1, x), (-a*m*x**m - a*(m+1)*x**m*(1-m*LL))/x**(2*m+2)))
        D.step(rf"$=\frac{{{cf(a)}\left(-{m}-{m+1}+{c1}{L}\right)}}{{{px(m+2)}}}$", 'A1', (f2, a*(-m-(m+1)+c1*LL)/x**(m+2))).step(f"$f''(x)={f2t}$", 'AG')
        D.note('Use the result printed in part (a), even if you could not prove it.')
        w = R(c0, c1)
        Wt = ex(fr(w.p, w.q)) if b == 1 else fr(ex(fr(w.p, w.q)), b)
        G = q.part('<p>The graph of $f$ has exactly one point of inflexion. Find its $x$-coordinate.</p>', 2).ans('value', sp.exp(w)/b, f'x={Wt}')
        G.step(f"attempt to solve $f''(x)=0$: ${L}={tx(w)}$", '(M1)', (f2.subs(x, sp.exp(w)/b), 0)).step(f'$x={Wt}$', 'A1').slip(X, 'That is the maximum point. A point of inflexion needs f″(x) = 0.').note('At a point of inflexion f″(x) = 0 and changes sign.')
        H = q.part('<p>Sketch the graph of $y=f(x)$, clearly showing the $x$-intercept, the point $P$ and any asymptotes.</p>', 3).proof()
        y1, X1 = float(Y), float(X)
        ax = Axes(-.25*X1, 5*X1, -1.1*y1, 1.35*y1, 340, 230).plot(sp.lambdify(x, f), 1e-3*X1, 5*X1).dot(X1, y1, 'P', 0, -8, 'middle', False)
        ax.dot(1/b, 0, '1' if b == 1 else f'1/{b}', 5, 17)
        H.step('{FIG}').figure = ax.svg()
        zt = '1' if b == 1 else fr(1, b)
        H.step(f'crosses the $x$-axis once, at $x={zt}$, with $f(x)\\to-\\infty$ as $x\\to 0$', 'A1', (f.subs(x, R(1, b)), 0)).step(f'rises to a single maximum at $P$ and then falls', 'A1').step('approaches the $x$-axis from above as $x$ increases; asymptotes $x=0$ and $y=0$ indicated', 'A1')
        H.note('ln x grows more slowly than any power of x, so the curve falls towards the x-axis but never meets it again.')
        up = sp.exp(h)/b
        upt = (ex(h) if h > 1 else r'\mathrm{e}')
        upt = upt if b == 1 else fr(upt, b)
        K = q.part(rf'<p>Find the exact area of the region enclosed by the graph of $f$, the $x$-axis and the line $x={q.g("u", up, upt)}$.</p>', 5)
        if m == 1:
            v = R(a*h*h, 2)
            K.ans('value', v).step(f'attempt to integrate, using the substitution $u={L}$ or by inspection', 'M1').step(rf'$\int {cf(a)}u\,\mathrm{{d}}u$', 'A1').step(rf'$={fr(a, 2) if a % 2 else cf(R(a, 2))}u^2$', 'A1', (R(a, 2), R(a, 2)))
            K.step(f'uses the limits $u=0$ and $u={h}$', 'M1').step(f'area $={tx(v)}$', 'A1', (R(a, 2)*h**2, v)).slip(2*v, 'Remember to divide by 2 when you integrate u.').note('ln(bx) with 1/x next to it is a signal for the substitution u = ln(bx).')
        else:
            j = m-1
            c = R(a*b**j, j*j)
            v = c - c*(1 + j*h)*sp.exp(-j*h)
            vt = lin([(c, ''), (-c*(1+j*h), ex(-j*h))])
            K.ans('value', v, vt).step(f'attempt to integrate by parts with $u={L}$', 'M1')
            low = f'{j if j > 1 else ""}{px(j)}'
            anti = -a*LL/(j*x**j) - R(a, j*j)/x**j
            K.step(rf'$\int f(x)\,\mathrm{{d}}x=-\frac{{{cf(a)}{L}}}{{{low}}}+\int\frac{{{a}}}{{{j if j > 1 else ""}{px(m)}}}\,\mathrm{{d}}x$', 'A1', (sp.diff(-a*LL/(j*x**j), x) + R(a, j)/x**m, f))
            K.step(rf'$=-\frac{{{cf(a)}{L}}}{{{low}}}-\frac{{{a}}}{{{j*j if j > 1 else ""}{px(j)}}}$', 'A1', (sp.diff(anti, x), f)).step(f'attempt to use the limits ${zt}$ and ${upt}$', 'M1').step(f'area $={vt}$', 'A1', (anti.subs(x, up) - anti.subs(x, R(1, b)), v))
            K.slip(-v, 'Check the order of the limits. The region is above the x-axis, so its area is positive.').note('With a logarithm times a power, integrate the power and differentiate the logarithm.')
    elif route == 'quadratic_exponential':
        k, w, a = r.choice([1, -1, 2, -2, R(1, 2), -R(1, 2)]), r.nz(-3, 4), r.int(1, 3)
        need((k*w).is_integer if isinstance(k, sp.Rational) else True)
        k = sp.sympify(k)
        need(abs(k*w) <= 6)
        f = a*(x-w)**2*sp.exp(k*x)
        kx = lin([(k, 'x')])
        B0 = rf'\left(x{signed(-w)}\right)'
        q.stem = rf'<p>Consider the function $f(x)={q.g("f", f, cf(a) + B0 + "^2" + ex(kx))}$, where $x\in\mathbb{{R}}$.</p>'
        inner = lin([(k, 'x'), (2-k*w, '')])
        f1 = a*(x-w)*(k*x - k*w + 2)*sp.exp(k*x)
        gk = sp.gcd(k, 2 - k*w)
        br2 = rf'\left({lin([(k/gk, "x"), ((2-k*w)/gk, "")])}\right)'
        f1t = (cf(a*gk) + B0 + br2 if 2-k*w != 0 else cf(a*k) + 'x' + B0) + ex(kx)
        A = q.part("<p>Find $f'(x)$, giving your answer in a fully factorized form.</p>", 3).ans('expr', f1, f1t)
        A.step('attempt to use the product rule', 'M1').step(rf"$f'(x)={cf(2*a)}{B0}{ex(kx)}{'+' if k > 0 else ''}{cf(a*k)}{B0}^2{ex(kx)}$", 'A1', (sp.diff(f, x), 2*a*(x-w)*sp.exp(k*x) + a*k*(x-w)**2*sp.exp(k*x))).step(f"$f'(x)={f1t}$", 'A1', (sp.diff(f, x), f1))
        A.slip(2*a*k*(x-w)*sp.exp(k*x), 'You multiplied the two derivatives. A product needs u′v + uv′.').note('Take out the common factors (x − w) and the exponential. Factorized form makes the next part quick.')
        X = w - 2/k
        M = 4*a/k**2
        p = k*w - 2
        Mt = tx(M) if p == 0 else (cf(M) + (r'\mathrm{e}' if p == 1 else ex(p)))
        MV = M*sp.exp(p)
        B = q.part('<p>Find the coordinates of the local maximum point and the coordinates of the local minimum point on the graph of $f$.</p>', 4)
        B.ans('tuple', (X, MV), pt(tx(X), Mt), names=('maximum',)).ans('tuple', (sp.Integer(w), sp.Integer(0)), pt(w, 0), names=('minimum',))
        B.step("sets $f'(x)=0$", 'M1').step(f'$x={tx(X)},\\;x={w}$', 'A1', (f1.subs(x, X), 0), (f1.subs(x, w), 0)).step(f'local maximum ${pt(tx(X), Mt)}$', 'A1', (f.subs(x, X), MV)).step(f'local minimum ${pt(w, 0)}$', 'A1', (f.subs(x, w), 0))
        B.note('f(x) is a square times a positive number, so it is never negative. A zero of f must therefore be a minimum.')
        w1, w2 = X - sp.sqrt(2)/abs(k), X + sp.sqrt(2)/abs(k)
        rt = tx(sp.sqrt(2)/abs(k))
        Dq = sp.expand(k**2*(x-w)**2 + 4*k*(x-w) + 2)
        G = q.part('<p>Find the exact $x$-coordinates of the points of inflexion on the graph of $f$.</p>', 4).ans('set', [w1, w2], rf'x={tx(X) if X != 0 else ""}\pm {rt}')
        G.step("attempt to find $f''(x)$", 'M1').step(rf"$f''(x)={cf(a)}\left({tx(Dq)}\right){ex(kx)}$", 'A1', (sp.diff(f, x, 2), a*Dq*sp.exp(k*x))).step(f"attempt to solve $f''(x)=0$: ${tx(Dq)}=0$", 'M1', (Dq.subs(x, w1), 0)).step(rf'$x={tx(X) if X != 0 else ""}\pm {rt}$', 'A1')
        G.note('The exponential factor is never zero, so solve the quadratic that multiplies it. “Exact” means surds.')
        H = q.part('<p>Sketch the graph of $f$, indicating the local maximum, the local minimum and the asymptote.</p>', 3).proof()
        lo, hi = sorted((float(X), float(w)))
        d = 2/abs(float(k))
        lo, hi = (lo - .55*d, hi + 2.6*d) if k < 0 else (lo - 2.6*d, hi + .55*d)
        lo, hi = min(lo, -.15*d), max(hi, .15*d)
        m0 = float(MV)
        ax = Axes(lo, hi, -.22*m0, 1.75*m0, 340, 230).plot(sp.lambdify(x, f)).dot(float(X), m0, 'max', 0, -9, 'middle').dot(w, 0, 'min', 4, 16)
        H.step('{FIG}').figure = ax.svg()
        H.step(f'one local maximum and one local minimum in the correct positions, with the minimum on the $x$-axis at $x={w}$', 'A1').step(f'the curve does not go below the $x$-axis and increases without bound as $x\\to{"-" if k < 0 else ""}\\infty$', 'A1').step(f'asymptote $y=0$ approached as $x\\to{"" if k < 0 else "-"}\\infty$', 'A1')
        H.note('Decide which end the exponential kills. On that side the curve flattens towards the x-axis; on the other side it shoots up.')
        P = q.part('<p>Write down the set of values of $c$ for which the equation $f(x)=c$ has exactly three real solutions.</p>', 2).ans('interval', (sp.Integer(0), MV), rf'0{LT}c{LT}{Mt}')
        P.step(rf'$0{LT}c{LT}{Mt}$', 'A1A1').step('<i>Award <b>A1</b> for correct end points and <b>A1</b> for strict inequalities.</i>').note('Slide a horizontal line up your sketch and count the crossings. On the boundaries there are only two or one.')
        g1 = [a/k, -2*a/k**2, 2*a/k**3]
        G0 = lambda t: sum(c*(t-w)**(2-i) for i, c in enumerate(g1))
        s = 1 if w > 0 else -1
        c1, c0 = s*G0(sp.Integer(w)), -s*G0(sp.Integer(0))
        v = c1*sp.exp(k*w) + c0
        vt = lin([(c1, r'\mathrm{e}' if k*w == 1 else ex(k*w)), (c0, '')] if c1 > 0 else [(c0, ''), (c1, r'\mathrm{e}' if k*w == 1 else ex(k*w))])
        K = q.part('<p>Find the exact area of the region enclosed by the graph of $f$ and the two coordinate axes.</p>', 5).ans('value', v, vt)
        lims = (0, w) if w > 0 else (w, 0)
        first = rf'{cf(a/k)}{B0}^2{ex(kx)}{signed(-2*a/k) if abs(2*a/k) != 1 else "-" if k > 0 else "+"}\int{B0}{ex(kx)}\,\mathrm{{d}}x'
        full = rf'\left({cf(g1[0])}{B0}^2{"+" if g1[1] > 0 else ""}{cf(g1[1])}{B0}{signed(g1[2])}\right){ex(kx)}'
        K.step(rf'recognises that the area is $\int_{{{lims[0]}}}^{{{lims[1]}}}f(x)\,\mathrm{{d}}x$ and attempts to integrate by parts', 'M1').step(f'${first}$', 'A1', (sp.diff(a/k*(x-w)**2*sp.exp(k*x), x) - 2*a/k*(x-w)*sp.exp(k*x), f))
        K.step('attempt to integrate by parts a second time', 'M1').step(f'${full}$', 'A1', (sp.diff(G0(x)*sp.exp(k*x), x), f)).step(f'area $={vt}$', 'A1', (sp.integrate(sp.expand((x-w)**2)*a*sp.exp(k*x), (x, lims[0], lims[1])), v))
        K.slip(-v, 'The limits are the wrong way round. The curve is above the x-axis, so the area is positive.').note('Integrate the exponential and differentiate the bracket. Each use of parts lowers the power by one, so do it twice.')
    else:
        (m, rho), a = r.choice([(1, 1), (2, 1), (3, 1), (4, 1), (3, 1/sp.sqrt(3)), (3, 1/sp.sqrt(3)), (6, 1/sp.sqrt(3))]), r.int(1, 8)
        k = sp.nsimplify(m*rho)
        D = sp.nsimplify(k**2 + m**2)
        f = a*sp.exp(-k*x)*sp.sin(m*x)
        mx, kx = lin([(m, 'x')]), lin([(k, 'x')])
        ek = ex('-' + kx)
        an = lambda c: rf'{"" if c == 1 else tx(c)}'
        T = pi/m
        q.stem = rf'<p>The function $f$ is defined by $f(x)={q.g("f", f, cf(a) + ek + chr(92) + "sin " + mx)}$ for $x\geq {S("0")}$. Part of the graph of $f$ is shown below.</p>{{FIG}}'
        F = sp.lambdify(x, f)
        F2 = lambda u: F(u) if u < float(T) else F(u)
        T0 = float(T)
        sc = float(sp.exp(-k*T))
        mxv = max(F(T0*i/60) for i in range(61))
        ax = Axes(0, 2.35*T0, -max(.16, 1.25*sc)*mxv, 1.15*mxv, 340, 220).shade(F, 0, T0).plot(F)
        ax.xtick(T0, 'π' if m == 1 else f'π/{m}', -14).xtick(2*T0, '2π' if m == 1 else 'π' if m == 2 else f'2π/{m}', 12)
        q.figure = ax.svg()
        f1 = a*sp.exp(-k*x)*(m*sp.cos(m*x) - k*sp.sin(m*x))
        f1t = rf'{cf(a)}{ek}\left({an(m)}\cos {mx}-{an(k)}\sin {mx}\right)'
        A = q.part("<p>Find $f'(x)$.</p>", 3).ans('expr', f1, f1t).step('attempt to use the product rule', 'M1')
        A.step(rf"$f'(x)={cf(a*m)}{ek}\cos {mx}-{cf(a*k)}{ek}\sin {mx}$", 'A1A1', (sp.diff(f, x), f1)).step(f'<i>Accept the factorized form ${f1t}$.</i>')
        A.slip(-a*k*m*sp.exp(-k*x)*sp.cos(m*x), 'You multiplied the two derivatives. A product needs u′v + uv′.').note('Product rule, with the chain rule in each factor: the constants k and m come out in front.')
        th = {1: pi/4, sp.sqrt(3): pi/6, 1/sp.sqrt(3): pi/3}[rho]
        xs = th/m
        B = q.part("<p>Find the smallest positive value of $x$ for which $f'(x)=" + S('0') + '$.</p>', 3).ans('value', xs, f'x={tx(xs)}')
        B.step(rf'${an(m)}\cos {mx}={an(k)}\sin {mx}$', 'M1').step(rf'$\tan {mx}={tx(1/rho)}$', 'A1', (sp.tan(th), 1/rho)).step(f'$x={tx(xs)}$', 'A1', (f1.subs(x, xs), 0))
        if m > 1:
            B.slip(th, f'That is the value of {m}x. Divide by {m} to find x.')
        B.note('An exponential is never zero, so divide it out. Then divide by the cosine to get a single tangent.')
        anti = -sp.exp(-k*x)*(k*sp.sin(m*x) + m*sp.cos(m*x))/D
        cg = sp.igcd(m, sp.Mul(*[c for c in sp.Mul.make_args(sp.radsimp(k)) if c.is_Integer]))
        k0, m0 = sp.radsimp(k/cg), sp.Integer(m)/cg
        at = rf'-\frac{{{ek}\left({an(k0)}\sin {mx}+{an(m0)}\cos {mx}\right)}}{{{tx(sp.nsimplify(D/cg))}}}'
        G = q.part(rf'<p>Use integration by parts to show that $\displaystyle\int {ek}\sin {mx}\,\mathrm{{d}}x={q.g("G", anti, at)}+C$.</p>'.replace(ek + r'\sin ' + mx, q.g('h', sp.exp(-k*x)*sp.sin(m*x), ek + r'\sin ' + mx)), 5).proof()
        ik, mk, m2 = 1/k, sp.nsimplify(m/k), sp.nsimplify(m**2/k**2)
        ff = lambda c: cf(sp.radsimp(c))
        G.step(rf'let $I=\int{ek}\sin {mx}\,\mathrm{{d}}x$; attempt to integrate by parts', 'M1')
        G.step(rf'$I=-{ff(ik)}{ek}\sin {mx}+{ff(mk)}\int{ek}\cos {mx}\,\mathrm{{d}}x$', 'A1', (sp.diff(-ik*sp.exp(-k*x)*sp.sin(m*x), x) + mk*sp.exp(-k*x)*sp.cos(m*x), sp.exp(-k*x)*sp.sin(m*x)))
        G.step('attempt to integrate by parts a second time', 'M1')
        G.step(rf'$I=-{ff(ik)}{ek}\sin {mx}-{ff(m/k**2)}{ek}\cos {mx}-{ff(m2)}I$', 'A1', (sp.diff(-ik*sp.exp(-k*x)*sp.sin(m*x) - m/k**2*sp.exp(-k*x)*sp.cos(m*x), x), (1 + m2)*sp.exp(-k*x)*sp.sin(m*x)))
        G.step(rf'multiplies by ${tx(k**2)}$ and collects the terms in $I$: ${tx(D)}I=-{ek}\left({an(k)}\sin {mx}+{an(m)}\cos {mx}\right)$', 'A1', (sp.diff(D*anti, x), D*sp.exp(-k*x)*sp.sin(m*x))).step(f'$I={at}+C$', 'AG')
        G.note('After two rounds of parts the original integral comes back. Call it I, collect both copies on one side and divide.')
        rt = sp.exp(-k*T)
        rtt = ex('-' + tx(sp.radsimp(k*pi/m)))
        co = sp.nsimplify(a*m/D)
        A1 = co*(1 + rt)
        a1t = (rf'{cf(co)}\left(1+{rtt}\right)' if co != 1 else rf'1+{rtt}')
        J = q.part(rf'<p>For $n\in\mathbb{{Z}}^+$, let $A_n$ be the area of the region enclosed by the graph of $f$ and the $x$-axis between $x={fr("(n-" + S("1") + ")" + chr(92) + "pi", S(m)) if m > 1 else "(n-" + S("1") + ")" + chr(92) + "pi"}$ and $x={fr("n" + chr(92) + "pi", S(m)) if m > 1 else "n" + chr(92) + "pi"}$. The first of these regions is shaded in the diagram.</p><p>Find the exact value of $A_{S("1")}$.</p>', 3).ans('value', A1, a1t)
        J.step(rf'attempt to use the result of part (c) with limits $0$ and ${tx(T)}$', 'M1').step(rf'${cf(a)}\left[{at}\right]_0^{{{tx(T)}}}$', 'A1').step(f'$A_1={a1t}$', 'A1', (a*(anti.subs(x, T) - anti.subs(x, 0)), A1))
        J.slip(co*(1 - rt), 'cos π = −1. Check the sign when you put in the upper limit.').note('At both limits the sine is zero, so only the cosine terms are left. Their signs are opposite.')
        K = q.part(rf'<p>Show that $A_{{n+{S("1")}}}={q.g("rt", rt, rtt)}A_n$.</p>', 3).proof()
        K.step(rf'attempt to use the substitution $x=u+{tx(T)}$ in the integral for $A_{{n+1}}$', 'M1').step(rf'$f\left(u+{tx(T)}\right)={rtt}\times{cf(a) or ""}{ex("-" + lin([(k, "u")]))}\sin\left({lin([(m, "u")])}+\pi\right)=-{rtt}f(u)$', 'A1', (f.subs(x, x + T), -rt*f))
        K.step('the change of sign only moves the region to the other side of the $x$-axis, so the area is multiplied by the same constant', 'R1').step(f'$A_{{n+1}}={rtt}A_n$', 'AG')
        K.alt('using the limits').step(rf'attempt to use the result of part (c) with limits ${tx(n*T)}$ and ${fr("(n+1)" + chr(92) + "pi", m) if m > 1 else "(n+1)" + chr(92) + "pi"}$', 'M1').step(rf'$A_{{n}}={a1t if co == 1 else cf(co) + chr(92) + "left(1+" + rtt + chr(92) + "right)"}{ex("-" + (tx(sp.radsimp(k/m)) if k != m else "") + "(n-1)" + chr(92) + "pi")}$'.replace(a1t, rf'\left(1+{rtt}\right)') if co == 1 else rf'$A_{{n}}={a1t}{ex("-" + (tx(sp.radsimp(k/m)) if k != m else "") + "(n-1)" + chr(92) + "pi")}$', 'A1')
        K.step(f'replacing $n$ by $n+1$ multiplies this by ${rtt}$', 'R1').step(f'$A_{{n+1}}={rtt}A_n$', 'AG')
        K.note('The graph repeats itself, scaled down and turned over. Replace x by x plus half a period and see what factor appears.')
        tot = A1/(1 - rt)
        tt = fr(f'{tx(co.p)}\\left(1+{rtt}\\right)' if co.is_Rational and co.p != 1 else f'1+{rtt}', f'{co.q}\\left(1-{rtt}\\right)' if co.is_Rational and co.q != 1 else f'1-{rtt}')
        need(co.is_Rational)
        N_ = q.part('<p>Hence find the exact total area of all the regions enclosed by the graph of $f$ and the $x$-axis for $x\\geq ' + S('0') + '$.</p>', 2).ans('value', tot, tt)
        N_.step(rf'recognises an infinite geometric series with common ratio ${rtt}$', '(M1)').step(f'total area $={tt}$', 'A1', (A1/(1-rt), tot))
        N_.slip(co, 'That is the integral of f, which subtracts the regions below the x-axis. The total area adds them.').note('Part (e) says the areas form a geometric sequence. Use u₁/(1 − r).')


@family('calc.reduction', 'Reduction formulae',
        {'logarithm': ['AHL5.16', 'AHL5.17', 'SL5.11', 'AHL2.15'], 'tangent': ['AHL5.16', 'AHL5.17', 'SL3.6', 'AHL3.9'], 'exponential': ['AHL5.16', 'AHL1.15', 'AHL5.19']},
        (1,), 'B', {'logarithm': 4, 'tangent': 4, 'exponential': 5}, points='')
def reduction(q, r, route):
    I = lambda j: f'I_{{{j}}}' if len(str(j)) > 1 else f'I_{j}'
    zp = r'\mathbb{N}'
    if route == 'logarithm':
        p, c = r.int(0, 5), r.int(1, 4)
        k = p+1
        ek = r'\mathrm{e}' if k == 1 else ex(k)
        over = lambda t, d: t if d == 1 else fr(t, d)
        body = f'{px(p)}{chr(92)}left({chr(92)}ln x{chr(92)}right)^n'
        q.stem = rf'<p>Let $I_n=\displaystyle\int_{{{S("1")}}}^{{\mathrm{{e}}}} {q.g("w", x**p, px(p) or "1")+chr(92)+"left("+chr(92)+"ln x"+chr(92)+"right)^n" if p else chr(92)+"left("+chr(92)+"ln x"+chr(92)+"right)^n"}\,\mathrm{{d}}x$, where $n\in{zp}$.</p>'
        I0 = (sp.exp(k) - 1)/k
        i0t = over(f'{ek}-1', k)
        A = q.part(f'<p>Find the value of $I_{S("0")}$.</p>', 2).ans('value', I0, i0t).step(rf'$I_0=\int_1^{{\mathrm{{e}}}}{px(p) or "1"}\,\mathrm{{d}}x=\left[{over(px(k), k)}\right]_1^{{\mathrm{{e}}}}$', '(M1)', (sp.diff(x**k/k, x), x**p)).step(f'$={i0t}$', 'A1')
        A.note('Put n = 0. Anything to the power 0 is 1, so only the power of x is left.')
        nk = 'n' if k == 1 else rf'\frac{{n}}{{{k}}}'
        rhs = rf'{over(ek, k)}-{nk}I_{{n-{S("1")}}}'
        B = q.part(rf'<p>Show that $I_n={q.g("bd", sp.exp(k)/k, over(ek, k))}-{q.g("nk", n/k, nk)}I_{{n-{S("1")}}}$ for $n\geq {S("1")}$.</p>', 4).proof()
        B.step(rf'attempt to integrate by parts with $u=\left(\ln x\right)^n$ and $\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}={px(p) or "1"}$', 'M1')
        B.step(rf'$I_n=\left[{over(px(k), k)}\left(\ln x\right)^n\right]_1^{{\mathrm{{e}}}}-\int_1^{{\mathrm{{e}}}}{over(px(k), k)}\times\frac{{n\left(\ln x\right)^{{n-1}}}}{{x}}\,\mathrm{{d}}x$', 'A1A1', (sp.diff(x**k/k*ln(x)**3, x) - x**k/k*3*ln(x)**2/x, x**p*ln(x)**3))
        B.step(rf'uses $\ln\mathrm{{e}}=1$ and $\ln 1=0$: the bracket is ${over(ek, k)}$', 'A1').step(rf'$I_n={over(ek, k)}-{nk}I_{{n-1}}$', 'AG')
        B.note('Always differentiate the power of the logarithm. That lowers n by one, which is what a reduction formula needs.')
        I1, I2 = sp.expand(sp.exp(k)/k - I0/k), 0
        I2 = sp.expand(sp.exp(k)/k - 2*I1/k)
        cs = lambda e: (e.coeff(sp.exp(k)), e.subs(sp.exp(k), 0))
        def ett(e):
            u, v = cs(e)
            d = sp.ilcm(u.q, v.q)
            return over(lin([(u*d, ek), (v*d, '')]) if u != 0 else tx(v*d), d)
        G = q.part(f'<p>Hence find the exact value of $I_{S("2")}$.</p>', 4).ans('value', I2, ett(I2))
        G.step('attempt to use the result of part (b) with $n=1$', 'M1').step(f'$I_1={ett(I1)}$', 'A1', (I1, sp.exp(k)/k - I0/k)).step(rf'$I_2={over(ek, k)}-{over("2", k)}I_1$', '(M1)').step(f'$I_2={ett(I2)}$', 'A1')
        G.slip(sp.expand(sp.exp(k)/k - I1/k), 'The factor is n/k, so use n = 2 in the second step.').note('Climb from I₀ to I₁ to I₂. Write each value down before you use it.')
        yt = f'{cf(c)}{px(p//2) if p % 2 == 0 else (px((p-1)//2) + chr(92) + "sqrt{x}")}\\ln x'
        V = sp.expand(c*c*I2)
        vt = rf'{"" if c == 1 else c*c}\pi I_2'
        u, v_ = cs(V)
        d = sp.ilcm(u.q, v_.q)
        inn = lin([(u*d, ek), (v_*d, '')])
        g0 = sp.igcd(u*d, v_*d)
        inn = lin([(u*d/g0, ek), (v_*d/g0, '')])
        Vt = over(rf'{"" if g0 == 1 else g0}\pi\left({inn}\right)', d)
        D = q.part(rf'<p>The region $R$ is enclosed by the curve $y={q.g("y", c*x**R(p, 2)*ln(x), yt)}$, for $x\geq {S("1")}$, the $x$-axis and the line $x=\mathrm{{e}}$. Find the volume of the solid formed when $R$ is rotated through $2\pi$ radians about the $x$-axis.</p>'.replace('$2', '$' + S('2')), 3).ans('value', sp.pi*V, Vt)
        D.step(rf'attempt to use $V=\pi\int y^2\,\mathrm{{d}}x$', '(M1)').step(f'$V={vt}$', 'A1', ((c*x**R(p, 2)*ln(x))**2, c*c*x**p*ln(x)**2)).step(f'$V={Vt}$', 'A1')
        D.slip(V, 'The factor π is missing.').note('Square the whole expression, including the constant. The integrand should then match one of the integrals above.')
        H = q.part(rf'<p>Explain why $I_{{n+{S("1")}}}<I_n$ for all $n\in{zp}$.</p>', 2).proof().step(rf'for $1{LT}x{LT}\mathrm{{e}}$, $0{LT}\ln x{LT}1$', 'R1').step(rf'so $\left(\ln x\right)^{{n+1}}{LT}\left(\ln x\right)^n$ on this interval, and integrating a smaller positive function gives a smaller value', 'R1').step(f'$I_{{n+1}}{LT}I_n$', 'AG')
        H.note('Compare the two functions inside the integrals, on the interval of integration. Say which is smaller and why.')
        ub, lb = sp.exp(k)/(n+k), sp.exp(k)/(n+k+1)
        K = q.part(rf'<p>Hence show that $\displaystyle{q.g("lb", lb, fr(ek, f"n+{k+1}"))}<I_n<{q.g("ub", ub, fr(ek, f"n+{k}"))}$ for $n\geq {S("1")}$.</p>', 5).proof()
        K.step(rf'uses $I_n{LT}I_{{n-1}}$ in the result of part (b)', 'M1').step(rf'${"" if k == 1 else k}I_n={ek}-nI_{{n-1}}{LT}{ek}-nI_n$', 'A1').step(rf'$\left(n+{k}\right)I_n{LT}{ek}$, which gives the right-hand inequality', 'A1')
        K.step(rf'uses part (b) with $n$ replaced by $n+1$: ${ek}-(n+1)I_n={"" if k == 1 else k}I_{{n+1}}{LT}{"" if k == 1 else k}I_n$', 'M1').step(rf'${ek}{LT}\left(n+{k+1}\right)I_n$, which gives the left-hand inequality', 'A1').step(rf'${fr(ek, f"n+{k+1}")}{LT}I_n{LT}{fr(ek, f"n+{k}")}$', 'AG')
        K.note('Use the reduction formula twice, once with n and once with n + 1, and replace one integral by a larger or smaller one each time.')
    elif route == 'tangent':
        k, M, j, c = r.int(1, 4), r.choice([3, 4, 5, 6]), r.int(1, 3), r.int(1, 3)
        need(M != 2*j)
        kx = lin([(k, 'x')])
        up = pi/(4*k)
        T = rf'\tan^n{"" if k == 1 else chr(92) + "left("}{" x" if k == 1 else kx + chr(92) + "right)"}'
        tn = lambda e, f='tan': rf'\{f}{"" if e == 1 else "^{" + str(e) + "}"} {kx}'
        q.stem = rf'<p>Let $I_n=\displaystyle\int_{S("0")}^{{{q.g("up", up)}}}\tan^n{q.g("kx", k*x, kx) if k == 1 else "(" + q.g("kx", k*x, kx) + ")"}\,\mathrm{{d}}x$, where $n\in{zp}$.</p>'.replace(r'\tan^n⟦', r'\tan^n ⟦')
        I0, I1 = up, ln(2)/(2*k)
        oneover = lambda d: fr(1, d)
        A = q.part(f'<p>Find the exact value of $I_{S("1")}$.</p>', 3).ans('value', I1, rf'{fr(1, 2*k)}\ln 2')
        A.step(rf'$\int\tan {kx}\,\mathrm{{d}}x=\int\frac{{\sin {kx}}}{{\cos {kx}}}\,\mathrm{{d}}x$', '(M1)').step(rf'$=-{cf(R(1, k))}\ln\left|\cos {kx}\right|$', 'A1', (sp.diff(-ln(sp.cos(k*x))/k, x), sp.tan(k*x))).step(rf'$I_1=-{cf(R(1, k))}\ln\frac{{1}}{{\sqrt{{2}}}}={fr(1, 2*k)}\ln 2$', 'A1', (-ln(1/sp.sqrt(2))/k, I1))
        A.slip(-I1, 'The derivative of cos is −sin, so there is a minus sign. A positive function has a positive integral.').note('Write tan as sin over cos. The top is almost the derivative of the bottom, so the integral is a logarithm.')
        rr = 1/(k*(n-1))
        den = lambda s: ('' if k == 1 else str(k)) + (rf'\left(n{s}\right)' if k > 1 else f'n{s}')
        B = q.part(rf'<p>Show that $I_n+I_{{n-{S("2")}}}={q.g("rr", rr, fr(1, den("-1")))}$ for $n\geq {S("2")}$.</p>', 4).proof()
        B.step(rf'$I_n+I_{{n-2}}=\int_0^{{{tx(up)}}}\tan^{{n-2}}({kx})\left(\tan^2({kx})+1\right)\mathrm{{d}}x$', 'M1').step(rf'$=\int_0^{{{tx(up)}}}\tan^{{n-2}}({kx})\sec^2({kx})\,\mathrm{{d}}x$', 'A1', (sp.tan(k*x)**2 + 1, sp.sec(k*x)**2))
        B.step(rf'$=\left[\frac{{\tan^{{n-1}}({kx})}}{{{den("-1")}}}\right]_0^{{{tx(up)}}}$', 'A1', (sp.diff(sp.tan(k*x)**4/(4*k), x), sp.tan(k*x)**3*sp.sec(k*x)**2)).step(rf'uses $\tan\frac{{\pi}}{{4}}=1$ and $\tan 0=0$', 'A1', (sp.tan(k*up), 1)).step(rf'$I_n+I_{{n-2}}={fr(1, den("-1"))}$', 'AG')
        B.note('Take out the lower power of tan. Then tan² + 1 = sec², which is the derivative you need for the substitution.')
        def val(m):
            s = I0 if m % 2 == 0 else I1
            rows = []
            for i in range(2 if m % 2 == 0 else 3, m+1, 2):
                s = R(1, k*(i-1)) - s
                rows.append((i, s))
            return s, rows
        def vtx(e):
            sy = ln(2) if e.has(ln) else pi
            a1 = sp.expand(e).coeff(sy)
            a0 = sp.expand(e).subs(sy, 0)
            s1 = lambda c_: (lambda f_: (rf'\frac{{{"" if f_.p == 1 else f_.p}\pi}}{{{f_.q}}}' if f_.q > 1 else cf(f_) + r'\pi') if sy == pi else cf(f_) + r'\ln 2')(abs(c_))
            if a0 == 0:
                return ('-' if a1 < 0 else '') + s1(a1)
            return (tx(a0) + ('-' if a1 < 0 else '+') + s1(a1)) if a0 > 0 else s1(a1) + tx(a0)
        v, rows = val(M)
        G = q.part(f'<p>Hence find the exact value of ${"I_" + S(M)}$.</p>', 3 if len(rows) == 1 else 4).ans('value', sp.expand(v), vtx(v))
        G.step('attempt to use the result of part (b) more than once' if len(rows) > 1 else 'attempt to use the result of part (b)', 'M1')
        if M % 2 == 0:
            G.step(f'$I_0={tx(I0)}$', 'A1')
        if len(rows) == 1:
            G.step(rf'$I_3={fr(1, 2*k)}-I_1$', 'A1').step(f'$I_3={vtx(v)}$', 'A1')
        elif len(rows) == 2:
            G.step(f'$I_{rows[0][0]}={vtx(rows[0][1])}$', 'A1' if M % 2 == 0 else 'A1A1').step(f'$I_{M}={fr(1, k*(M-1))}-I_{M-2}={vtx(v)}$', 'A1')
        else:
            G.step(f'$I_2={vtx(rows[0][1])}$ and $I_4={vtx(rows[1][1])}$', 'A1').step(f'$I_6={fr(1, 5*k)}-I_4={vtx(v)}$', 'A1')
        G.slip(sp.expand(sum(R(1, k*(i-1)) for i, _ in rows) + (I0 if M % 2 == 0 else I1)), 'The formula says Iₙ = 1/(k(n − 1)) − Iₙ₋₂. Every step changes the sign of the integral before it.').note('Go down in steps of 2 until you reach I₀ or I₁, then work back up. The signs alternate.')
        w, rw = val(2*j)
        V = sp.expand(c*c*w)
        D = q.part(rf'<p>The region enclosed by the curve $y={q.g("y", c*sp.tan(k*x)**j, cf(c) + tn(j))}$, the $x$-axis and the line $x={q.g("up", up)}$ is rotated through ${S("2")}\pi$ radians about the $x$-axis. Find the exact volume of the solid formed.</p>', 3)
        Vt = rf'\pi\left({vtx(V)}\right)'
        D.ans('value', sp.expand(pi*V), Vt).step(rf'$V=\pi\int_0^{{{tx(up)}}}{cf(c*c)}{tn(2*j)}\,\mathrm{{d}}x={"" if c == 1 else c*c}\pi I_{2*j}$', 'M1', ((c*sp.tan(k*x)**j)**2, c*c*sp.tan(k*x)**(2*j)))
        D.step(f'$I_{2*j}={vtx(w)}$', 'A1', (sp.integrate(sp.tan(x)**(2*j), (x, 0, pi/4))/k, w)).step(f'$V={Vt}$', 'A1').slip(V, 'The factor π is missing.').note('Square y, including the constant in front. The result is one of the integrals Iₙ, with n even.')
        H = q.part(rf'<p>Explain why $I_n<I_{{n-{S("2")}}}$ for all $n\geq {S("2")}$.</p>', 2).proof().step(rf'for $0{LT}x{LT}{tx(up)}$, $0{LT}\tan {kx}{LT}1$', 'R1').step(rf'so $\tan^n({kx}){LT}\tan^{{n-2}}({kx})$ on this interval, and the integral of the smaller function is smaller', 'R1').step(rf'$I_n{LT}I_{{n-2}}$', 'AG')
        H.note('Compare the two functions inside the integrals on the interval of integration, and say why one is smaller.')
        lb, ub = 1/(2*k*(n+1)), 1/(2*k*(n-1))
        lt, ut = fr(1, rf'{2*k}\left(n+1\right)'), fr(1, rf'{2*k}\left(n-1\right)')
        K = q.part(rf'<p>Hence show that $\displaystyle{q.g("lb", lb, lt)}<I_n<{q.g("ub", ub, ut)}$ for $n\geq {S("2")}$.</p>', 4).proof()
        K.step(rf'$2I_n{LT}I_n+I_{{n-2}}={fr(1, den("-1"))}$', 'M1').step(rf'$I_n{LT}{ut}$', 'A1').step(rf'$2I_n{GT}I_{{n+2}}+I_n={fr(1, den("+1"))}$', 'M1').step(rf'$I_n{GT}{lt}$', 'A1').step(rf'${lt}{LT}I_n{LT}{ut}$', 'AG')
        K.note('Iₙ is less than the term before it and greater than the term after it. Use the sum from part (b) with each neighbour.')
    else:
        k, a, M = r.int(1, 3), r.int(1, 4), r.choice([2, 3])
        s = k*a
        need(s <= 6)
        kx = lin([(-k, 'x')])
        es, ov = ex(-s), (lambda t: t if k == 1 else fr(t, k))
        q.stem = rf'<p>Let $I_n=\displaystyle\int_{S("0")}^{{{q.g("a", a)}}}x^n{q.g("h", sp.exp(-k*x), ex(kx))}\,\mathrm{{d}}x$, where $n\in{zp}$.</p>'
        I0 = (1 - sp.exp(-s))/k
        A = q.part(f'<p>Find the value of $I_{S("0")}$.</p>', 2).ans('value', I0, ov(f'1-{es}')).step(rf'$I_0=\left[-{cf(R(1, k))}{ex(kx)}\right]_0^{{{a}}}$', '(M1)', (sp.diff(-sp.exp(-k*x)/k, x), sp.exp(-k*x))).step(f'$={ov(f"1-{es}")}$', 'A1').slip((sp.exp(-s) - 1)/k, 'The value at the lower limit is −1/k, and you subtract it.').note('Put n = 0 so that only the exponential is left. A positive function must have a positive integral.')
        nk = 'n' if k == 1 else fr('n', k)
        bt = 'a' if False else (es if a == 1 else rf'{a}^n{es}')
        B = q.part(rf'<p>Show that $I_n={q.g("nk", n/k, nk)}I_{{n-{S("1")}}}-{q.g("bd", sp.Integer(a)**n*sp.exp(-s)/k, ov(bt))}$ for $n\geq {S("1")}$.</p>', 3).proof()
        B.step('attempt to integrate by parts with $u=x^n$', 'M1').step(rf'$I_n=\left[-{ov("x^n") if k == 1 else fr("x^n", k)}{ex(kx)}\right]_0^{{{a}}}+{nk}\int_0^{{{a}}}x^{{n-1}}{ex(kx)}\,\mathrm{{d}}x$', 'A1A1', (sp.diff(-x**4*sp.exp(-k*x)/k, x) + 4*x**3*sp.exp(-k*x)/k, x**4*sp.exp(-k*x))).step(rf'$I_n={nk}I_{{n-1}}-{ov(bt)}$', 'AG')
        B.note('Differentiate the power of x, so that n goes down by one, and integrate the exponential.')
        val = [I0]
        for i in range(1, 4):
            val.append(sp.expand(R(i, k)*val[-1] - R(a**i, k)*sp.exp(-s)))
        def ett(e):
            u, v = sp.expand(e).coeff(sp.exp(-s)), sp.expand(e).subs(sp.exp(-s), 0)
            d = sp.ilcm(u.q, v.q)
            t = lin([(v*d, ''), (u*d, es)])
            return t if d == 1 else fr(t, d)
        G = q.part(f'<p>Hence find the exact value of $I_{S(M)}$.</p>', 3 if M == 2 else 4).ans('value', val[M], ett(val[M]))
        G.step('attempt to use the result of part (b), starting from $I_0$', 'M1')
        for i in range(1, M+1):
            G.step(f'$I_{i}={ett(val[i])}$', 'A1')
        G.slip(sp.expand(sp.factorial(M)/sp.Integer(k)**M*I0), 'You left out the second term of the formula at each step.').note('Work upwards from I₀, one step at a time, and write down each value.')
        sm = lambda up_: rf'\sum_{{r=0}}^{{{up_}}}\frac{{{s}^r}}{{r!}}' if s > 1 else rf'\sum_{{r=0}}^{{{up_}}}\frac{{1}}{{r!}}'
        smq = (rf'\sum_{{r={S("0")}}}^{{n}}\frac{{{q.g("s", s)}^r}}{{r!}}' if s > 1 else rf'\sum_{{r={S("0")}}}^{{n}}\frac{{{q.g("s", s)}}}{{r!}}')
        co = lambda m_: f'{m_}!' if k == 1 else fr(f'{m_}!', f'{k}^{{{m_}+1}}' if m_ != 'k' else f'{k}^{{k+1}}')
        coq = 'n!' if k == 1 else fr('n!', f'{q.g("k", k)}^{{n+{S("1")}}}')
        P = q.part(rf'<p>Use mathematical induction to prove that $\displaystyle I_n={coq}\left({S("1")}-{q.g("es", sp.exp(-s), es)}{smq}\right)$ for all $n\in{zp}$.</p>', 6).proof()
        P.step(rf'when $n=0$, the right-hand side is ${ov(f"1-{es}")}=I_0$, so the statement is true for $n=0$', 'A1').step('assume the statement is true for $n=m$', 'M1')
        cm = lambda m_: f'{m_}!' if k == 1 else fr(f'{m_}!', rf'{k}^{{{ {"m": "m+1", "(m+1)": "m+2"}[m_] }}}'.replace(' ', ''))
        nm = 'm+1' if k == 1 else fr('m+1', k)
        am = es if a == 1 else rf'{a}^{{m+1}}{es}'
        P.step(rf'$I_{{m+1}}={"(m+1)" if k == 1 else nm}I_m-{ov(am)}$', 'M1').step(rf'$={cm("(m+1)")}\left(1-{es}{sm("m")}\right)-{ov(am)}$', 'A1')
        P.step(rf'$={cm("(m+1)")}\left(1-{es}{sm("m")}-{es}\frac{{{s if s > 1 else 1}{"^{m+1}" if s > 1 else ""}}}{{(m+1)!}}\right)={cm("(m+1)")}\left(1-{es}{sm("m+1")}\right)$', 'A1', *[(sp.factorial(i)/sp.Integer(k)**(i+1)*(1 - sp.exp(-s)*sum(sp.Integer(s)**u/sp.factorial(u) for u in range(i+1))), val[i]) for i in range(4)])
        P.step('the statement is true for $n=0$, and if it is true for $n=m$ then it is true for $n=m+1$; hence it is true for all $n\\in\\mathbb{N}$', 'R1')
        P.note('Start at n = 0 here. Use the reduction formula to get from m to m + 1, then absorb the extra term into the sum.')
        ub = sp.Integer(a)**(n+1)/(n+1)
        ut = fr('1' if a == 1 else f'{a}^{{n+1}}', 'n+1')
        H = q.part(rf'<p>Show that ${S("0")}<I_n<{q.g("ub", ub, ut)}$ for all $n\in{zp}$.</p>', 3).proof().step(rf'for $0{LT}x{LT}{a}$, $0{LT}{ex(kx)}{LT}1$', 'R1').step(rf'so $0{LT}I_n{LT}\int_0^{{{a}}}x^n\,\mathrm{{d}}x$', 'M1').step(rf'$\left[\frac{{x^{{n+1}}}}{{n+1}}\right]_0^{{{a}}}={ut}$', 'A1').step(rf'$0{LT}I_n{LT}{ut}$', 'AG')
        H.note('To bound an integral, replace the awkward factor by a number it can never exceed, then integrate what is left.')
        lm = fr('1' if s == 1 else f'{s}^{{n+1}}', '(n+1)!')
        K = q.part(rf'<p>Given that $\displaystyle\lim_{{n\to\infty}}\frac{{{S("1") if s == 1 else S(s) + "^{n+" + S("1") + "}"}}}{{(n+{S("1")})!}}={S("0")}$, deduce that $\displaystyle\sum_{{r={S("0")}}}^{{\infty}}\frac{{{S("1") if s == 1 else S(s) + "^r"}}}{{r!}}={q.g("lim", sp.exp(s), chr(92) + "mathrm{e}" if s == 1 else ex(s))}$.</p>', 3).proof()
        div = 'n!' if k == 1 else rf'\frac{{n!}}{{{k}^{{n+1}}}}'
        K.step(rf'divides the inequality in part (e) by ${div}$: $0{LT}1-{es}{sm("n")}{LT}{lm}$', 'M1', (sp.Integer(k)**3*sp.Integer(a)**3/sp.factorial(3), sp.Integer(s)**3/sp.factorial(3))).step(rf'as $n\to\infty$ the right-hand side tends to 0, so ${es}{sm("n")}\to 1$', 'R1').step(f'multiplying by ${chr(92) + "mathrm{e}" if s == 1 else ex(s)}$ gives the result', 'A1').step(rf'${sm(chr(92) + "infty")}={chr(92) + "mathrm{e}" if s == 1 else ex(s)}$', 'AG')
        K.note('Put parts (d) and (e) together. The quantity in the bracket is squeezed between 0 and something that tends to 0.')


@family('calc.series_study', 'Maclaurin series in depth',
        {'logarithm_of_sine': ['AHL5.19', 'AHL5.12', 'AHL5.13', 'SL3.6', 'SL1.7'], 'from_an_equation': ['AHL5.19', 'AHL5.14', 'AHL5.15', 'AHL5.13'], 'arctan_and_pi': ['AHL5.19', 'AHL1.10', 'AHL3.10', 'AHL5.13']},
        (1,), 'B', {'logarithm_of_sine': 4, 'from_an_equation': 5, 'arctan_and_pi': 4})
def series_study(q, r, route):
    upto = lambda p: f'up to and including the term in $x^{S(p)}$'
    if route == 'logarithm_of_sine':
        k = r.int(1, 5)
        kx = lin([(k, 'x')])
        sg = r.choice([1, -1])
        o = '+' if sg > 0 else '-'
        f = ln(1 + sg*sp.sin(k*x))
        q.stem = rf'<p>Consider the function $f(x)={q.g("f", f, chr(92) + "ln" + chr(92) + "left(1" + o + chr(92) + "sin " + kx + chr(92) + "right)")}$, for $-{q.g("dm", pi/(2*k))}<x<{q.g("dm", pi/(2*k))}$.</p>'
        f2 = -k*k/(1 + sg*sp.sin(k*x))
        f2t = '-' + fr(k*k, rf'1{o}\sin {kx}')
        A = q.part(f"<p>Show that $f''(x)={q.g('f2', f2, f2t)}$.</p>", 4).proof()
        A.step(rf"$f'(x)=\frac{{{'' if sg > 0 else '-'}{cf(k)}\cos {kx}}}{{1{o}\sin {kx}}}$", 'A1', (sp.diff(f, x), sg*k*sp.cos(k*x)/(1 + sg*sp.sin(k*x)))).step('attempt to use the quotient rule', 'M1')
        num = rf'{"-" if sg > 0 else ""}{cf(k*k)}\sin {kx}\left(1{o}\sin {kx}\right)-{cf(k*k)}\cos^2 {kx}'
        A.step(rf"$f''(x)=\frac{{{num}}}{{\left(1{o}\sin {kx}\right)^2}}$", 'A1', (sp.diff(f, x, 2), (-sg*k*k*sp.sin(k*x)*(1 + sg*sp.sin(k*x)) - k*k*sp.cos(k*x)**2)/(1 + sg*sp.sin(k*x))**2))
        A.step(rf'uses $\sin^2 {kx}+\cos^2 {kx}=1$: $=\frac{{-{cf(k*k)}\left(1{o}\sin {kx}\right)}}{{\left(1{o}\sin {kx}\right)^2}}$', 'A1').step(f"$f''(x)={f2t}$", 'AG')
        A.note('The numerator looks long, but sin² + cos² = 1 leaves a factor that cancels with the denominator.')
        B = q.part("<p>Hence show that $f'''(x)=-f'(x)f''(x)$.</p>", 3).proof()
        B.step("attempt to differentiate $f''(x)$", 'M1').step(rf"$f'''(x)=\frac{{{'' if sg > 0 else '-'}{k**3 if k > 1 else ''}\cos {kx}}}{{\left(1{o}\sin {kx}\right)^2}}$", 'A1', (sp.diff(f2, x), sg*k**3*sp.cos(k*x)/(1 + sg*sp.sin(k*x))**2))
        B.step(rf"$=-\left(\frac{{{'' if sg > 0 else '-'}{cf(k)}\cos {kx}}}{{1{o}\sin {kx}}}\right)\left({f2t}\right)$", 'A1').step("$f'''(x)=-f'(x)f''(x)$", 'AG').note('Differentiate the result printed in part (a), then look for f′ and f″ as factors of your answer.')
        cs = [0, sg*k, -R(k*k, 2), sg*R(k**3, 6)]
        F = sum(c*x**i for i, c in enumerate(cs))
        G = q.part(f'<p>Find the Maclaurin series for $f(x)$ {upto(3)}.</p>', 4).ans('expr', F, series(cs))
        G.step("attempt to evaluate $f$ and its derivatives at $x=0$", 'M1').step(f"$f(0)=0,\\;f'(0)={sg*k},\\;f''(0)={-k*k}$", 'A1', (sp.diff(f, x).subs(x, 0), sg*k), (f2.subs(x, 0), -k*k)).step(f"$f'''(0)={sg*k**3}$", 'A1', (sp.diff(f2, x).subs(x, 0), sg*k**3)).step(f'$f(x)={series(cs)}+\\ldots$', 'A1')
        G.slip(sum(c*x**i*sp.factorial(i) for i, c in enumerate(cs)), 'Divide each derivative by the factorial: x² by 2! and x³ by 3!.').note('Use part (b) for the third derivative at 0. Do not forget to divide by 2! and 3!.')
        c2 = [0, -sg*k, -R(k*k, 2), -sg*R(k**3, 6)]
        F2 = sum(c*x**i for i, c in enumerate(c2))
        o2 = '-' if sg > 0 else '+'
        D = q.part(rf'<p>Write down the Maclaurin series for ${q.g("f3", ln(1 - sg*sp.sin(k*x)), chr(92) + "ln" + chr(92) + "left(1" + o2 + chr(92) + "sin " + kx + chr(92) + "right)")}$ {upto(3)}.</p>', 1, sub='i').ans('expr', F2, series(c2)).step(f'${series(c2)}+\\ldots$', 'A1').note('Replace x by −x in the series you have just found. Only the odd powers change sign.')
        H = q.part(rf'<p>Hence show that the Maclaurin series for ${q.g("fc", ln(sp.cos(k*x)), chr(92) + "ln" + chr(92) + "left(" + chr(92) + "cos " + kx + chr(92) + "right)")}$ {upto(3)} is ${q.g("sc", -R(k*k, 2)*x**2, tx(-R(k*k, 2)) + "x^2" if k*k != 2 else "-x^2")}$.</p>', 3, sub='ii').proof()
        H.step(rf'$\ln\left(1+\sin {kx}\right)+\ln\left(1-\sin {kx}\right)=\ln\left(1-\sin^2 {kx}\right)$', 'M1').step(rf'this equals $2\ln\left(\cos {kx}\right)$, since $\cos {kx}{GT}0$ on this domain', 'A1', ((1+sp.sin(k*x))*(1-sp.sin(k*x)), sp.cos(k*x)**2)).step(rf'adds the two series: $2\ln\left(\cos {kx}\right)={tx(-sp.Integer(k*k)) if k > 1 else "-"}x^2+\ldots$', 'A1', (sp.expand(F + F2), -k*k*x**2)).step(rf'$\ln\left(\cos {kx}\right)={tx(-R(k*k, 2))}x^2+\ldots$', 'AG')
        H.note('“Hence” means combining the two series you already have. Adding logarithms multiplies what is inside them.')
        j = r.int(1, 4)
        jx = lin([(j, 'x')])
        kind = r.choice(['xsin', 'cos', 'cubic', 'square'])
        if kind == 'xsin':
            e, t, L = ln(sp.cos(k*x))/(x*sp.sin(j*x)), fr(rf'\ln\left(\cos {kx}\right)', rf'x\sin {jx}'), -R(k*k, 2*j)
            top, bot = f'{tx(-R(k*k, 2))}x^2+\\ldots', f'{lin([(j, "x^2")])}+\\ldots'
        elif kind == 'cos':
            e, t, L = ln(sp.cos(k*x))/(1 - sp.cos(j*x)), fr(rf'\ln\left(\cos {kx}\right)', rf'1-\cos {jx}'), -R(k*k, j*j)
            top, bot = f'{tx(-R(k*k, 2))}x^2+\\ldots', f'{cf(R(j*j, 2))}x^2+\\ldots'
        elif kind == 'cubic':
            e, t, L = (f - sg*k*x + R(k*k, 2)*x**2)/x**3, fr(rf'f(x){signed(-sg*k) if k > 1 else ("-" if sg > 0 else "+")}x+{cf(R(k*k, 2))}x^2', 'x^3'), sg*R(k**3, 6)
            top, bot = f'{lin([(sg*R(k**3, 6), "x^3")])}+\\ldots', 'x^3'
        else:
            e, t, L = (f - sg*sp.sin(k*x))/x**2, fr(rf'f(x){"-" if sg > 0 else "+"}\sin {kx}', 'x^2'), -R(k*k, 2)
            top, bot = f'{tx(-R(k*k, 2))}x^2+\\ldots', 'x^2'
        K = q.part(rf'<p>Hence find $\displaystyle\lim_{{x\to {S("0")}}}{q.g("lim", e, t.replace("f(x)", chr(92) + "ln" + chr(92) + "left(1" + o + chr(92) + "sin " + kx + chr(92) + "right)"))}$.</p>', 3).ans('value', L)
        K.step('attempt to replace each function by its series', 'M1').step(rf'$\frac{{{top}}}{{{bot}}}$', 'A1').step(f'limit $={tx(L)}$', 'A1').note('Replace every function by its series, keep the lowest power on the top and on the bottom, and cancel it.')
        if kind in ('xsin', 'cos'):
            K.slip(-L, 'Check the sign: the series for ln(cos kx) starts with a negative term.')
    elif route == 'from_an_equation':
        kind = r.choice(['exp', 'cos', 'sin', 'pow'])
        p = r.choice({'exp': [1, 2, 3, 4, 5, R(1, 2)], 'cos': [3, 5, 6, R(1, 2), 4], 'sin': [2, 4, 5, 6, R(1, 2)], 'pow': [2, 3, 4, 5, R(1, 2)]}[kind])
        p = sp.sympify(p)
        s = 1 if kind == 'pow' else -1
        tau = p**2 if kind in ('exp', 'pow') else -p**2
        rad, radt = sp.sqrt(1 + s*x**2), rf'\sqrt{{1{"+" if s > 0 else "-"}x^2}}'
        asn = rf'{cf(p)}\arcsin x'
        pa = asn if p == 1 else rf'\left({asn}\right)'
        f, ft, hf, ht = {'exp': (sp.exp(p*sp.asin(x)), ex(asn), sp.exp(p*sp.asin(x)), ex(asn)),
                         'cos': (sp.cos(p*sp.asin(x)), rf'\cos{pa}', -sp.sin(p*sp.asin(x)), rf'-\sin{pa}'),
                         'sin': (sp.sin(p*sp.asin(x)), rf'\sin{pa}', sp.cos(p*sp.asin(x)), rf'\cos{pa}'),
                         'pow': ((x + sp.sqrt(1 + x**2))**p, (rf'\left(x+\sqrt{{1+x^2}}\right)^{{{tx(p) if p.q == 1 else fr(p.p, p.q)}}}'), (x + sp.sqrt(1 + x**2))**p, None)}[kind]
        ht = ht or ft
        dom = rf'where $-{S("1")}<x<{S("1")}$' if s < 0 else r'where $x\in\mathbb{R}$'
        q.stem = f'<p>Consider the function $f(x)={q.g("f", f, ft)}$, {dom}.</p>'
        q2 = rf'\left(1{"+" if s > 0 else "-"}x^2\right)'
        so = '+' if s > 0 else '-'
        rhs = lin([(tau, 'f(x)')])
        A = q.part(rf"<p>Show that $\left({S('1')}{so}x^{S('2')}\right)f''(x){so}xf'(x)={q.g('tau', tau, cf(tau) if abs(tau) != 1 else tx(tau)) if abs(tau) != 1 else ('' if tau == 1 else '-')}f(x)$.</p>", 5).proof()
        A.step(rf"$f'(x)=\frac{{{'-' if kind == 'cos' else ''}{cf(p) if p.q == 1 else ''}{(ht.lstrip('-'))}}}{{{'' if p.q == 1 else p.q}{radt}}}$", 'M1A1', (sp.diff(f, x), p*hf/rad))
        A.step(rf"${radt}\,f'(x)={'-' if kind == 'cos' else ''}{cf(p)}{ht.lstrip('-')}$; attempt to differentiate both sides", 'M1')
        A.step(rf"${radt}\,f''(x){so}\frac{{x}}{{{radt}}}f'(x)=\frac{{{cf(tau) if tau.q == 1 else ('-' if tau < 0 else '')}f(x)}}{{{'' if tau.q == 1 else tau.q}{radt}}}$", 'A1', (sp.diff(p*hf, x), tau*f/rad))
        A.step(rf'multiplies both sides by ${radt}$', 'A1').step(rf"${q2}f''(x){so}xf'(x)={rhs}$", 'AG').note('Clear the square root before the second differentiation. It avoids the quotient rule and leads straight to the result.')
        d1 = {'exp': p, 'cos': sp.Integer(0), 'sin': p, 'pow': p}[kind]
        d0 = {'exp': 1, 'cos': 1, 'sin': 0, 'pow': 1}[kind]
        lam_ = tau - s
        B = q.part(rf"<p>By differentiating the result in part (a), show that $f'''({S('0')})={q.g('lm', lam_, cf(lam_) if abs(lam_) != 1 else tx(lam_)) if lam_ not in (1, -1) else ('' if lam_ == 1 else '-')}f'({S('0')})$.</p>", 3).proof()
        need(lam_ != 0)
        B.step('attempt to differentiate, using the product rule', 'M1').step(rf"${q2}f'''(x){so}2xf''(x){so}xf''(x){so}f'(x)={lin([(tau, chr(102) + chr(39) + '(x)')])}$", 'A1').step(rf"substitutes $x=0$: $f'''(0){so}f'(0)={lin([(tau, 'f' + chr(39) + '(0)')])}$", 'A1', (sp.diff(f, x, 3).subs(x, 0), lam_*d1)).step(rf"$f'''(0)={lin([(lam_, 'f' + chr(39) + '(0)')])}$", 'AG')
        B.note('Each product on the left gives two terms. Then every term with a factor x vanishes at x = 0.')
        cs = [sp.Integer(d0), d1, tau*d0/2, lam_*d1/6]
        F = sum(c*x**i for i, c in enumerate(cs))
        G = q.part(f'<p>Hence find the Maclaurin series for $f(x)$ {upto(3)}.' + (' Justify why there is no term in $x^' + S('3') + '$.' if kind == 'cos' else '') + '</p>', 4).ans('expr', F, series(cs))
        G.step(f"$f(0)={d0}$ and $f'(0)={tx(d1)}$", 'A1', (f.subs(x, 0), d0), (sp.diff(f, x).subs(x, 0), d1)).step(rf"substitutes $x=0$ in part (a): $f''(0)={tx(tau*d0)}$", 'M1', (sp.diff(f, x, 2).subs(x, 0), tau*d0))
        if kind == 'cos':
            G.step(f"$f'''(0)={cf(lam_)}\\times 0=0$, so there is no term in $x^3$".replace('=-\\times', '=-1\\times'), 'R1')
        else:
            G.step(f"$f'''(0)={tx(lam_*d1)}$", 'A1')
        G.step(f'$f(x)={series(cs)}+\\ldots$', 'A1').slip(sum(c*x**i*sp.factorial(i) for i, c in enumerate(cs)), 'Divide each derivative by the factorial: x² by 2! and x³ by 3!.').note('Use the two printed results to get f″(0) and f‴(0) without differentiating again.')
        j = r.int(1, 4)
        jx = lin([(j, 'x')])
        F0 = 'f(x)'
        if kind in ('exp', 'pow'):
            e, t, L = (f - 1 - p*x)/x**2, fr(rf'f(x)-1-{cf(p)}x', 'x^2'), p**2/2
            nt, dt = f'{cf(cs[2])}x^2+\\ldots', 'x^2'
            if r.choice([0, 1]):
                e, t, L = (f - 1)/sp.sin(j*x), fr('f(x)-1', rf'\sin {jx}'), p/j
                nt, dt = f'{cf(p)}x+\\ldots', f'{jx}+\\ldots'
        elif kind == 'cos':
            e, t, L = (1 - f)/(x*sp.sin(j*x)), fr('1-f(x)', rf'x\sin {jx}'), p**2/(2*j)
            nt, dt = f'{cf(p**2/2)}x^2+\\ldots', f'{lin([(j, "x^2")])}+\\ldots'
        else:
            e, t, L = (f - p*x)/x**3, fr(rf'f(x)-{cf(p)}x', 'x^3'), cs[3]
            nt, dt = f'{lin([(cs[3], "x^3")])}+\\ldots', 'x^3'
        D = q.part(rf'<p>Hence find $\displaystyle\lim_{{x\to {S("0")}}}{q.g("lim", e, t.replace("f(x)", ft))}$.</p>', 3).ans('value', L)
        D.step('attempt to use the series', 'M1').step(rf'$\frac{{{nt}}}{{{dt}}}$', 'A1').step(f'limit $={tx(L)}$', 'A1').note('Substitute the series, let the first terms cancel, and divide by the lowest power that is left.')
        g_ = {'exp': fr(ft, radt), 'cos': fr(rf'\sin{pa}', radt), 'sin': fr(rf'\cos{pa}', radt), 'pow': fr(ft, radt)}[kind]
        gs = -hf/rad if kind == 'cos' else hf/rad
        g3 = [(-1 if kind == 'cos' else 1)*c*(i+1)/p for i, c in enumerate(cs[1:])]
        if kind == 'cos':
            H = q.part(rf'<p>Use your answer to part (c) to find the first non-zero term in the Maclaurin series for ${q.g("gs", gs, g_)}$.</p>', 3).ans('expr', g3[1]*x, lin([(g3[1], 'x')]))
        else:
            H = q.part(rf'<p>Use your answer to part (c) to find the Maclaurin series for ${q.g("gs", gs, g_)}$ {upto(2)}.</p>', 3).ans('expr', sum(c*x**i for i, c in enumerate(g3)), series(g3))
        H.step(f"recognises that this function is $f'(x)$ {'multiplied by' if True else ''} ${tx((-1 if kind == 'cos' else 1)/p)}$" if (p != 1) else "recognises that this function is $f'(x)$", 'M1', (gs, sp.diff(f, x)*(-1 if kind == 'cos' else 1)/p))
        dF = [c*(i+1) for i, c in enumerate(cs[1:])]
        H.step(f"$f'(x)={series(dF)}+\\ldots$", 'A1', (sp.diff(F, x), sum(c*x**i for i, c in enumerate(dF)))).step(f'${H.answers[0].tex}+\\ldots$', 'A1').note('Compare the new function with f′(x). A series can be differentiated term by term.')
        if p != 1:
            H.slip(sp.diff(F, x) if kind != 'cos' else dF[1]*x, 'You gave the series for f′(x). Compare the constant factor.')
    else:
        k = r.int(2, 5)
        a_, b_ = r.choice([(1, 2), (1, 4), (1, 3), (2, 3), (1, 5), (2, 5), (1, 7)])
        u, v = R(a_, b_), R(b_-a_, b_+a_)
        k2 = k*k
        kx = lin([(k, 'x')])
        gt = fr(1, rf'1+{k2}x^2')
        cs = [1, 0, -k2, 0, k2*k2]
        A = q.part(rf'<p>Find the first three non-zero terms, in ascending powers of $x$, in the expansion of ${q.g("g", 1/(1+k2*x**2), gt)}$.</p>', 3, sub='i').ans('expr', sum(c*x**i for i, c in enumerate(cs)), series(cs))
        A.step(rf'attempt to use the binomial expansion of $\left(1+{k2}x^2\right)^{{-1}}$, or an infinite geometric series', 'M1').step(rf'$1+(-1)\left({k2}x^2\right)+\frac{{(-1)(-2)}}{{2!}}\left({k2}x^2\right)^2$', '(A1)').step(f'$={series(cs)}$', 'A1')
        A.slip(1 + k2*x**2 + k2*k2*x**4, 'The power is −1, so the signs alternate.').note('Treat k²x² as one block and square the whole block, not only the x.')
        B = q.part('<p>State the values of $x$ for which this expansion is valid.</p>', 1, sub='ii').ans('interval', (-R(1, k), R(1, k)), rf'-\frac{{1}}{{{k}}}{LT}x{LT}\frac{{1}}{{{k}}}').step(rf'$-\frac{{1}}{{{k}}}{LT}x{LT}\frac{{1}}{{{k}}}$', 'A1', (k2*R(1, k)**2, 1)).note('The block k²x² must be less than 1. Solve that for x.')
        c3, c5 = -R(k**3, 3), R(k**5, 5)
        ser = series([0, k, 0, c3, 0, c5])
        G = q.part(rf'<p>Hence find the first three non-zero terms of the Maclaurin series for ${q.g("at", sp.atan(k*x), chr(92) + "arctan " + kx)}$.</p>', 4).ans('expr', k*x + c3*x**3 + c5*x**5, ser)
        G.step(rf'$\frac{{\mathrm{{d}}}}{{\mathrm{{d}}x}}\left(\arctan {kx}\right)=\frac{{{k}}}{{1+{k2}x^2}}$', 'A1', (sp.diff(sp.atan(k*x), x), k/(1+k2*x**2))).step('attempt to integrate their series term by term', 'M1').step(rf'${k}\left(x-\frac{{{k2}x^3}}{{3}}+\frac{{{k2*k2}x^5}}{{5}}\right)+c$, and $c=0$ because $\arctan 0=0$', 'A1', (k*(x - k2*x**3/3 + k2*k2*x**5/5), k*x + c3*x**3 + c5*x**5)).step(f'${ser}+\\ldots$', 'A1')
        G.slip(x + c3/k*x**3 + c5/k*x**5, 'The derivative of arctan(kx) has a factor k on top.').note('Differentiate arctan(kx) first to see how it is linked to part (a). Then integrate and check the constant.')
        kind = r.choice(['sin', 'line', 'tan'])
        if kind == 'line':
            e, t, L, nt = (k*x - sp.atan(k*x))/x**3, fr(rf'{kx}-\arctan {kx}', 'x^3'), -c3, rf'\left({kx}\right)-\left({lin([(k, "x"), (c3, "x^3")])}+\ldots\right)'
        elif kind == 'sin':
            e, t, L, nt = (sp.sin(k*x) - sp.atan(k*x))/x**3, fr(rf'\sin {kx}-\arctan {kx}', 'x^3'), -R(k**3, 6) - c3, rf'\left({lin([(k, "x"), (-R(k**3, 6), "x^3")])}+\ldots\right)-\left({lin([(k, "x"), (c3, "x^3")])}+\ldots\right)'
        else:
            e, t, L, nt = (sp.tan(k*x) - sp.atan(k*x))/x**3, fr(rf'\tan {kx}-\arctan {kx}', 'x^3'), R(k**3, 3) - c3, rf'\left({lin([(k, "x"), (R(k**3, 3), "x^3")])}+\ldots\right)-\left({lin([(k, "x"), (c3, "x^3")])}+\ldots\right)'
        D = q.part(rf'<p>Hence find $\displaystyle\lim_{{x\to {S("0")}}}{q.g("lim", e, t)}$.</p>', 3).ans('value', L)
        D.step('attempt to use Maclaurin series in the numerator', 'M1').step(rf'$\frac{{{nt}}}{{x^3}}$', 'A1').step(f'limit $={tx(L)}$', 'A1').note('The first terms cancel, so the terms in x³ decide the limit. Take care when you subtract a negative term.')
        H = q.part(rf'<p>Show that $\arctan{q.g("u", u, fr(u.p, u.q))}+\arctan{q.g("v", v, fr(v.p, v.q))}={q.g("qp", pi/4)}$.</p>', 3).proof()
        su = u + v
        H.step(rf'attempt to use $\tan(A+B)=\frac{{\tan A+\tan B}}{{1-\tan A\tan B}}$', 'M1').step(rf'$\frac{{{tx(u)}+{tx(v)}}}{{1-{tx(u)}\times{tx(v)}}}=\frac{{{tx(su)}}}{{{tx(1-u*v)}}}=1$', 'A1', (su, 1-u*v)).step(r'both angles are between $0$ and $\frac{\pi}{4}$, so their sum is between $0$ and $\frac{\pi}{2}$ and must equal $\frac{\pi}{4}$', 'R1', lambda: 0 < u < 1 and 0 < v < 1).step(rf'$\arctan{tx(u)}+\arctan{tx(v)}=\frac{{\pi}}{{4}}$', 'AG')
        H.note('Take the tangent of the left-hand side. At the end, say why the angle must be π/4 and not another angle with the same tangent.')
        ap = lambda w: w - w**3/3
        val = 4*(ap(u) + ap(v))
        need(val.q < 6000)
        K = q.part(rf'<p>Hence, by using the result of part (d) and the first two non-zero terms of the Maclaurin series for $\arctan x$, find an approximation for $\pi$ in the form $\dfrac{{p}}{{q}}$, where $p,\,q\in\mathbb{{Z}}^+$.</p>', 4).ans('value', val, tx(val))
        K.step(r'$\arctan x\approx x-\frac{x^3}{3}$', '(A1)').step(rf'$\frac{{\pi}}{{4}}$ is approximately $\left({tx(u)}-{tx(u**3/3)}\right)+\left({tx(v)}-{tx(v**3/3)}\right)$', 'M1A1', (ap(u) + ap(v), val/4)).step(rf'$\pi$ is approximately ${tx(val)}$', 'A1').slip(val/4, 'That is an approximation for π/4. Multiply by 4.')
        K.note('Put the two fractions into x − x³/3, add, then multiply by 4. Your answer should be close to 3.14.')
