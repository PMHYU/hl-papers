import math
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from ..fig import Axes
from .g_analysis import T
from .k_exact import R, pi, E, x, y, n, k, t, LT, GT, fr, br, L1, cf, EX, DASH, square

C = sp.Symbol('C')
dy = r'\frac{\mathrm{d}y}{\mathrm{d}x}'
Dy = r'\dfrac{\mathrm{d}y}{\mathrm{d}x}'
INT = lambda f, a=None, b=None, v='x': (r'\int' if a is None else rf'\int_{{{a}}}^{{{b}}}') + rf' {f}\,\mathrm{{d}}{v}'


@family('calc.area_exact', 'Exact areas', {'y_axis': ['SL5.11', 'AHL5.17', 'SL2.5'], 'equal_areas': ['SL5.11', 'SL5.5'], 'trig_curves': ['SL5.11', 'SL3.8', 'SL5.10']}, (1,), 'A', {'y_axis': 4, 'equal_areas': 3, 'trig_curves': 4}, points='ORS')
def area_exact(q, r, route):
    if route == 'y_axis':
        a, m = r.int(1, 4), r.int(0, 5)
        h = r.choice([sp.Integer(1), sp.Integer(2), sp.Integer(3), sp.log(2), sp.log(3), sp.log(5)])
        need(math.gcd(a, m) == 1 or (m == 0 and a == 1))
        f = sp.log(a*x - m)
        ft = rf'\ln\left({L1(a, -m)}\right)' if m else r'\ln x'
        x0, X = R(1+m, a), (sp.exp(h)+m)/a
        q.stem = T(r'<p>The function $f$ is defined by $f(x)=§$, for $x&gt;§$. The region $R$ is enclosed by the graph of $y=f(x)$, the $x$-axis, the $y$-axis and the line $y=§$.</p>', q.g('f', f, ft), q.g('lo', R(m, a)), q.g('h', h))
        H, XX = float(h), float(X)
        pic = Axes(-XX*.12, XX*1.15, -H*.25, H*1.25, 330, 210)
        g = lambda s: math.log(a*s - m)
        xs = lambda v: (math.exp(v)+m)/a
        poly = [(0, 0), (float(x0), 0)] + [(xs(H*i/60), H*i/60) for i in range(61)] + [(0, H)]
        pic.under.append('<path d="M' + 'L'.join(f'{pic.X(u):.1f} {pic.Y(v):.1f}' for u, v in poly) + 'Z" fill="#cfcfcf"/>')
        pic.plot(g, m/a + 1e-6, XX*1.12).hline(H).label(float(x0)*.5, H*.45, 'R', it=False).label(XX*1.02, g(XX*1.1), 'y = f(x)', dy=-22 if False else -4, anchor='end')
        q.figure = pic.svg()
        q.stem += '{FIG}'
        invt = rf'\frac{{{EX("x")}{signed(m)}}}{{{a}}}' if a > 1 else (EX('x') + signed(m) if m else EX('x'))
        P = q.part(T(r'<p>Find an expression for $f^{-1}(x)$.</p>'), 2).ans('expr', (sp.exp(x)+m)/a, invt).step(rf'attempt to interchange $x$ and $y$, or to make $x$ the subject', '(M1)').step(rf'$f^{{-1}}(x)={invt}$', 'A1').note('Undo the logarithm with the exponential function. Then solve the linear part.')
        ar = sp.expand((sp.exp(h) - 1 + m*h)/a)
        at = lambda v: tx(v)
        need(ar.has(E) or ar.has(sp.log) or ar.is_rational)
        inner = lin([(R(1, a), EX('y')), (R(m, a), '')])
        P = q.part('<p>Find the exact area of $R$.</p>', 3).ans('value', ar, at(ar))
        P.step(rf'${INT(br(inner) if m else inner, 0, tx(h), "y")}$', 'M1').step(rf'$=\left[{lin([(R(1, a), EX("y")), (R(m, a), "y")])}\right]_0^{{{tx(h)}}}$', 'A1').step(f'$={at(ar)}$', 'A1').note('The region touches the y-axis, so integrate x with respect to y. Your answer to part (a) gives x in terms of y.')
        J = sp.expand(sp.nsimplify(X*h - ar))
        P = q.part(T(r'<p>Hence find the exact value of $\displaystyle\int_{§}^{§}f(x)\,\mathrm{d}x$.</p>', q.g('x0', x0), q.g('X', X)), 2).ans('value', J, tx(J))
        P.step(rf'the rectangle with corner $\left({tx(X)},\,{tx(h)}\right)$ has area ${tx(sp.expand(X*h))}$, and the integral is this area minus the area of $R$', 'M1').step(f'$={tx(J)}$', 'A1').slip(ar, 'This is the area of R. The integral is the area between the curve and the x-axis.').note('Together, R and the area under the curve make a rectangle. Subtract instead of integrating the logarithm.')
    elif route == 'equal_areas':
        kind = r.choice([(2, 1), (3, 1), (3, 2), (4, 2), (4, 1)])
        p, s = kind
        a = r.int(2, 7)
        A = sp.Integer(a)**(p-s)
        c = r.choice([1, 1, 2, 3])
        need(A <= 64)
        f = c*(x**p - A*x**s)
        ft = lin([(c, f'x^{p}'), (-c*A, 'x' if s == 1 else f'x^{s}')])
        q.stem = T(r'<p>Consider the curve $y=§$, for $x\geq0$.</p>', q.g('f', f, ft))
        P = q.part('<p>Find the $x$-coordinate of the point, other than the origin, where the curve meets the $x$-axis.</p>', 2).ans('value', sp.Integer(a), f'x={a}').step(rf'${cf(c)}{"x" if s == 1 else f"x^{s}"}\left({"x" if p-s == 1 else f"x^{p-s}"}-{A}\right)=0$', '(M1)').step(f'$x={a}$', 'A1').note('Factorise. The other factor gives the point that you want.')
        ar = -sp.integrate(f, (x, 0, a))
        F = sp.integrate(f, x)
        Ft = lin([(R(c, p+1), f'x^{p+1}'), (-R(c*A, s+1), f'x^{s+1}')])
        P = q.part('<p>Find the area of the region $R$ enclosed by the curve and the $x$-axis.</p>', 3).ans('value', ar, tx(ar))
        P.step(rf'$\left[{Ft}\right]_0^{{{a}}}$', 'M1A1').step(f'the curve is below the $x$-axis, so the area is ${tx(ar)}$', 'A1', (-F.subs(x, a), ar)).slip(-ar, 'An area is positive. The integral is negative because the region is below the axis.').note('The integral is negative here. An area is its size.')
        kk = (R(A*(p+1), s+1))**R(1, p-s)
        P = q.part(T(rf'<p>The region $S$ is enclosed by the curve, the $x$-axis and the line $x=k$, where $k&gt;§$. The areas of $R$ and $S$ are equal. Find the exact value of $k$.</p>', q.g('a', a)), 3).ans('value', kk, f'k={tx(kk)}')
        P.step(rf'recognises that ${INT(br(ft), 0, "k")}=0$', 'M1').step(f'${lin([(R(c, p+1), f"k^{p+1}"), (-R(c*A, s+1), f"k^{s+1}")])}=0$', 'A1', (F.subs(x, kk), 0)).step(f'$k={tx(kk)}$', 'A1').note('Equal areas on opposite sides of the axis cancel, so the integral from 0 to k is zero.')
    else:
        m, w, al = r.choice([(1, 1, pi/4), (sp.sqrt(3), 1, pi/6), (1, sp.sqrt(3), pi/3)])
        c, b = r.int(1, 6), r.choice([1, 1, 2, 3])
        A, B = c*sp.sympify(m), c*sp.sympify(w)
        bx = lin([(b, 'x')])
        f, g = A*sp.sin(b*x), B*sp.cos(b*x)
        ft, gt = lin([(A, rf'\sin {bx}')]), lin([(B, rf'\cos {bx}')])
        q.stem = T(r'<p>The curves $y=§$ and $y=§$, for $0\leq x\leq§$, meet at the point $P$.</p>'.replace('$P$', '$\\mathrm{P}$'), q.g('f', f, ft), q.g('g', g, gt), q.g('X', pi/(2*b)))
        xp, yp = al/b, sp.nsimplify(A*sp.sin(al))
        P = q.part(r'<p>Find the coordinates of $\mathrm{P}$.</p>', 4).ans('tuple', (xp, yp), rf'\left({tx(xp)},\,{tx(yp)}\right)')
        P.step(f'${ft}={gt}$', 'M1').step(rf'$\tan {bx}={tx(sp.tan(al))}$', 'A1', (B/A, sp.tan(al))).step(rf'$x={tx(xp)}$', 'A1').step(rf'the point is ${P.answers[0].tex}$', 'A1').note('Divide by the cosine to get a tangent. Then use an exact value.')
        ar = sp.nsimplify(sp.simplify(sp.integrate(f, (x, 0, xp)) + sp.integrate(g, (x, xp, pi/(2*b)))))
        ar = sp.expand(ar)
        P = q.part('<p>Find the exact area of the region that is below both curves and above the $x$-axis.</p>', 4).ans('value', ar, tx(ar))
        P.step(rf'${INT(ft, 0, tx(xp))}+{INT(gt, tx(xp), tx(pi/(2*b)))}$', 'M1').step(rf'$=\left[{lin([(-A/b, chr(92)+"cos "+bx)])}\right]_0^{{{tx(xp)}}}+\left[{lin([(B/b, chr(92)+"sin "+bx)])}\right]_{{{tx(xp)}}}^{{{tx(pi/(2*b))}}}$', 'A1A1').step(f'$={tx(ar)}$', 'A1').slip(sp.expand(sp.simplify(sp.integrate(g-f, (x, 0, xp)))), 'This is the area between the curves on the left of P. The region asked for is below both of them.').note('Below both curves means below the lower one. The lower curve changes at P, so you need two integrals.')


@family('calc.volume_exact', 'Exact volumes of revolution', {'trig': ['AHL5.17', 'SL3.6', 'SL5.10'], 'arctan': ['AHL5.17', 'AHL5.15'], 'find_limit': ['AHL5.17', 'SL5.10', 'SL1.7']}, (1,), 'A', {'trig': 3, 'arctan': 4, 'find_limit': 4}, points='')
def volume_exact(q, r, route):
    turn = 'The region enclosed by the curve, the $x$-axis'
    if route == 'trig':
        a, b, d = r.int(1, 4), r.int(1, 4), r.int(0, 4)
        fnm = r.choice(['sin', 'cos'])
        X = pi/(r.choice([1, 2, 4] if fnm == 'sin' else [2, 4])*b)
        bx = lin([(b, 'x')])
        U = {'sin': sp.sin(b*x), 'cos': sp.cos(b*x)}[fnm]
        q.stem = ''
        P = q.part(T(rf'<p>Show that $\{fnm}^2 §=§$.</p>', q.g('ang', b*x, bx), q.g('rhs', (1 - (1 if fnm == 'sin' else -1)*sp.cos(2*b*x))/2, rf'\frac{{1{"-" if fnm == "sin" else "+"}\cos {2*b}x}}{{2}}')), 2).proof()
        P.step(rf'$\cos {2*b}x={"1-2" + chr(92) + "sin^2 " + bx if fnm == "sin" else "2" + chr(92) + "cos^2 " + bx + "-1"}$', 'M1A1').step('rearranges to the given result', 'AG').note('Choose the version of the double angle formula that has only the function you want.')
        f = a*U + d
        V = sp.expand(sp.simplify(pi*sp.integrate(sp.expand(f**2), (x, 0, X))))
        ft = lin([(a, rf'\{fnm} {bx}'), (d, '')])
        P = q.part(T(r'<p>The region enclosed by the curve $y=§$, the coordinate axes and the line $x=§$ is rotated through $§$ radians about the $x$-axis. Hence find the exact volume of the solid formed.</p>' if d or fnm == 'cos' else r'<p>The region enclosed by the curve $y=§$, the $x$-axis and the line $x=§$ is rotated through $§$ radians about the $x$-axis. Hence find the exact volume of the solid formed.</p>', q.g('f', f, ft), q.g('X', X), q.g('full', 2*pi)), 5 if d else 4).ans('value', V, tx(V))
        if fnm == 'cos' and X == pi/(2*b) and d == 0 or fnm == 'sin' and X == pi/b and d == 0:
            pass
        P.step(rf'$\pi{INT(br(ft)+"^2" if d or a > 1 else chr(92)+fnm+"^2 "+bx, 0, tx(X))}$', '(M1)')
        c0 = R(a*a, 2) + d*d
        s2 = -1 if fnm == 'sin' else 1
        body = lin([(c0, ''), (2*a*d, rf'\{fnm} {bx}'), (s2*R(a*a, 2), rf'\cos {2*b}x')])
        anti = lin([(c0, 'x'), ((-1 if fnm == 'sin' else 1)*R(2*a*d, b), (r'\cos ' if fnm == 'sin' else r'\sin ') + bx), (s2*R(a*a, 4*b), rf'\sin {2*b}x')])
        if d:
            P.step(rf'$=\pi{INT(br(body), 0, tx(X))}$', 'A1')
        P.step(rf'$=\pi\left[{anti}\right]_0^{{{tx(X)}}}$', 'A2' if d else 'A2').step(f'$={tx(V)}$', 'A1').note('Square the whole function first. Then use part (a) to replace the square, because it cannot be integrated as it stands.')
        need(a*a < 17 and len(tx(V)) < 60)
    elif route == 'arctan':
        a = r.choice([sp.Integer(v) for v in range(1, 7)] + [sp.sqrt(3), sp.sqrt(2)])
        h, d = r.int(1, 6), r.choice([1, 1, 4, 9])
        c = r.choice([sp.Integer(1), sp.sqrt(3), 1/sp.sqrt(3)])
        sd = math.isqrt(d)
        X = sp.nsimplify(a*c/sd)
        need(d == 1 or (a.is_integer and math.gcd(int(a), sd) == 1))
        a2 = a**2
        den = lin([(d, 'x^2'), (a2, '')])
        q.stem = T(rf'<p>Consider the curve $y=§$, for $x\in\mathbb{{R}}$.</p>', q.g('f', h/sp.sqrt(d*x**2 + a2), fr(h, rf'\sqrt{{{den}}}')))
        P = q.part('<p>Show that the curve has a maximum point on the $y$-axis, and find the maximum value of $y$.</p>', 2).ans('value', h/a, tx(h/a)).step(rf'${den}\geq{tx(a2)}$, and it has its least value only when $x=0$, so $y$ is greatest there', 'R1').step(f'maximum value ${tx(h/a)}$', 'A1').alt('Using the derivative').step(rf'${dy}=-\frac{{{h*d}x}}{{{br(den)}^{{3/2}}}}$, which is positive for $x{LT}0$, zero at $x=0$ and negative for $x{GT}0$', 'R1').step(f'maximum value ${tx(h/a)}$', 'A1').note('A fraction with a fixed top is greatest when its denominator is least.')
        V = sp.nsimplify(pi*h**2*sp.atan(c)/(a*sd))
        P = q.part(T(r'<p>The region enclosed by the curve, the coordinate axes and the line $x=§$ is rotated through $§$ radians about the $x$-axis. Find the exact volume of the solid formed.</p>', q.g('X', X), q.g('full', 2*pi)), 5).ans('value', V, tx(V))
        ins = 'x' if d == 1 else f'{sd}x'
        P.step(rf'$\pi{INT(fr(h*h, den), 0, tx(X))}$', 'M1A1').step(rf'$=\pi\left[{tx(h*h/(a*sd)) if h*h/(a*sd) != 1 else ""}\arctan{br(fr(ins, tx(a)) if a != 1 else ins)}\right]_0^{{{tx(X)}}}$', 'A1A1').step(f'$={tx(V)}$', 'A1').slip(V/pi, 'The formula for the volume has a factor of π.').note('Squaring removes the root. Compare what is left with the standard integral that gives arctan.' + (' Divide by the coefficient of x as well.' if d > 1 else ''))
    else:
        a, b = r.int(1, 4), r.int(1, 6)
        N = r.int(2, 9)
        kind = r.choice(['exp', 'recip'])
        if kind == 'exp':
            f, ft = b*sp.exp(a*x), lin([(b, EX(lin([(a, 'x')])))])
            V = sp.nsimplify(pi*b*b*R(N*N-1, 2*a))
            ans, step = sp.log(N)/a, rf'{EX(f"{2*a}k")}={N*N}'
            anti = lin([(R(b*b, 2*a), EX(f'{2*a}x'))])
            ist = lin([(b*b, EX(f'{2*a}x'))])
            hint = 'Square the function first. The powers of e multiply, so the index doubles.'
            low = rf'{EX(f"{2*a}k")}-1={tx(R(V/pi)*2*a/(b*b))}'
        else:
            f, ft = b/sp.sqrt(a*x+1), fr(b, rf'\sqrt{{{L1(a, 1)}}}')
            V = pi*b*b*sp.log(N)/a
            ans, step = R(N-1, a), f'{a if a > 1 else ""}k+1={N}'
            anti = lin([(R(b*b, a), rf'\ln\left({L1(a, 1)}\right)')])
            ist = fr(b*b, L1(a, 1))
            hint = 'Squaring removes the root, and the integral of 1 over a linear function is a logarithm.'
            low = rf'\ln\left({L1(a, 1, "k")}\right)=\ln {N}'
        q.stem = T(r'<p>The region enclosed by the curve $y=§$, the coordinate axes and the line $x=k$, where $k&gt;0$, is rotated through $§$ radians about the $x$-axis.</p>', q.g('f', f, ft), q.g('full', 2*pi))
        Vk = pi*sp.integrate(sp.powsimp(sp.expand(f**2)), (x, 0, k))
        Vk = pi*(R(b*b, 2*a)*(sp.exp(2*a*k)-1)) if kind == 'exp' else pi*R(b*b, a)*sp.log(a*k+1)
        vt = (lin([(pi*R(b*b, 2*a), br(EX(f'{2*a}k') + '-1'))]) if kind == 'exp' else lin([(pi*R(b*b, a), rf'\ln\left({L1(a, 1, "k")}\right)')]))
        P = q.part('<p>Find an expression for the volume of the solid formed, in terms of $k$.</p>', 4).ans('expr', Vk, vt)
        P.step(rf'$\pi{INT(ist, 0, "k")}$', 'M1A1').step(rf'$=\pi\left[{anti}\right]_0^k$', 'A1').step(f'$={vt}$', 'A1').note(hint)
        P = q.part(T('<p>Given that the volume is $§$, find the exact value of $k$.</p>', q.g('V', V)), 2).ans('value', ans, f'k={tx(ans)}').step(f'${low}$', '(M1)').step(f'$k={tx(ans)}$', 'A1').note('Put your expression equal to the given volume and simplify before you take logarithms or exponentials.')


@family('calc.de_exact', 'Differential equations solved exactly', {'separable': ['AHL5.18', 'SL5.10', 'AHL5.15'], 'homogeneous': ['AHL5.18', 'SL5.10'], 'factor': ['AHL5.18', 'SL5.6']}, (1,), 'A', {'separable': 4, 'homogeneous': 5, 'factor': 4}, points='')
def de_exact(q, r, route):
    if route == 'separable':
        kind = r.choice(['trig', 'square', 'poly'])
        if kind == 'trig':
            a, y0 = r.int(1, 6), r.int(1, 6)
            rhs, rt = a*y*sp.cos(x), lin([(a, r'y\cos x')])
            sol, st = y0*sp.exp(a*sp.sin(x)), lin([(y0, EX(lin([(a, r'\sin x')])))])
            sep, L_, R_ = rf'{INT(fr(1, "y"), v="y")}={INT(lin([(a, chr(92)+"cos x")]))}', r'\ln|y|', lin([(a, r'\sin x')])
            c = rf'\ln {y0}' if y0 > 1 else '0'
            x1 = r.choice([pi/6, pi/2])
            dom = r'x\in\mathbb{R}'
        elif kind == 'square':
            a, y0 = r.int(1, 5), r.int(1, 4)
            rhs, rt = a*(1 + y**2/y0**2), None
            b = y0
            rhs, rt = a*(y**2 + b*b), lin([(a, br(f'y^2+{b*b}'))])
            sol, st = b*sp.tan(a*b*x), lin([(b, rf'\tan {lin([(a*b, "x")])}')])
            sep, L_, R_ = rf'{INT(fr(1, f"y^2+{b*b}"), v="y")}={INT(tx(a))}', (r'\arctan y' if b == 1 else rf'\frac{{1}}{{{b}}}\arctan\left(\frac{{y}}{{{b}}}\right)'), lin([(a, 'x')])
            c, y0 = '0', 0
            x1 = pi/(a*b*r.choice([3, 4, 6]))
            dom = rf'0\leq x{LT}{tx(pi/(2*a*b))}'
        else:
            a, y0 = r.int(1, 4), R(1, r.int(1, 5))
            m = r.int(1, 2)
            rhs, rt = -a*(m+1)*x**m*y**2, lin([(-a*(m+1), ('x' if m == 1 else 'x^2') + 'y^2')])
            K = 1/y0
            sol, st = 1/(a*x**(m+1) + K), fr(1, lin([(a, f'x^{m+1}'), (K, '')]))
            sep, L_, R_ = rf'{INT(fr(1, "y^2"), v="y")}={INT(lin([(-a*(m+1), "x" if m == 1 else "x^2")]))}', r'-\frac{1}{y}', lin([(-a, f'x^{m+1}')])
            c = tx(-K)
            x1 = sp.Integer(r.int(1, 2))
            dom = r'x\geq0'
        q.stem = T(rf'<p>The curve $y=f(x)$ satisfies the differential equation ${Dy}=§$, for ${html(dom)}$. The curve passes through the point $\left(0,\,§\right)$.</p>', q.g('F', rhs, rt), q.g('y0', y0))
        P = q.part('<p>Solve the differential equation. Give your answer in the form $y=f(x)$.</p>', 5).ans('expr', sol, 'y=' + st)
        P.step(f'attempt to separate the variables: &nbsp; ${sep}$', 'M1').step(f'${L_}={R_}+C$', 'A1A1').step(rf'uses $x=0$, $y={tx(y0)}$ to find $C={c}$', 'M1').step(f'$y={st}$', 'A1').note('Put every y on one side and every x on the other. Find the constant as soon as you have integrated.')
        v = sp.nsimplify(sol.subs(x, x1))
        P = q.part(T('<p>Hence find the exact value of $f\\left(§\\right)$.</p>', q.g('x1', x1, br(tx(x1)) if False else tx(x1))), 1).ans('value', v, tx(v)).step(f'${tx(v)}$', 'A1').note('Substitute into your answer to part (a).')
    elif route == 'homogeneous':
        kind = r.choice(['log', 'quad', 'arctan'])
        x1, a = sp.Integer(1), r.int(1, 6)
        if kind == 'log':
            y1 = r.int(1, 6)
            F, Ft = y/x + a*x/y, rf'\frac{{y}}{{x}}+\frac{{{lin([(a, "x")])}}}{{y}}'
            G, Gt = a/t, fr(a, 'v')
            ig, res = rf'{INT("v", v="v")}={INT(fr(a, "x"))}', rf'\frac{{v^2}}{{2}}={cf(a)}\ln x+C'
            sol = x*sp.sqrt(2*a*sp.log(x) + y1**2)
            st = rf'x\sqrt{{{2*a}\ln x+{y1**2}}}'
            c = tx(R(y1**2, 2))
        elif kind == 'quad':
            y1 = R(1, r.int(1, 6))
            F, Ft = y/x + a*y**2/x**2, rf'\frac{{y}}{{x}}+\frac{{{lin([(a, "y^2")])}}}{{x^2}}'
            G, Gt = a*t**2, lin([(a, 'v^2')])
            ig, res = rf'{INT(fr(1, "v^2"), v="v")}={INT(fr(a, "x"))}', rf'-\frac{{1}}{{v}}={cf(a)}\ln x+C'
            sol = x/(1/y1 - a*sp.log(x))
            st = fr('x', lin([(1/y1, ''), (-a, r'\ln x')]))
            c = tx(-1/y1)
        else:
            y1 = r.choice([0, 1])
            m = r.int(1, 4)
            F, Ft = y/x + m*(1 + y**2/x**2), rf'\frac{{y}}{{x}}+{br(r"1+" + fr("y^2", "x^2")) if m == 1 else str(m) + br(r"1+" + fr("y^2", "x^2"))}'
            G, Gt = m*(1+t**2), lin([(m, br('1+v^2'))])
            ig, res = rf'{INT(fr(1, "1+v^2"), v="v")}={INT(fr(m, "x"))}', rf'\arctan v={cf(m)}\ln x+C'
            sol = x*sp.tan(m*sp.log(x) + (pi/4 if y1 else 0))
            st = rf'x\tan\left({cf(m)}\ln x{"+" + tx(pi/4) if y1 else ""}\right)'
            c = tx(pi/4) if y1 else '0'
        q.stem = T(rf'<p>Consider the differential equation ${Dy}=§$, for values of $x$ near $1$, where $y=§$ when $x=1$.</p>', q.g('F', F, Ft), q.g('y1', y1))
        P = q.part(rf'<p>Use the substitution $y=vx$ to show that $x{r"\dfrac{\mathrm{d}v}{\mathrm{d}x}"}=' + q.g('G', G.subs(t, sp.Symbol('v')), Gt) + '$.</p>', 3).proof()
        P.step(rf'${dy}=v+x\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}$', 'A1').step('substitutes for $y$ and its derivative in the equation', 'M1').step(rf'$v+x\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}=v+{Gt}$', 'A1').step('given result', 'AG').note('Differentiate y = vx with the product rule. Then replace every y/x by v.')
        P = q.part('<p>Hence solve the differential equation. Give $y$ in terms of $x$.</p>', 5).ans('expr', sol, 'y=' + st)
        P.step(f'attempt to separate the variables: &nbsp; ${ig}$', 'M1').step(f'${res}$', 'A1').step(f'uses $x=1$, $v={tx(y1)}$ to find $C={c}$', 'M1A1').step(f'$y={st}$', 'A1').note('Separate v and x, integrate, and find the constant. Remember to change v back to y/x at the end.')
    else:
        kind = r.choice(['power', 'power', 'cos'])
        if kind == 'power':
            m, p, a, y1 = r.int(1, 4), r.int(0, 3), r.int(1, 9), r.nz(-5, 6)
            q0 = R(a, m+p+1)
            Pt, Qt = fr(m, 'x'), lin([(a, {0: '', 1: 'x'}.get(p, f'x^{p}'))]) if p else str(a)
            PP, QQ = m/x, a*x**p
            ift = 'x' if m == 1 else f'x^{m}'
            c = y1 - q0
            need(c != 0 and q0.q <= 4)
            sol = q0*x**(p+1) + c/x**m
            st = lin([(q0, 'x' if p == 0 else f'x^{p+1}')]) + ('+' if c > 0 else '-') + (fr(abs(c), ift) if c.q == 1 else fr(abs(c).p, (str(c.q) + ift)))
            q.stem = T(rf'<p>Consider the differential equation ${Dy}+§y=§$, for $x&gt;0$, where $y=§$ when $x=1$.</p>', q.g('P', PP, Pt), q.g('Q', QQ, Qt), q.g('y1', y1))
            why = rf'{EX(INT(Pt))}={EX(lin([(m, chr(92)+"ln x")]))}={ift}'
            eq, res = rf'\frac{{\mathrm{{d}}}}{{\mathrm{{d}}x}}\left({ift}y\right)={lin([(a, "x" if m+p == 1 else f"x^{m+p}")])}', rf'{ift}y={lin([(q0, f"x^{m+p+1}")])}+C'
            sub = f'$x=1$, $y={y1}$'
            I_, It = x**m, ift
        else:
            a, y1 = r.int(1, 8), r.nz(-4, 6)
            sgn = 1
            PP, Pt, QQ, Qt = sp.tan(x), r'\tan x', a*sp.cos(x)**2, lin([(a, r'\cos^2 x')])
            sol, st = sp.cos(x)*(a*sp.sin(x) + y1), rf'\cos x\left({lin([(a, chr(92)+"sin x"), (y1, "")])}\right)'
            q.stem = T(rf'<p>Consider the differential equation ${Dy}+y\,§=§$, for $0\leq x&lt;§$, where $y=§$ when $x=0$.</p>', q.g('P', PP, Pt), q.g('Q', QQ, Qt), q.g('X', pi/2), q.g('y1', y1))
            why = rf'{EX(INT(Pt))}={EX("-" + chr(92) + "ln(" + chr(92) + "cos x)")}=\sec x'
            eq, res = rf'\frac{{\mathrm{{d}}}}{{\mathrm{{d}}x}}\left(y\sec x\right)={lin([(a, chr(92)+"cos x")])}', rf'y\sec x={lin([(a, chr(92)+"sin x")])}+C'
            c, sub = y1, f'$x=0$, $y={y1}$'
            I_, It = sp.sec(x), r'\sec x'
        P = q.part(f'<p>Show that ${It}$ is an integrating factor for this differential equation.</p>'.replace('^2', '^{' + S('2') + '}').replace('^3', '^{' + S('3') + '}').replace('^4', '^{' + S('4') + '}'), 2).proof()
        P.step(rf'${EX(INT(Pt))}$', 'M1').step(f'${why}$', 'A1' if kind == 'power' else 'A1').step('given result', 'AG').note('The integrating factor is e to the power of the integral of the coefficient of y. Then use the laws of logarithms.')
        P = q.part('<p>Hence solve the differential equation. Give $y$ in terms of $x$.</p>', 5).ans('expr', sol, 'y=' + st)
        P.step(f'${eq}$', 'M1A1').step(f'${res}$', 'A1').step(f'uses {sub} to find $C={tx(c)}$', 'M1').step(f'$y={st}$', 'A1').note('Multiply every term by the integrating factor. The left side becomes the derivative of a product. Divide by the factor only after you have found C.')


html = lambda s: s


@family('trig.identities', 'Trigonometric identities', {'double_angle': ['AHL3.10', 'SL3.6', 'SL3.5'], 'shifted': ['AHL3.10', 'SL3.8', 'SL3.5'], 'reciprocal': ['AHL3.9', 'SL3.8', 'SL2.7']}, (1,), 'A', {'double_angle': 4, 'shifted': 3, 'reciprocal': 3}, points='')
def trig_identities(q, r, route):
    if route == 'double_angle':
        a = r.int(1, 6)
        kind = r.choice(['tan', 'cot', 'sum'])
        ax, bx = lin([(a, 'x')]), lin([(2*a, 'x')])
        th, tn = r.choice([(pi/8, pi/4), (pi/12, pi/6)])
        s2, c2 = rf'\sin {bx}', rf'\cos {bx}'
        X = th/a
        if kind == 'tan':
            L, Lt, G, Gt = (1-sp.cos(2*a*x))/sp.sin(2*a*x), fr('1-'+c2, s2), sp.tan(a*x), rf'\tan {ax}'
            num, v = rf'1-\left(1-2\sin^2 {ax}\right)', sp.tan(th)
        elif kind == 'cot':
            L, Lt, G, Gt = (1+sp.cos(2*a*x))/sp.sin(2*a*x), fr('1+'+c2, s2), sp.cot(a*x), rf'\cot {ax}'
            num, v = rf'1+\left(2\cos^2 {ax}-1\right)', sp.cot(th)
        else:
            L, Lt, G, Gt = sp.tan(a*x) + sp.cot(a*x), rf'\tan {ax}+\cot {ax}', 2*sp.csc(2*a*x), rf'2\operatorname{{cosec}} {bx}'
            th = r.choice([pi/12, pi/8])
            X, v = th/a, sp.csc(2*th)*2
        v = sp.sqrtdenest(sp.radsimp(sp.simplify(v.rewrite(sp.sqrt)))) if False else {('tan', pi/8): sp.sqrt(2)-1, ('tan', pi/12): 2-sp.sqrt(3), ('cot', pi/8): sp.sqrt(2)+1, ('cot', pi/12): 2+sp.sqrt(3), ('sum', pi/8): 2*sp.sqrt(2), ('sum', pi/12): sp.Integer(4)}[kind, th]
        q.stem = ''
        P = q.part(T(rf'<p>Show that $§=§$, for $0&lt;x&lt;§$.</p>', q.g('L', L, Lt), q.g('G', G, Gt), q.g('X0', pi/(2*a))), 3).proof()
        if kind != 'sum':
            P.step('attempt to use a double angle formula in the numerator or in the denominator', 'M1').step(rf'$\frac{{{num}}}{{2\sin {ax}\cos {ax}}}$', 'A1').step(rf'$=\frac{{2\{"sin" if kind == "tan" else "cos"}^2 {ax}}}{{2\sin {ax}\cos {ax}}}$', 'A1').step(f'$={Gt}$', 'AG').note('Choose the version of cos 2θ that removes the 1. Then cancel the common factor.')
        else:
            P.step(rf'$\frac{{\sin {ax}}}{{\cos {ax}}}+\frac{{\cos {ax}}}{{\sin {ax}}}=\frac{{\sin^2 {ax}+\cos^2 {ax}}}{{\sin {ax}\cos {ax}}}$', 'M1A1').step(rf'$=\frac{{1}}{{\frac{{1}}{{2}}\sin {bx}}}$', 'A1').step(f'$={Gt}$', 'AG').note('Write everything with sine and cosine and use one common denominator.')
        fe = {'tan': rf'\tan {tx(th)}', 'cot': rf'\cot {tx(th)}', 'sum': rf'\tan {tx(th)}+\cot {tx(th)}'}[kind]
        ge = {'tan': sp.tan(th, evaluate=False), 'cot': sp.cot(th, evaluate=False), 'sum': sp.tan(th, evaluate=False) + sp.cot(th, evaluate=False)}[kind]
        P = q.part(T(f'<p>Hence find the exact value of $§$. Give your answer in its simplest form.</p>', q.g('E', ge, fe)), 3).ans('value', v, tx(v))
        d = 2*th
        if kind == 'sum':
            P.step(rf'$2\operatorname{{cosec}} {tx(d)}$', 'M1').step(rf'$=\frac{{2}}{{{tx(sp.sin(d))}}}$', 'A1').step(f'$={tx(v)}$', 'A1').note('Match the angle with the identity. The doubled angle has exact values.')
        else:
            P.step(rf'$\frac{{1{"-" if kind == "tan" else "+"}\cos {tx(d)}}}{{\sin {tx(d)}}}$', 'M1').step(rf'$=\frac{{1{"-" if kind == "tan" else "+"}{tx(sp.cos(d))}}}{{{tx(sp.sin(d))}}}$', 'A1').step(f'$={tx(v)}$', 'A1').note('Match the angle with the identity: the doubled angle has exact values. Then rationalise the denominator.')
    elif route == 'shifted':
        al, be = r.sample([pi/6, pi/4, pi/3], 2)
        c = r.choice([sp.Integer(1), sp.Integer(2), sp.Integer(3), sp.Integer(4), sp.sqrt(2), sp.sqrt(3), 2*sp.sqrt(3), 2*sp.sqrt(2)])
        kind = r.choice([1, -1])
        need(not (kind > 0 and al + be == pi/2))
        A = sp.cos(al) - c*kind*sp.sin(be)
        B = c*sp.cos(be) - sp.sin(al)
        need(A != 0 and B != 0)
        v = sp.radsimp(sp.nsimplify(B/A))
        v = sp.expand(sp.radsimp(v))
        need(len(tx(v)) < 40 and sp.count_ops(v) < 9)
        L, Rr = sp.sin(x+al), c*sp.cos(x - kind*be)
        Lt, Rt = rf'\sin\left(x+{tx(al)}\right)', lin([(c, rf'\cos\left(x{"-" if kind > 0 else "+"}{tx(be)}\right)')])
        q.stem = T('<p>It is given that $§=§$.</p>', q.g('L', L, Lt), q.g('Rr', Rr, Rt))
        P = q.part(r'<p>Find the exact value of $\tan x$. Give your answer with a rational denominator.</p>', 5).ans('value', v, rf'\tan x={tx(v)}')
        s1, c1, s2, c2 = sp.sin(al), sp.cos(al), sp.sin(be), sp.cos(be)
        P.step('attempt to use the compound angle formulae', 'M1').step(rf'${lin([(c1, chr(92)+"sin x"), (s1, chr(92)+"cos x")])}={lin([(c*c2, chr(92)+"cos x"), (c*kind*s2, chr(92)+"sin x")])}$', 'A1A1').step(r'attempt to divide by $\cos x$ and collect terms', 'M1').step(rf'$\tan x={tx(v)}$', 'A1').note('Expand both sides, put the exact values in, and divide by cos x so that only tan x is left.')
        w = sp.radsimp(sp.expand(sp.radsimp(1 + v**2)))
        w = sp.expand(w)
        P = q.part(r'<p>Hence find the exact value of $\sec^{' + S('2') + '}x$.</p>', 2).ans('value', w, tx(w)).step(r'$\sec^2 x=1+\tan^2 x$', 'M1').step(f'$={tx(w)}$', 'A1').note('Use the identity that links sec and tan. There is no need to find x.')
        need(len(tx(w)) < 45)
    else:
        s1 = r.choice([sp.Integer(2), sp.Integer(-2), sp.Integer(1), sp.Integer(-1)])
        s2 = r.choice([R(1, 2), R(-1, 2), R(1, 3), R(-2, 3), R(3, 4), R(2, 3), sp.Integer(1), sp.Integer(-1), sp.Integer(2), sp.Integer(-2)])
        need(s1 != s2)
        kind = r.choice(['sec', 'csc'])
        a = s2.q*r.choice([1, 1, 2])
        b, c = -a*(s1+s2), a*s1*s2 + a
        need(b != 0)
        U, Ut, V_, Vt = (sp.sec(x), r'\sec x', sp.tan(x), r'\tan^2 x') if kind == 'sec' else (sp.csc(x), r'\operatorname{cosec} x', sp.cot(x), r'\cot^2 x')
        q.stem = ''
        lhs, rhsn = lin([(a, Vt), (b, Ut), (c, '')]), 0
        quad = lin([(a, Ut.replace(' x', '') + '^2 x'), (b, Ut), (c-a, '')])
        P = q.part(T('<p>Show that the equation $§=0$ can be written as $§=0$.</p>', q.g('L', a*V_**2 + b*U + c, lhs), q.g('Q', a*U**2 + b*U + c-a, quad)), 1).proof()
        idn = r'\tan^2 x=\sec^2 x-1' if kind == 'sec' else r'\cot^2 x=\operatorname{cosec}^2 x-1'
        P.step(rf'uses ${idn}$ to get ${lin([(a, br(idn.split("=")[1])), (b, Ut), (c, "")])}=0$', 'A1').step('given result', 'AG').note('Use the identity to leave only one function in the equation.')
        ok = [s for s in (s1, s2) if abs(s) >= 1]
        bad = [s for s in (s1, s2) if abs(s) < 1]
        sols = sorted(set(sum([[z for z in (sp.solveset((sp.cos(x) if kind == 'sec' else sp.sin(x)) - 1/s, x, sp.Interval(0, 2*pi)))] for s in ok], [])), key=float)
        P = q.part(T(r'<p>Hence solve the equation $§=0$, for $0\leq x\leq§$.</p>', q.g('L', a*V_**2 + b*U + c, lhs), q.g('X', 2*pi)), 5)
        need(2 <= len(sols) <= 4)
        zt = r',\;'.join(f'x={tx(s)}' for s in sols)
        P.ans('set', sols, zt).step(f'attempt to factorise or use the quadratic formula', 'M1').step(rf'${Ut}={tx(s1)}$ or ${Ut}={tx(s2)}$', 'A1', (a*s1**2 + b*s1 + c-a, 0), (a*s2**2 + b*s2 + c-a, 0))
        inv = r'\cos x' if kind == 'sec' else r'\sin x'
        if bad:
            P.step(rf'${Ut}={tx(bad[0])}$ has no solutions, because ${inv}={tx(1/bad[0])}$ is not possible', 'R1').step(rf'${inv}={tx(1/ok[0])}$', '(A1)').step(f'${zt}$', 'A1')
        else:
            P.step(rf'${inv}={tx(1/s1)}$ or ${inv}={tx(1/s2)}$', 'A1').step(f'${zt}$', 'A2')
        P.note('Solve the quadratic first. Then turn each value upside down to get a sine or a cosine, and check that it is between −1 and 1.')


@family('stat.exact_models', 'Normal and binomial distributions without a calculator', {'symmetry': ['SL4.9', 'SL4.11'], 'two_normals': ['SL4.12', 'SL4.9'], 'binomial': ['SL4.8', 'SL2.7', 'SL4.7']}, (1,), 'A', {'symmetry': 2, 'two_normals': 3, 'binomial': 3}, points='')
def exact_models(q, r, route):
    Pr = r'\mathrm{P}'
    dc = lambda v: tx(v) if v.q == 1 else str(float(v))
    if route == 'symmetry':
        what, unit, mu, sd = r.choice([('masses, $X$ grams, of the oranges in a shop', 'grams', r.int(12, 24)*10, r.int(6, 25)), ('times, $X$ minutes, that a bus takes for a journey', 'minutes', r.int(25, 60), r.int(3, 8)), ('lengths, $X$ mm, of the leaves on a plant', 'mm', r.int(40, 95), r.int(4, 12)), ('marks, $X$, of the students in a test', 'marks', r.int(50, 70), r.int(5, 12))])
        d = r.int(max(2, sd//3), 2*sd)
        p = R(r.int(4, 40), 100)
        z = sp.N(-sp.Rational(d, sd))
        p = R(round(float((1 + math.erf(-d/sd/math.sqrt(2)))/2)*100), 100)
        need(R(4, 100) <= p <= R(40, 100))
        lo, hi = mu-d, mu+d
        q.stem = T(rf'<p>The § are normally distributed with mean $§$. It is given that ${Pr}(X&lt;§)=§$.</p>', what, q.g('mu', mu), q.g('lo', lo), q.g('p', p, dc(p)))
        P = q.part(T(rf'<p>Find ${Pr}(§&lt;X&lt;§)$.</p>', q.g('lo', lo), q.g('hi', hi)), 2).ans('value', 1-2*p, dc(1-2*p)).step(rf'recognises that ${Pr}(X{GT}{hi})={dc(p)}$, by symmetry about the mean', '(M1)', (2*mu, lo+hi)).step(f'${dc(1-2*p)}$', 'A1').slip(1-p, 'Two equal tails must be removed, not one.').note('The two values are the same distance from the mean, so the two tails are equal. Draw the curve and shade it.')
        P = q.part(T(rf'<p>One value of $X$ is chosen at random. Given that it is greater than $§$, find the probability that it is less than $§$.</p>', q.g('lo', lo), q.g('hi', hi)), 2)
        v = (1-2*p)/(1-p)
        P.ans('value', v, tx(v)).step(rf'$\frac{{{Pr}({lo}{LT}X{LT}{hi})}}{{{Pr}(X{GT}{lo})}}=\frac{{{dc(1-2*p)}}}{{{dc(1-p)}}}$', 'M1', ((1-2*p)/(1-p), v)).step(f'$={tx(v)}$', 'A1').note('This is a conditional probability. Divide by the probability of what you already know.')
        N = r.choice([50, 100, 200, 300, 500])
        need((N*(R(1, 2)-p)).q == 1)
        w = R(1, 2) - p
        P = q.part(T(rf'<p>Find the expected number of values between $§$ and $§$ in a random sample of $§$ values.</p>', q.g('lo', lo), q.g('mu', mu), q.g('N', N)), 2).ans('value', N*w).step(rf'${Pr}({lo}{LT}X{LT}{mu})=0.5-{dc(p)}={dc(w)}$', '(A1)').step(f'${N}\\times{dc(w)}={tx(N*w)}$', 'A1').note('Half of the values are below the mean. Subtract the tail, and multiply by the size of the sample.')
    elif route == 'two_normals':
        a = R(r.choice([1, 1, 2, 3]), r.choice([1, 2]))
        m1, s1 = r.int(20, 90), r.int(2, 12)
        s2, m2 = r.int(2, 12), r.int(20, 90)
        need(s1 != s2 and m1 != m2 and (a*s1).q == 1 and (a*s2).q == 1)
        A, B = m1 + a*s1, m2 - a*s2
        q.stem = T(rf'<p>The random variables $X$ and $Y$ are normally distributed. $X$ has mean $§$ and standard deviation $§$. $Y$ has mean $§$ and standard deviation $\sigma$. It is given that ${Pr}(X&gt;§)={Pr}(Y&lt;§)$.</p>', q.g('m1', m1), q.g('s1', s1), q.g('m2', m2), q.g('A', A), q.g('B', B))
        P = q.part(T('<p>Find the number of standard deviations between the value $§$ and the mean of $X$.</p>', q.g('A', A)), 2).ans('value', a, tx(a)).step(rf'$\frac{{{A}-{m1}}}{{{s1}}}$', 'M1').step(f'$={tx(a)}$', 'A1').note('Standardise: subtract the mean and divide by the standard deviation.')
        P = q.part(r'<p>Hence find the value of $\sigma$.</p>', 3).ans('value', sp.Integer(s2), rf'\sigma={s2}').step(rf'recognises that ${B}$ is ${tx(a)}$ standard deviations below the mean of $Y$', 'R1').step(rf'$\frac{{{B}-{m2}}}{{\sigma}}=-{tx(a)}$', 'M1', (R(B-m2, s2), -a)).step(rf'$\sigma={s2}$', 'A1').note('An upper tail and a lower tail of the same size are the same distance from their means, on opposite sides.')
        c = r.nz(-2, 2)
        v = m1 + c*s1
        w = m2 + c*s2
        P = q.part(T(rf'<p>Find the value of $b$ for which ${Pr}(Y&lt;b)={Pr}(X&lt;§)$.</p>', q.g('v', v)), 2).ans('value', sp.Integer(w), f'b={w}').step(rf'$\frac{{b-{m2}}}{{{s2}}}=\frac{{{v}-{m1}}}{{{s1}}}={c}$', 'M1', (R(w-m2, s2), R(v-m1, s1))).step(f'$b={w}$', 'A1').note('Equal probabilities on the same side mean equal standardised values.')
        need(c != a and c != -a)
    else:
        N, j = r.choice([(4, 1), (5, 1), (5, 2), (6, 2), (3, 1), (6, 1), (4, 2)])
        p = R(r.int(1, 5), r.int(3, 7))
        need(p < 1 and p.q > 2 and p.q**N < 20000)
        m = sp.binomial(N, j)*(1-p)/(sp.binomial(N, j+1)*p)
        need(m.q <= 3 and m != 1 and m < 13)
        ctx = r.choice(['A biased coin is tossed §. The probability of a head on each toss is $p$, where $0&lt;p&lt;1$. Let $X$ be the number of heads.', 'A player takes § at a target. The probability of a hit on each shot is $p$, where $0&lt;p&lt;1$, and all the shots are independent. Let $X$ be the number of hits.'])
        nt = q.g('N', N)
        q.stem = T('<p>' + ctx + rf' It is given that ${Pr}(X=§)=§{Pr}(X=§)$.</p>', (f'${nt}$ times' if 'coin' in ctx else f'${nt}$ shots'), q.g('j', j), q.g('m', m, tx(m)), q.g('j1', j+1))
        bn = lambda i: rf'\binom{{{N}}}{{{i}}}p^{{{i}}}(1-p)^{{{N-i}}}'.replace('p^{1}', 'p').replace('(1-p)^{1}', '(1-p)').replace('(1-p)^{0}', '')
        P = q.part('<p>Find the value of $p$.</p>', 4).ans('value', p, f'p={tx(p)}')
        cj, cj1 = sp.binomial(N, j), m*sp.binomial(N, j+1)
        P.step(f'${bn(j)}={tx(m)}\\times{bn(j+1)}$', 'M1A1').step(f'attempt to divide by the common factors &nbsp; $\\left({cj}(1-p)={tx(cj1)}p\\right)$', 'M1', (cj*(1-p), cj1*p)).step(f'$p={tx(p)}$', 'A1').note('Write both binomial probabilities, then cancel every common power of p and of 1 − p. Neither is zero.')
        v = N*p
        P = q.part('<p>Hence find the expected value of $X$ and the variance of $X$.</p>', 2).ans('tuple', (v, v*(1-p)), rf'\mathrm{{E}}(X)={tx(v)},\;\mathrm{{Var}}(X)={tx(v*(1-p))}', names=('E(X)', 'Var(X)')).step(rf'$\mathrm{{E}}(X)={tx(v)},\;\mathrm{{Var}}(X)={tx(v*(1-p))}$', 'A1A1', (N*p, v)).note('The formulae for the mean and variance of a binomial distribution are in the formula booklet.')


@family('func.polynomials_exact', 'Polynomials: factors, remainders and roots', {'factor_and_remainder': ['AHL2.12', 'AHL1.16'], 'touching': ['AHL2.12', 'SL2.4', 'AHL2.15'], 'new_equation': ['AHL2.12', 'SL2.7']}, (1,), 'A', {'factor_and_remainder': 3, 'touching': 4, 'new_equation': 4}, points='')
def polynomials_exact(q, r, route):
    if route == 'factor_and_remainder':
        r1, r2, r3, c = r.nz(-4, 4), r.nz(-5, 5), r.nz(-5, 5), r.choice([1, 2, 3])
        need(len({r1, r2, r3}) == 3 and all(abs(v) > 0 for v in (r2, r3)))
        r3 = R(r3, c)
        need(r3.q == c and r3 not in (r1, r2))
        p = sp.Poly(sp.expand(c*(x-r1)*(x-r2)*(x-r3)), x)
        c3, c2, c1, c0 = p.all_coeffs()
        h = r.nz(-3, 3, (r1, r2, r3))
        rem = p.eval(h)
        need(c2 != 0 and c1 != 0 and h != r1)
        a_, b_ = sp.symbols('a b')
        lt = lambda v: rf'{br(L1(1, -v))}'
        q.stem = T(r'<p>The polynomial $p(x)=§+ax^2+bx§$, where $a,\,b\in\mathbb{Z}$, has $§$ as a factor. When $p(x)$ is divided by $§$, the remainder is $§$.</p>', q.g('c3', c3*x**3, lin([(c3, 'x^3')])), q.g('c0', c0, signed(c0)), q.g('fac', x-r1, lt(r1)), q.g('dv', x-h, lt(h)), q.g('rem', rem))
        P = q.part('<p>Find the value of $a$ and the value of $b$.</p>', 5).ans('tuple', (c2, c1), f'a={c2},\\;b={c1}', names=('a', 'b'))
        eqn = lambda v, w: f'{lin([(v*v, "a"), (v, "b")])}={w - c3*v**3 - c0}'
        P.step(f'uses $p({r1})=0$ or $p({h})={rem}$', 'M1').step(f'${eqn(r1, 0)}$', 'A1', (c2*r1**2 + c1*r1, -c3*r1**3 - c0)).step(f'${eqn(h, rem)}$', 'A1', (c2*h*h + c1*h, rem - c3*h**3 - c0)).step('attempt to solve the two equations', 'M1').step(f'$a={c2},\\;b={c1}$', 'A1').note('A factor means that the value of p is 0 there. A remainder is the value of p at that number.')
        fl = lambda v: br(L1(v.q, -v.p))
        sr = sp.Integer(1)
        full = br(L1(1, -r1)) + br(L1(1, -r2)) + fl(r3)
        P = q.part('<p>Hence factorise $p(x)$ completely.</p>'.replace('factorise', 'find the complete factorisation of').replace('of $p(x)$ completely', 'of $p(x)$'), 3).ans('expr', c*(x-r1)*(x-r2)*(x-r3), full)
        quo = sp.Poly(sp.expand(c*(x-r2)*(x-r3)), x).all_coeffs()
        P.step(f'attempt to divide by ${L1(1, -r1)}$', 'M1').step(f'${br(L1(1, -r1))}{br(lin([(quo[0], "x^2"), (quo[1], "x"), (quo[2], "")]))}$', 'A1').step(f'${full}$', 'A1').note('Divide by the factor that you know. Then factorise the quadratic that is left.')
    elif route == 'touching':
        a, b = r.nz(-4, 4), r.nz(-7, 7)
        need(a != b and abs(2*a + b) > 1)
        p = sp.Poly(sp.expand((x-a)**2*(x-b)), x)
        _, c2, c1, c0 = p.all_coeffs()
        need(c1 != 0)
        q.stem = T(r'<p>The graph of $y=x^3§x^2+px+q$, where $p,\,q\in\mathbb{Z}$, touches the $x$-axis at the point where $x=§$.</p>', q.g('c2', c2, signed(c2)), q.g('a', a))
        P = q.part('<p>Find the other value of $x$ where the graph meets the $x$-axis.</p>', 3).ans('value', sp.Integer(b), f'x={b}').step(rf'recognises that ${a}$ is a repeated root', 'M1').step(rf'sum of the roots: ${a}+{br(a) if a < 0 else a}+\beta={-c2}$', 'A1', (2*a+b, -c2)).step(f'$x={b}$', 'A1').note('A graph that touches the axis has a repeated root there. Use the sum of the roots, and count that root twice.')
        P = q.part('<p>Find the value of $p$ and the value of $q$.</p>', 3).ans('tuple', (c1, c0), f'p={c1},\\;q={c0}', names=('p', 'q')).step(f'attempt to expand ${br(L1(1, -a))}^2{br(L1(1, -b))}$', 'M1').step(f'$p={c1},\\;q={c0}$', 'A1A1').note('You know all three roots, so write the cubic in factors and expand.')
        if b < a:
            reg, zt = [(-sp.oo, sp.Integer(b))], f'x{LT}{b}'
        else:
            reg, zt = [(-sp.oo, sp.Integer(a)), (sp.Integer(a), sp.Integer(b))], rf'x{LT}{b},\;x\neq{a}'
        P = q.part(T('<p>Hence solve the inequality $x^3§x^2+px+q&lt;0$.</p>', q.g('c2', c2, signed(c2))), 2).ans('region', reg, zt)
        P.step(f'${br(L1(1, -a))}^2{br(L1(1, -b))}{LT}0$', 'M1').step(f'${zt}$', 'A1').note('A square is never negative, so the sign comes from the other factor. Check whether the repeated root must be left out.')
    else:
        a, b, c = r.int(1, 5), r.nz(-9, 9), r.nz(-9, 9)
        need(math.gcd(a, math.gcd(b, c)) == 1 and b*b - 4*a*c != 0)
        s, p = -R(b, a), R(c, a)
        eq = lin([(a, 'x^2'), (b, 'x'), (c, '')])
        q.stem = T(r'<p>The equation $§=0$ has roots $\alpha$ and $\beta$.</p>', q.g('Q', a*x*x + b*x + c, eq))
        P = q.part(r'<p>Write down the value of $\alpha+\beta$ and the value of $\alpha\beta$.</p>', 2).ans('tuple', (s, p), rf'\alpha+\beta={tx(s)},\;\alpha\beta={tx(p)}', names=('α + β', 'αβ')).step(rf'$\alpha+\beta={tx(s)},\;\alpha\beta={tx(p)}$', 'A1A1').note('Compare with the formulae for the sum and the product of the roots.')
        v = s*s - 2*p
        P = q.part(T(r'<p>Find the value of $\alpha^2+\beta^2$.</p>'), 2).ans('value', v, tx(v)).step(r'$\left(\alpha+\beta\right)^2-2\alpha\beta$', 'M1').step(f'$={tx(v)}$', 'A1').slip(s*s, 'The square of the sum also contains 2αβ. Subtract it.').note('Expand the square of the sum and see what must be taken away.')
        kind = r.choice(['ratio', 'square', 'shift'])
        if kind == 'ratio':
            S1, P1, nm = v/p, sp.Integer(1), r'\dfrac{\alpha}{\beta}$ and $\dfrac{\beta}{\alpha}'
            w1 = rf'\frac{{\alpha^2+\beta^2}}{{\alpha\beta}}'
        elif kind == 'square':
            S1, P1, nm = v, p*p, r'\alpha^2$ and $\beta^2'
            w1 = r'\alpha^2+\beta^2'
        else:
            S1, P1, nm = v/p**2, 1/p**2, r'\dfrac{1}{\alpha^2}$ and $\dfrac{1}{\beta^2}'
            w1 = r'\frac{\alpha^2+\beta^2}{\left(\alpha\beta\right)^2}'
        L = sp.ilcm(S1.q, P1.q)
        need(L <= 100 and S1 != 0)
        Q2 = lin([(L, 'x^2'), (-L*S1, 'x'), (L*P1, '')])
        P = q.part(T(rf'<p>Hence find a quadratic equation with integer coefficients that has roots ${nm}$.</p>'), 3).ans('eqn', L*x*x - L*S1*x + L*P1, Q2 + '=0')
        P.step(rf'sum of the new roots: ${w1}={tx(S1)}$', 'M1A1').step(f'the product of the new roots is ${tx(P1)}$, so the equation is ${Q2}=0$', 'A1').step('<i>Accept any integer multiple of this equation.</i>').note('Find the sum and the product of the new roots from your earlier answers. Then multiply out the fractions.')


@family('func.log_graphs', 'Exponential and logarithmic functions', {'log_features': ['SL2.9', 'SL2.4', 'SL2.5'], 'through_points': ['SL2.9', 'SL2.4', 'SL1.7'], 'change_base': ['SL1.7', 'SL2.7', 'SL2.10']}, (1,), 'A', {'log_features': 3, 'through_points': 3, 'change_base': 4}, points='')
def log_graphs(q, r, route):
    if route == 'log_features':
        a, h, c = r.int(1, 4), r.nz(-8, 8), r.nz(-6, 6)
        need(math.gcd(a, abs(c)) in (1, a))
        f, ft = a*sp.log(x-h) + c, lin([(a, rf'\ln\left({L1(1, -h)}\right)'), (c, '')])
        q.stem = T(r'<p>The function $f$ is defined by $f(x)=§$, for $x&gt;§$.</p>', q.g('f', f, ft), q.g('h', h))
        P = q.part('<p>Write down the equation of the vertical asymptote of the graph of $f$.</p>', 1).ans('eqn', x-h, f'x={h}').step(f'$x={h}$', 'A1').note('The logarithm is not defined when its argument is 0. Give an equation, not only a number.')
        z = h + sp.exp(-R(c, a))
        zt = f'{h}+{EX(tx(-R(c, a)))}' if -R(c, a) != 1 else rf'{h}+\mathrm{{e}}'
        P = q.part('<p>Find the exact $x$-coordinate of the point where the graph of $f$ crosses the $x$-axis.</p>', 2).ans('value', z, f'x={zt}').step(rf'$\ln\left({L1(1, -h)}\right)={tx(-R(c, a))}$', 'M1').step(f'$x={zt}$', 'A1').note('Put f(x) = 0 and isolate the logarithm before you use the exponential.')
        w = sp.exp((x-c)/a) + h
        et = L1(1, -c) if a == 1 else fr(L1(1, -c), a)
        P = q.part(T(r'<p>Find an expression for $f^{-1}(x)$, and state its range.</p>'), 4).ans('expr', w, EX(et) + signed(h)).ans('region', [(sp.Integer(h), sp.oo)], rf'f^{{-1}}(x){GT}{h}')
        P.step('attempt to interchange $x$ and $y$, or to make $x$ the subject', 'M1').step(rf'$\ln\left({L1(1, -h, "y")}\right)={et}$', 'A1').step(f'$f^{{-1}}(x)={EX(et)}{signed(h)}$', 'A1').step(f'$f^{{-1}}(x){GT}{h}$', 'A1').note('Undo the operations in reverse order. The range of the inverse is the domain of f.')
    elif route == 'through_points':
        b, a, c = r.choice([sp.Integer(2), sp.Integer(3), sp.Integer(4), sp.Integer(5), R(1, 2), R(1, 3), R(2, 3), R(3, 2)]), r.nz(-6, 8), r.nz(-9, 9)
        x2 = r.int(2, 3)
        y0, y2 = a + c, a*b**x2 + c
        need(sp.Rational(y2).q == 1 and abs(y2) < 200 and y0 != 0 and y2 != 0)
        q.stem = T(r'<p>The graph of $y=a\times b^x+c$, where $b&gt;0$, has the horizontal asymptote $y=§$. It passes through the points $\left(0,\,§\right)$ and $\left(§,\,§\right)$.</p>', q.g('c', c), q.g('y0', y0), q.g('x2', x2), q.g('y2', y2))
        P = q.part('<p>Write down the value of $c$, and find the value of $a$ and the value of $b$.</p>', 4).ans('tuple', (sp.Integer(c), sp.Integer(a), b), f'c={c},\\;a={a},\\;b={tx(b)}', names=('c', 'a', 'b'))
        P.step(f'$c={c}$', 'A1').step(f'$a+{br(c) if c < 0 else c}={y0}$, so $a={a}$', 'A1', (a+c, y0)).step(rf'${a}\times b^{x2}{signed(c)}={y2}$', 'M1', (a*b**x2+c, y2)).step(f'$c={c},\\;a={a},\\;b={tx(b)}$', 'A1').note('The asymptote gives c. The point on the y-axis gives a, because b⁰ = 1. Then use the other point.')
        j = r.choice([-2, -1, 4, 5])
        need(j != x2)
        v = a*b**j + c
        need(sp.Rational(v).q <= 27 and abs(v) < 700)
        P = q.part(T('<p>Hence find the value of $y$ when $x=§$.</p>', q.g('j', j)), 1).ans('value', v, tx(v)).step(f'$y={tx(v)}$', 'A1').note('A negative power is one over the positive power.')
        rg = [(sp.Integer(c), sp.oo)] if a > 0 else [(-sp.oo, sp.Integer(c))]
        P = q.part('<p>State the range of the function.</p>', 1).ans('region', rg, f'y{GT if a > 0 else LT}{c}').step(f'$y{GT if a > 0 else LT}{c}$', 'A1').note('The graph stays on one side of its asymptote. The sign of a tells you which side.')
    else:
        b, m = r.choice([(2, 2), (3, 2), (5, 2), (2, 2), (3, 2)])
        u, w = r.int(-6, 6), r.int(1, 12)
        z1, z2 = r.int(-8, 12), r.int(-8, 12)
        need(z1 > z2)
        w = 2*u + z1 + z2
        v = u*u - z1*z2
        need(w != 0 and v != 0 and abs(w) <= 20 and abs(v) <= 80)
        good = [z for z in (z1, z2) if z + u > 0]
        need(len(good) >= 1 and z1 + u > 0 and z2 + u != 0)
        B = b**m
        a1, a2 = L1(1, u), L1(w, v)
        ar = lambda s: s if s == 'x' else br(s)
        q.stem = T(r'<p>Consider the equation $\log_{§}§=\log_{§}§$.</p>', q.g('b', b), q.g('A1', x+u, ar(a1)), q.g('B', B), q.g('A2', w*x+v, br(a2)))
        quad = lin([(1, 'x^2'), (-(z1+z2), 'x'), (z1*z2, '')])
        P = q.part(T('<p>Show that any solution of the equation satisfies $§=0$.</p>', q.g('Q', x*x - (z1+z2)*x + z1*z2, quad)), 3).proof()
        P.step(rf'$\log_{{{B}}}{br(a2)}=\frac{{\log_{{{b}}}{br(a2)}}}{{\log_{{{b}}}{B}}}=\frac{{1}}{{2}}\log_{{{b}}}{br(a2)}$', 'M1A1').step(f'${ar(a1)}^2={a2}$', 'A1').step(f'${quad}=0$', 'AG').note('Change to the smaller base, so that both logarithms have the same base. Then move the number in front into a power.')
        zt = r',\;'.join(f'x={z}' for z in good)
        P = q.part('<p>Hence solve the original equation.</p>', 3)
        P.ans(*(('set', [sp.Integer(z) for z in good]) if len(good) > 1 else ('value', sp.Integer(good[0]))), zt).step(f'solves the quadratic to get the values ${z1}$ and ${z2}$', 'A1', (z1*z1 - (z1+z2)*z1 + z1*z2, 0))
        if len(good) > 1:
            P.step(f'checks that ${a1}{GT}0$ for both values, so both are solutions', 'R1').step(f'${zt}$', 'A1')
        else:
            P.step(f'the value ${z2}$ is not a solution, because it makes ${a1}$ equal to ${z2+u}$, which is negative', 'R1').step(f'${zt}$', 'A1').slip(sp.Integer(z2), 'This value makes the argument of the first logarithm negative.')
        P.note('A logarithm needs a positive argument. Test each value in the original equation.')
