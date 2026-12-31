import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes

x, k, t, n = sp.symbols('x k t n')
R, ln, E = sp.Rational, sp.log, sp.E
oo = sp.oo
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
F_ = lambda v: mp.mpf(str(v))
LT, LE = '&lt;', r'\leq '


@family('func.inverses', 'Inverse and composite functions', {'composite': ['SL2.5', 'SL2.2'], 'self_inverse': ['AHL2.14', 'SL2.5', 'SL2.8'], 'restricted_domain': ['AHL2.14', 'SL2.5', 'SL2.6']},
        (1,), 'A', {'composite': 2, 'self_inverse': 3, 'restricted_domain': 4})
def inverses(q, r, route):
    if route == 'composite':
        a, b, c, d = r.int(1, 5), r.nz(-7, 7), r.choice([1, 1, 2, 3]), r.nz(-6, 6)
        need(a*d - b*c != 0 and sp.gcd_list([a, b, c, d]) == 1)
        f = (a*x + b)/(c*x + d)
        p, s = r.nz(-3, 3), r.nz(-6, 6)
        g = p*x + s
        need(p != 1)
        x0 = r.nz(-4, 5)
        need(c*g.subs(x, x0) + d != 0)
        K = f.subs(x, g.subs(x, x0))
        need(K.q <= 9 and abs(K.p) < 30 and K != R(a, c) and K != 0)
        ft = fr(tx(a*x+b), tx(c*x+d))
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, ft)}$, where $x\\in\\mathbb{{R}},\\;x\\neq {S(tx(R(-d, c)))}$. The function $g$ is defined by $g(x)={q.g("g", g)}$, where $x\\in\\mathbb{{R}}$.</p>'
        A = q.part(f'<p>Find $f^{{-{S("1")}}}(x)$.</p>', 3)
        nu, de = -d*x + b, c*x - a
        inv, it = nu/de, fr(tx(nu), tx(de))
        A.ans('expr', inv, it).step('attempt to interchange $x$ and $y$, or to make $x$ the subject', 'M1').step(f'$x\\left({tx(c*sp.Symbol("y")+d)}\\right)={tx(a*sp.Symbol("y")+b)}$ and collects the terms in $y$', 'A1').step(rf'$f^{{-1}}(x)={it}$', 'A1', (sp.simplify(f.subs(x, inv)), x))
        A.slip(1/f, 'You found the reciprocal, 1/f(x). The inverse function undoes f.').note('Swap x and y, multiply out, put every y term on one side and factorise.')
        B = q.part(f'<p>Solve the equation $(f\\circ g)(x)={q.g("K", K)}$.</p>', 4).ans('value', sp.Integer(x0), f'x={x0}')
        ga = inv.subs(x, K)
        inner = f'{p}\\left({"x"}\\right)' if 0 else ''
        num, den = sp.expand(a*g+b), sp.expand(c*g+d)
        B.step('attempt to form the composite function in the correct order', 'M1').step(f'$(f\\circ g)(x)={fr(tx(num), tx(den))}$', 'A1', (sp.simplify(f.subs(x, g)), num/den)).step(f'${tx(num)}={tx(K)}\\left({tx(den)}\\right)$', '(A1)', (num.subs(x, x0), K*den.subs(x, x0))).step(f'$x={x0}$', 'A1')
        gf = sp.solve(sp.together(g.subs(x, f) - K), x)
        if gf and gf[0] != x0:
            B.slip(gf[0], 'You worked out g(f(x)). In (f ∘ g)(x), g is applied first.')
        B.slip(ga, 'That is the value of g(x). You still need to solve for x.')
        B.note('(f ∘ g)(x) = f(g(x)): put g inside f. A quick way is to find the value g(x) must take, then solve for x.')
    elif route == 'self_inverse':
        a, b = r.nz(-5, 5), r.nz(-9, 9)
        need(a*a + b != 0)
        kv = -a
        f = (a*x + b)/(x + k)
        ft = fr(tx(a*x+b), 'x+k')
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, ft)}$, where $x\\in\\mathbb{{R}},\\;x\\neq -k$, and $k$ is a constant with $k\\neq {S(tx(R(b, a)))}$.</p>'
        need(kv != R(b, a))
        it = fr(f'{b}-kx', f'x{signed(-a)}')
        A = q.part(f'<p>Find $f^{{-{S("1")}}}(x)$ in terms of $k$ and $x$.</p>', 3).ans('expr', (b - k*x)/(x - a), it)
        A.step('attempt to interchange $x$ and $y$, or to make $x$ the subject', 'M1').step(f'$xy+kx={lin([(a, "y"), (b, "")])}$ and collects the terms in $y$', 'A1').step(rf'$f^{{-1}}(x)={it}$', 'A1').note('Treat k as an ordinary number: swap x and y, collect the y terms, factorise.')
        B = q.part('<p>Given that $f$ is a self-inverse function, write down the value of $k$.</p>', 1).ans('value', sp.Integer(kv), f'k={kv}').step(f'$k={kv}$', 'A1').slip(sp.Integer(a), 'Compare the denominators x + k and x − a again. The signs matter.')
        B.note('Self-inverse means f⁻¹(x) and f(x) are the same expression, so compare them term by term.')
        qd = x**2 - 2*a*x - b
        D = 4*a*a + 4*b
        need(D > 0 and D != 0)
        rs = sp.solve(qd, x)
        C = q.part('<p>For this value of $k$, solve the equation $f(x)=x$.</p>', 3)
        st = ',\\;'.join('x=' + tx(v) for v in rs)
        C.ans('set', rs, st).step(f'${tx(a*x+b)}=x\\left({tx(x+kv)}\\right)$', 'M1').step(f'${tx(qd)}=0$', 'A1').step(f'${st}$', 'A1', *[(sp.simplify(qd.subs(x, v)), 0) for v in rs])
        C.note('The solutions of f(x) = x are where the graph meets the line y = x.')
    else:
        h, c = r.nz(-5, 5), r.nz(-8, 8)
        a = r.choice([1, 1, 2, 3])
        side = r.choice([1, -1])
        f = sp.expand(a*(x-h)**2 + c)
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f)}$ for $x{chr(92)+"geq" if side > 0 else chr(92)+"leq"} k$, where $k\\in\\mathbb{{R}}$.</p>'
        w = 'least' if side > 0 else 'greatest'
        A = q.part(f'<p>Find the {w} value of $k$ for which $f$ has an inverse function.</p>', 3).ans('value', sp.Integer(h), f'k={h}')
        sq = ('' if a == 1 else str(a)) + rf'\left(x{signed(-h)}\right)^2{signed(c)}'
        A.step('attempt to find the $x$-coordinate of the vertex', 'M1').step(f"$f(x)={sq}$ &nbsp; <b>or</b> &nbsp; $f'(x)={tx(sp.diff(f, x))}$", 'A1', (f, a*(x-h)**2+c)).step(f'$k={h}$', 'A1').slip(sp.Integer(-h), 'The vertex of (x − h)² is at x = h. Your sign is reversed.')
        A.note('A function has an inverse only where it is one-to-one. A parabola has to be cut at its vertex.')
        inv = h + side*sp.sqrt((x-c)/sp.Integer(a))
        ins = rf'\sqrt{{x{signed(-c)}}}' if a == 1 else rf'\sqrt{{{fr("x"+signed(-c), a)}}}'
        it = f'{h}{"+" if side > 0 else "-"}{ins}'
        B = q.part(f'<p>For this value of $k$, find $f^{{-{S("1")}}}(x)$.</p>', 3).ans('expr', inv, it)
        B.step('attempt to make $x$ the subject, or to interchange $x$ and $y$', 'M1').step(rf'$y{signed(-h)}=\pm {ins}$', 'A1').step(rf'chooses the {"positive" if side > 0 else "negative"} root because the domain of $f$ is $x{LE.strip() if side < 0 else chr(92)+"geq"} {h}$: $f^{{-1}}(x)={it}$', 'A1')
        B.slip(h - side*sp.sqrt((x-c)/sp.Integer(a)), 'You chose the wrong square root. The range of the inverse has to be the domain of f.')
        B.note('Complete the square, rearrange, and choose the root that makes the range of the inverse equal to the domain of f.')
        C = q.part(f'<p>State the domain of $f^{{-{S("1")}}}$.</p>', 1).ans('region', [(sp.Integer(c), oo)], rf'x\geq {c}').step(rf'$x\geq {c}$', 'A1').note('The domain of the inverse is the range of the original function.')


@family('func.transformations', 'Transformations and modulus graphs', {'combined': ['SL2.11'], 'modulus_graph': ['AHL2.16', 'SL2.4'], 'modulus_equation': ['AHL2.16', 'AHL2.15']}, (1,), 'A', {'combined': 2, 'modulus_graph': 3, 'modulus_equation': 3})
def transformations(q, r, route):
    if route == 'combined':
        base, bt, pt = r.choice([(lambda v: v**2, 'x^{' + S('2') + '}', (r.nz(-3, 3), None)), (lambda v: 1/v, fr(S('1'), 'x'), (r.choice([-2, -1, 1, 2]), None)), (lambda v: sp.sqrt(v), r'\sqrt{x}', (r.choice([1, 4, 9]), None)),
                                 (lambda v: sp.exp(v), r'\mathrm{e}^x', (0, None)), (lambda v: ln(v), r'\ln x', (1, None)), (lambda v: v**3, 'x^{' + S('3') + '}', (r.choice([-2, -1, 1, 2]), None))])
        p, s, h, v = r.choice(['v', 'h', 'rx']), r.choice([2, 3, 4, R(1, 2), R(1, 3)]), r.nz(-5, 5), r.nz(-6, 6)
        q.stem = f'<p>The graph of $f(x)={q.g("f", base(x), bt.replace("⟦!¦", "").replace("⟧", ""))}$ undergoes the following transformations, in the order given, to become the graph of $g$.</p>'
        X0 = sp.Integer(pt[0])
        Y0 = base(X0)
        fst = {'v': f'a vertical stretch with scale factor ${q.g("s", sp.sympify(s))}$' if p == 'v' else '', 'h': f'a horizontal stretch with scale factor ${q.g("s", sp.sympify(s))}$' if p == 'h' else '', 'rx': 'a reflection in the $x$-axis'}[p]
        q.stem += f'<p class="eq">First, {fst}. Then, a translation by the vector ${q.g("vec", (sp.Integer(h), sp.Integer(v)))}$.</p>'
        mid = {'v': s*base(x), 'h': base(x/s), 'rx': -base(x)}[p]
        g = mid.subs(x, x - h) + v
        def show(fac, arg):
            a_ = arg
            b_ = {'x^{': rf'\left({a_}\right)^{{{bt[5:6] if 0 else ""}'}.get(bt[:3], '')
            return b_
        gt = tx(g)
        A = q.part('<p>Find an expression for $g(x)$.</p>', 4).ans('expr', g, gt)
        A.step({'v': 'multiplies $f(x)$ by the scale factor', 'h': 'replaces $x$ by $x$ divided by the scale factor', 'rx': 'changes the sign of $f(x)$'}[p], 'M1').step(f'${tx(mid)}$', 'A1').step(f'replaces $x$ by $x{signed(-h)}$ and adds ${v}$', 'M1').step(f'$g(x)={gt}$', 'A1')
        A.slip(mid.subs(x, x + h) + v, 'Moving right by h means replacing x by x − h, not x + h.')
        if p == 'h':
            A.slip(base(s*(x-h)) + v, 'A horizontal stretch with factor s replaces x by x/s, not sx.')
        if p == 'v':
            A.slip(s*(base(x - h) + v), 'You applied the stretch after the translation. The order matters here.')
        A.note('Apply one transformation at a time and write the new expression after each. Horizontal changes act on x and work the “opposite” way.')
        im = {'v': (X0 + h, s*Y0 + v), 'h': (s*X0 + h, Y0 + v), 'rx': (X0 + h, -Y0 + v)}[p]
        B = q.part(f'<p>The point $({q.g("X0", X0)},\\,{q.g("Y0", Y0)})$ lies on the graph of $f$. Find the coordinates of its image on the graph of $g$.</p>', 2)
        ct = rf'\left({tx(im[0])},\,{tx(im[1])}\right)'
        B.ans('tuple', im, ct).step('applies the transformations to the coordinates', '(M1)').step(f'${ct}$', 'A1', (g.subs(x, im[0]), im[1])).note('Follow the point through each step: stretches multiply one coordinate, translations add. Check it in your g(x).')
    elif route == 'modulus_graph':
        p, s = sorted((r.nz(-5, 6), r.nz(-5, 6)))
        need((s - p) % 2 == 0 and s - p >= 4 and p + s != 0)
        sg = r.choice([1, -1])
        f = sp.expand(sg*(x-p)*(x-s))
        h, m = R(p+s, 2), R(s-p, 2)**2
        q.stem = f'<p>Consider $f(x)={q.g("f", f)}$, where $x\\in\\mathbb{{R}}$.</p>'
        ax = Axes(p - 1.6, s + 1.6, -float(m)*.18, float(m)*1.35, w=340, h=240)
        fl = sp.lambdify(x, sp.Abs(f))
        ax.plot(fl).dot(float(h), float(m), f'({tx(h)}, {m})', dy=-9, anchor='middle', dx=0).xtick(p, str(p)).xtick(s, str(s))
        y0 = abs(p*s)
        if y0 <= float(m)*1.35 and p - 1.6 < 0 < s + 1.6:
            ax.dot(0, y0, str(y0), dx=-7, anchor='end')
        ax.yl = 'y'
        A = q.part('<p>Sketch the graph of $y=|f(x)|$, clearly indicating the coordinates of the points where the graph meets the axes and the coordinates of the local maximum point.</p>', 4).proof()
        A.figure = ax.svg()
        A.step('{FIG}').step(f'correct shape with no part below the $x$-axis and sharp points on it at $({p},\\,0)$ and $({s},\\,0)$', 'A1A1', (f.subs(x, p), 0), (f.subs(x, s), 0)).step(f'local maximum at $\\left({tx(h)},\\,{m}\\right)$', 'A1', (sp.Abs(f.subs(x, h)), m)).step(f'$y$-intercept at $(0,\\,{y0})$', 'A1', (sp.Abs(f.subs(x, 0)), y0))
        A.note('Sketch y = f(x) lightly, then reflect every part below the x-axis. The graph has corners, not smooth turns, at the roots.')
        B = q.part('<p>Find the set of values of $c$ for which the equation $|f(x)|=c$ has exactly four solutions.</p>', 2).ans('interval', (sp.Integer(0), m), f'0{LT}c{LT}{m}')
        B.step('considers a horizontal line crossing the graph', '(M1)').step(f'$0{LT}c{LT}{m}$', 'A1').note('Move a horizontal line up the sketch and count the crossings. The ends of the interval give two and three crossings, so they are not included.')
        d = m + r.choice([1, 4, 9, 16, 3, 7])
        w = sp.sqrt(m + d)
        need(True)
        C = q.part(f'<p>Solve the equation $|f(x)|={q.g("d", d)}$.</p>', 3)
        sol = [h - w, h + w]
        st = ',\\;'.join('x=' + tx(v) for v in sol)
        C.ans('set', sol, st).step(f'recognises that ${d}$ is greater than the local maximum, so only $f(x)={sg*d}$ gives solutions', 'R1').step(f'${tx(sp.expand((x-p)*(x-s)-d))}=0$', 'A1').step(f'${st}$', 'A1', (sp.Abs(f.subs(x, sol[0])), d))
        C.note('|f(x)| = d splits into f(x) = d and f(x) = −d. Use the sketch to see which of them has solutions.')
    else:
        a, b, c, d = r.int(2, 4), r.nz(-9, 9), r.int(1, 3), r.nz(-6, 8)
        need(a > c)
        x1, x2 = R(d-b, a-c), R(-d-b, a+c)
        x1, x2 = sorted((x1, x2))
        vtx = R(-b, a)
        need(x1 < vtx < x2 and max(x1.q, x2.q) <= 5 and c*vtx + d > 0)
        Lt, Rt = f'|{tx(a*x+b)}|', tx(c*x+d)
        ax = Axes(float(x1)-2, float(x2)+2, min(-1.5, float(c*(x1-2)+d)), float(c*(x2+2)+d)+3, w=340, h=250)
        ax.plot(lambda v: abs(a*v+b)).plot(lambda v: c*v+d, dash=True)
        A = q.part(f'<p>On the same axes, sketch the graphs of $y=|{q.g("u", a*x+b)}|$ and $y={q.g("v", c*x+d)}$.</p>', 3).proof()
        A.figure = ax.svg()
        A.step('{FIG}').step(f'V-shaped graph with its vertex at $\\left({tx(vtx)},\\,0\\right)$ and $y$-intercept ${abs(b)}$', 'A1A1', (a*vtx+b, 0)).step(f'straight line with positive gradient and $y$-intercept ${d}$, crossing the V twice', 'A1')
        A.note('Mark the vertex of the V (where the inside is zero) and both intercepts of each graph.')
        B = q.part(f'<p>Solve the equation $|{q.g("u", a*x+b)}|={q.g("v", c*x+d)}$.</p>', 3)
        st = f'x={tx(x1)},\\;x={tx(x2)}'
        B.ans('set', [x1, x2], st).step('attempt to consider two cases, or to square both sides', 'M1').step(f'${tx(a*x+b)}={tx(c*x+d)}$ and ${tx(a*x+b)}=-\\left({tx(c*x+d)}\\right)$', 'A1').step(f'${st}$', 'A1', (sp.Abs(a*x1+b), c*x1+d), (sp.Abs(a*x2+b), c*x2+d))
        B.note('|A| = B gives A = B or A = −B. Check each solution on the sketch, because B must not be negative.')
        C = q.part(f'<p>Hence solve the inequality $|{q.g("u", a*x+b)}|>{q.g("v", c*x+d)}$.</p>', 2)
        rt = f'x{LT}{tx(x1)}\\text{{ or }}x&gt;{tx(x2)}'
        C.ans('region', [(-oo, x1), (x2, oo)], rt).step('identifies where the V is above the line', '(M1)').step(f'${rt}$', 'A1').slip([(x1, x2)], 'That is where the V is below the line.').note('Read the answer from the sketch: where is the first graph above the second?')


@family('func.quadratics', 'Lines and quadratics', {'tangent_line': ['SL2.7', 'SL2.1', 'SL2.10'], 'discriminant': ['SL2.7', 'AHL2.15'], 'vertex_form': ['SL2.6', 'SL2.7'], 'bisector': ['SL2.1', 'SL2.4']},
        (1,), 'A', {'tangent_line': 3, 'discriminant': 3, 'vertex_form': 2, 'bisector': 2})
def quadratics(q, r, route):
    m_ = sp.Symbol('m')
    if route == 'tangent_line':
        a, b, w = r.choice([1, 1, 2, -1]), r.nz(-6, 6), r.nz(1, 4)
        c = r.int(-6, 9)
        d = c - a*w*w
        ms = sorted([b - 2*a*w, b + 2*a*w])
        need(d != 0 and ms[1] > 0 and 0 not in ms)
        f = a*x**2 + b*x + c
        q.stem = f'<p>The line $y=mx{q.g("d", d, signed(d))}$ is a tangent to the curve $y={q.g("f", f)}$.</p>'
        A = q.part('<p>Find the possible values of $m$.</p>', 5)
        st = f'm={ms[0]},\\;m={ms[1]}'
        A.ans('set', [sp.Integer(v) for v in ms], st).step('attempt to equate the line and the curve', 'M1').step(f'${lin([(a, "x^2")])}+\\left({b}-m\\right)x{signed(c-d)}=0$', 'A1').step('recognises that the discriminant is zero', 'M1').step(f'$\\left({b}-m\\right)^2-{4*a*(c-d)}=0$', 'A1', ((b-ms[0])**2, 4*a*(c-d)), (4*a*(c-d), (2*a*w)**2)).step(f'${st}$', 'A1')
        A.note('Tangent means exactly one meeting point: set the equations equal, rearrange to “= 0” and make the discriminant zero.')
        m0 = ms[1]
        xt = R(m0 - b, 2*a)
        yt = m0*xt + d
        B = q.part('<p>For the greater value of $m$, find the coordinates of the point where the line meets the curve.</p>', 2)
        ct = f'({tx(xt)},\\,{tx(yt)})'
        B.ans('tuple', (xt, yt), ct).step(f'$x={tx(xt)}$', 'A1', (f.subs(x, xt), yt)).step(f'point is ${ct}$', 'A1').note('With zero discriminant, x = −B/(2A) for the equation you formed.')
    elif route == 'discriminant':
        p, s, u = r.nz(-4, 4), r.nz(-3, 3), r.int(-8, 8)
        kind = r.choice(['two', 'none'])
        a = r.choice([1, 2])
        D = sp.expand((k+p)**2 - 4*a*(s*k+u))
        rt = sp.solve(D, k)
        need(len(rt) == 2 and all(v.is_rational for v in rt))
        lo, hi = sorted(rt)
        const = lin([(s, 'k'), (u, '')])
        q.stem = f'<p>Consider the equation ${q.g("e", a*x**2+(k+p)*x+s*k+u, f"{chr(32) if a == 1 else a}x^2+(k{signed(p)})x{chr(43) if s > 0 else chr(32)}{const}".replace(" ", ""))}={S("0")}$, where $k\\in\\mathbb{{R}}$.</p>'
        A = q.part('<p>Find the set of values of $k$ for which the equation has ' + ('two distinct real roots' if kind == 'two' else 'no real roots') + '.</p>', 6)
        if kind == 'two':
            tt = f'k{LT}{tx(lo)}\\text{{ or }}k&gt;{tx(hi)}'
            A.ans('region', [(-oo, lo), (hi, oo)], tt).slip([(lo, hi)], 'That is where the discriminant is negative, so there are no real roots there.')
        else:
            tt = f'{tx(lo)}{LT}k{LT}{tx(hi)}'
            A.ans('interval', (lo, hi), tt)
        A.step('attempt to find the discriminant', 'M1').step(f'$\\left(k{signed(p)}\\right)^2-{4*a}\\left({const}\\right)$', 'A1').step(f'$={tx(D)}$', 'A1').step(f'attempt to solve ${tx(D)}{"&gt;" if kind == "two" else LT}0$', 'M1').step(f'critical values ${tx(lo)}$ and ${tx(hi)}$', 'A1', (D.subs(k, lo), 0), (D.subs(k, hi), 0)).step(f'${tt}$', 'A1')
        A.note('Two real roots: Δ > 0. No real roots: Δ < 0. Then sketch the quadratic in k to choose between “outside” and “between”.')
    elif route == 'vertex_form':
        h, v, a = r.nz(-5, 5), r.nz(-9, 9), r.choice([-3, -2, -1, 1, 2, 3, R(1, 2), -R(1, 2)])
        dx = r.nz(-4, 4)
        X, Y = h + dx, v + a*dx*dx
        need(sp.sympify(Y).is_integer and a*v < 0 and Y != 0)
        w = sp.sqrt(R(-v)/a)
        q.stem = f'<p>The graph of a quadratic function $f$ has its vertex at $({q.g("h", h)},\\,{q.g("v", v)})$ and passes through the point $({q.g("X", X)},\\,{q.g("Y", Y)})$.</p>'
        ft = f'{"" if a == 1 else "-" if a == -1 else tx(a)}\\left(x{signed(-h)}\\right)^2{signed(v)}'
        A = q.part(f'<p>Find $f(x)$ in the form $a(x-h)^{S("2")}+k$.</p>', 3).ans('expr', a*(x-h)**2+v, ft)
        A.step(f'$f(x)=a\\left(x{signed(-h)}\\right)^2{signed(v)}$', 'A1').step(f'substitutes the point: ${Y}=a\\left({X}{signed(-h)}\\right)^2{signed(v)}$', 'M1', (Y, a*(X-h)**2+v)).step(f'$f(x)={ft}$', 'A1')
        A.slip(a*(x+h)**2+v, 'The sign inside the bracket is reversed. A vertex at x = h gives (x − h)².').note('A vertex tells you h and k straight away. Use the other point to find a.')
        sol = sorted([h - w, h + w], key=lambda e: float(e))
        st = ',\\;'.join('x=' + tx(e) for e in sol)
        B = q.part('<p>Solve the equation $f(x)=' + S('0') + '$.</p>', 3).ans('set', sol, st)
        B.step(f'attempt to isolate the squared bracket', 'M1').step(f'$\\left(x{signed(-h)}\\right)^2={tx(R(-v)/a)}$', 'A1').step(f'${st}$', 'A1', (a*(sol[0]-h)**2+v, 0)).slip([w], 'A square root gives two values, ±.').note('Keep the bracket squared, isolate it and take ± the square root. Expanding first is slower.')
    else:
        a1, a2, b1, b2 = [r.int(-7, 8) for _ in range(4)]
        need((a1+b1) % 2 == 0 and (a2+b2) % 2 == 0 and a1 != b1 and a2 != b2)
        mx, my = R(a1+b1, 2), R(a2+b2, 2)
        g = R(b2-a2, b1-a1)
        pg = -1/g
        c = my - pg*mx
        need(c != 0 and c.q <= 7)
        l = sp.ilcm(pg.q, c.q)
        A_, B_, C_ = pg*l, -l, c*l
        gg = sp.gcd_list([A_, B_, C_])
        e = (A_*x + B_*sp.Symbol('y') + C_)/gg
        if A_ < 0:
            e = -e
        e = sp.expand(e)
        et = f'{lin([(e.coeff(x), "x"), (e.coeff(sp.Symbol("y")), "y"), (e.subs({x: 0, "y": 0}), "")])}=0'
        q.stem = f'<p>The points $A({q.g("a1", a1)},\\,{q.g("a2", a2)})$ and $B({q.g("b1", b1)},\\,{q.g("b2", b2)})$ are given. The line $L$ is the perpendicular bisector of $[AB]$.</p>'
        P = q.part('<p>Find the equation of $L$, giving your answer in the form $ax+by+d=' + S('0') + '$, where $a,\\,b,\\,d\\in\\mathbb{Z}$.</p>'.replace('Give', 'Give'), 5).ans('eqn', e, et)
        P.step(f'midpoint is $\\left({tx(mx)},\\,{tx(my)}\\right)$', 'A1').step(f'gradient of $(AB)$ is $\\frac{{{b2}-{a2 if a2 >= 0 else f"({a2})"}}}{{{b1}-{a1 if a1 >= 0 else f"({a1})"}}}={tx(g)}$', '(A1)').step(f'gradient of $L$ is ${tx(pg)}$', 'A1', (g*pg, -1)).step(f'attempt to use a point and a gradient: $y{signed(-my)}={tx(pg)}\\left(x{signed(-mx)}\\right)$', 'M1').step(f'${et}$', 'A1')
        P.note('Perpendicular bisector: through the midpoint, with gradient −1/m. Multiply up at the end to clear fractions.')
        xi, yi = -c/pg, c
        ar = sp.Abs(xi*yi)/2
        Q = q.part('<p>Find the area of the triangle formed by $L$ and the coordinate axes.</p>', 3).ans('value', ar)
        Q.step('attempt to find an axis intercept', '(M1)').step(f'intercepts are $\\left({tx(xi)},\\,0\\right)$ and $\\left(0,\\,{tx(yi)}\\right)$', 'A1').step(f'area $={tx(ar)}$', 'A1').slip(ar*2, 'You left out the ½ in the area of a triangle.').note('Put y = 0 and x = 0 to find the intercepts. They are the base and height of a right-angled triangle.')


@family('func.inequalities', 'Inequalities', {'modulus': ['AHL2.15', 'AHL2.16'], 'cubic': ['AHL2.15', 'AHL2.12'], 'rational': ['AHL2.15', 'SL2.8']}, (1,), 'A', {'modulus': 4, 'cubic': 3, 'rational': 4})
def inequalities(q, r, route):
    if route == 'modulus':
        a, b, c, d = r.int(1, 4), r.nz(-8, 8), r.int(1, 5), r.nz(-8, 8)
        need(a != c and a*d != b*c)
        rts = sorted([R(d-b, a-c), R(-d-b, a+c)])
        need(max(v.q for v in rts) <= 5)
        op = r.choice(['<', r'\geq'])
        D = sp.expand((a*x+b)**2 - (c*x+d)**2)
        inside = (a > c) == (op == '<')
        A = q.part(f'<p>Solve the inequality $|{q.g("u", a*x+b)}|{op}|{q.g("v", c*x+d)}|$.</p>', 6)
        s_ = LT if op == '<' else LE
        if inside:
            tt = f'{tx(rts[0])}{s_}x{s_}{tx(rts[1])}'
            A.ans('region', [tuple(rts)], tt).slip([(-oo, rts[0]), (rts[1], oo)], 'You chose the outside regions. Test a value between the two critical values.')
        else:
            tt = f'x{s_}{tx(rts[0])}\\text{{ or }}x{"&gt;" if op == "<" else chr(92)+"geq "}{tx(rts[1])}'
            A.ans('region', [(-oo, rts[0]), (rts[1], oo)], tt).slip([tuple(rts)], 'You chose the region between the critical values. Test a value there in the original inequality.')
        A.step('attempt to square both sides, or to consider separate cases', 'M1').step(f'$\\left({tx(a*x+b)}\\right)^2{"&lt;" if op == "<" else op}\\left({tx(c*x+d)}\\right)^2$', 'A1').step(f'${tx(D)}{"&lt;" if op == "<" else op} 0$', 'A1').step('attempt to find the critical values', 'M1').step(f'$x={tx(rts[0])}$ and $x={tx(rts[1])}$', 'A1', (D.subs(x, rts[0]), 0), (D.subs(x, rts[1]), 0)).step(f'${tt}$', 'A1')
        A.note('Both sides are non-negative, so squaring is safe here. Use the difference of two squares to find the critical values quickly, then test one value.')
    elif route == 'cubic':
        a, b, c = sorted([r.int(-5, 6) for _ in range(3)])
        need(a < b < c and 0 not in (a, b, c))
        w = r.choice([a, b, c])
        others = [v for v in (a, b, c) if v != w]
        P = sp.expand((x-a)*(x-b)*(x-c))
        op = r.choice(['>', r'\leq'])
        q.stem = f'<p>Let $p(x)={q.g("p", P)}$.</p>'
        A = q.part(f'<p>Show that $(x{q.g("w", -w, signed(-w))})$ is a factor of $p(x)$.</p>', 1).proof()
        A.step(f'$p({w})={lin([(w**3, ""), (P.coeff(x, 2)*w*w, ""), (P.coeff(x, 1)*w, ""), (P.coeff(x, 0), "")])}=0$, so $(x{signed(-w)})$ is a factor', 'A1', (P.subs(x, w), 0)).note('Factor theorem: show that p(a) = 0, with the substitution written out, then state the conclusion.')
        qd = sp.expand((x-others[0])*(x-others[1]))
        B = q.part('<p>Hence factorize $p(x)$ completely, showing each step and stating the factors you find.</p>'.replace('factorize $p(x)$ completely, showing each step and stating the factors you find', 'express $p(x)$ as a product of three linear factors'), 3).proof()
        fac = ''.join(f'\\left(x{signed(-v)}\\right)' for v in (w, *others))
        B.step('attempt to divide by the factor, or to compare coefficients', 'M1').step(f'$p(x)=\\left(x{signed(-w)}\\right)\\left({tx(qd)}\\right)$', 'A1', (P, sp.expand((x-w)*qd))).step(f'$p(x)={fac}$', 'A1').note('Divide by the known factor to get a quadratic, then factorise it.')
        C = q.part(f'<p>Solve the inequality $p(x){op}{S("0")}$.</p>', 3)
        if op == '>':
            reg, tt = [(sp.Integer(a), sp.Integer(b)), (sp.Integer(c), oo)], f'{a}{LT}x{LT}{b}\\text{{ or }}x&gt;{c}'
            bad = [(-oo, sp.Integer(a)), (sp.Integer(b), sp.Integer(c))]
        else:
            reg, tt = [(-oo, sp.Integer(a)), (sp.Integer(b), sp.Integer(c))], f'x{LE}{a}\\text{{ or }}{b}{LE}x{LE}{c}'
            bad = [(sp.Integer(a), sp.Integer(b)), (sp.Integer(c), oo)]
        C.ans('region', reg, tt).step('attempt to use a sketch or a sign table', '(M1)').step(f'${tt}$', 'A1A1').slip(bad, 'You found where p(x) has the opposite sign.').note('Sketch the cubic through its three roots. A positive leading coefficient means it finishes going up on the right.')
        q.op = op
    else:
        a, b, d, K = r.nz(-4, 5), r.nz(-9, 9), r.nz(-6, 6), r.nz(-3, 4)
        need(a != K and b - K*d != 0)
        z, pole = R(K*d - b, a - K), sp.Integer(-d)
        need(z.q <= 4 and z != pole and a*(-d)+b != 0)
        op = r.choice(['>', r'\leq'])
        lead = a - K
        lo, hi = sorted([z, pole])
        outside = (lead > 0) == (op == '>')
        op = '>'
        outside = lead > 0
        f = (a*x+b)/(x+d)
        A = q.part(f'<p>Solve the inequality $\\dfrac{{{q.g("nu", a*x+b)}}}{{{q.g("de", x+d)}}}>{q.g("K", K)}$, where $x\\neq {S(str(-d))}$.</p>', 6)
        if outside:
            tt = f'x{LT}{tx(lo)}\\text{{ or }}x&gt;{tx(hi)}'
            A.ans('region', [(-oo, lo), (hi, oo)], tt).slip([(lo, hi)], 'Test a value between the critical values: the inequality is not true there.')
        else:
            tt = f'{tx(lo)}{LT}x{LT}{tx(hi)}'
            A.ans('region', [(lo, hi)], tt).slip([(-oo, lo), (hi, oo)], 'Test a value outside the critical values: the inequality is not true there.')
        one = (z, oo) if lead > 0 else (-oo, z)
        A.slip([one], 'You multiplied by the denominator as if it were always positive. When it is negative, the inequality turns round.')
        A.step('attempt to write the inequality with zero on one side, or to multiply by the square of the denominator', 'M1').step(f'$\\frac{{{tx(sp.expand(a*x+b-K*(x+d)))}}}{{{tx(x+d)}}}&gt;0$', 'A1A1', (sp.simplify(f-K), sp.expand(a*x+b-K*(x+d))/(x+d))).step(f'critical values ${tx(z)}$ and ${pole}$', 'A1', (f.subs(x, z), K)).step('attempt to test the sign in each region', 'M1').step(f'${tt}$', 'A1')
        A.note('Never multiply by an expression that could be negative. Bring everything to one side, write one fraction, and test each region.')


@family('func.symmetry', 'Odd, even and exponential functions', {'odd_integral': ['AHL2.14', 'SL5.11'], 'find_parameter': ['AHL2.14', 'AHL2.12'], 'exponential': ['AHL2.14', 'SL2.9', 'SL2.10']}, (1,), 'A', {'odd_integral': 3, 'find_parameter': 3, 'exponential': 4})
def symmetry(q, r, route):
    if route == 'odd_integral':
        a, b, m = r.int(1, 5), r.nz(-6, 6), r.int(1, 4)
        f, ft = r.choice([(x**3*sp.cos(m*x), None), (a*x*sp.exp(-x**2), rf'{"" if a == 1 else a}x\mathrm{{e}}^{{-x^2}}'), (sp.sin(m*x)/(x**2+a), None), (x/(x**2+a), None), (x*sp.cos(m*x), None), (sp.sin(a*x)**3, None), (a*x**3/(x**4+m), None), (sp.tan(x)/(a+x**2) if 0 else sp.sin(m*x)*sp.cos(x), None)])
        L = r.int(1, 6)
        c, dd = r.nz(-5, 7), r.choice([0, 0, 3, 6])
        q.stem = f'<p>Let $f(x)={q.g("f", f, ft or tx(f))}$, where $x\\in\\mathbb{{R}}$.</p>'
        fm = f.subs(x, -x)
        A = q.part('<p>Show that $f$ is an odd function.</p>', 2).proof()
        A.step(f'attempt to find $f(-x)$', 'M1').step(f'$f(-x)=-{ft or tx(f)}=-f(x)$, so $f$ is odd', 'A1', (sp.simplify(fm + f), 0)).note('Replace every x by −x in brackets, simplify, and finish with the words “= −f(x), so f is odd”.')
        B = q.part(f'<p>Hence write down the value of $\\displaystyle\\int_{{{q.g("lo", -L)}}}^{{{q.g("hi", L)}}}f(x)\\,\\mathrm{{d}}x$.</p>', 1).ans('value', sp.Integer(0)).step('$0$', 'A1').note('For an odd function the areas on the two sides of the y-axis cancel.')
        val = 2*L*c + R(2*dd*L**3, 3)
        ex = lin([(dd, 'x^2'), (c, '')])
        C = q.part(f'<p>Find $\\displaystyle\\int_{{{q.g("lo", -L)}}}^{{{q.g("hi", L)}}}\\left(f(x){q.g("e", dd*x**2+c, ex if ex.startswith("-") else "+"+ex)}\\right)\\mathrm{{d}}x$.</p>', 3).ans('value', sp.sympify(val))
        C.step('attempt to split the integral and use part (b)', 'M1').step(rf'$\int_{{-{L}}}^{{{L}}}\left({ex}\right)\mathrm{{d}}x=\left[{tx(sp.integrate(dd*x**2+c, x))}\right]_{{-{L}}}^{{{L}}}$', 'A1').step(f'$={tx(sp.sympify(val))}$', 'A1').slip(sp.sympify(val)/2, 'The interval goes from −a to a, so its length is 2a.')
        C.note('Split the integral. The odd part gives 0, so only the simple extra terms need integrating.')
    elif route == 'find_parameter':
        s = r.int(1, 4)
        a, b = r.int(1, 3), r.int(1, 25)
        w = sp.sqrt(R(b, a))
        c2, c0 = r.nz(-3, 3), 0
        q.stem = (f'<p>The function $f$ is defined by $f(x)={q.g("f", (k**2-s*s)*x**4 + a*x**3 + c2*(k-s)*x**2 - b*x, f"(k^2-{s*s})x^4+{chr(32) if a == 1 else a}x^3{signed(c2) if abs(c2) != 1 else ("+" if c2 > 0 else "-")}(k-{s})x^2-{chr(32) if b == 1 else b}x".replace(" ", ""))}$, where $x\\in\\mathbb{{R}}$ and $k$ is a constant.</p>')
        A = q.part('<p>Given that $f$ is an odd function, find the value of $k$.</p>', 3).ans('value', sp.Integer(s), f'k={s}')
        A.step('recognises that the terms with even powers of $x$ must vanish', 'M1').step(f'$k^2-{s*s}=0$ and $k-{s}=0$', 'A1').step(f'$k={s}$', 'A1').slip(sp.Integer(-s), 'With this value the x² term does not vanish. Both even-power terms have to be zero.')
        A.note('An odd polynomial has only odd powers. Make every even-power coefficient zero at the same time.')
        g = a*x**3 - b*x
        sol = [-w, sp.Integer(0), w]
        st = ',\\;'.join('x=' + tx(v) for v in sol)
        B = q.part(f'<p>For this value of $k$, solve the equation $f(x)={S("0")}$.</p>', 3).ans('set', sol, st)
        B.step(f'$x\\left({tx(a*x**2-b)}\\right)=0$', 'M1').step(f'${st}$', 'A1A1', (g.subs(x, w), 0)).slip([-w, w], 'You divided by x and lost the solution x = 0.').note('Factorise out x. Never divide by x, because that loses the solution x = 0.')
    else:
        p = r.int(1, 4)
        odd = r.choice([True, False])
        T = r.choice([2, 3, 4, 5, 6])
        M = sp.Integer(T) - R(1, T) if odd else sp.Integer(T) + R(1, T)
        a = r.choice([1, 1, 2, 3])
        c = -a if odd else a
        pe = 'x' if p == 1 else f'{p}x'
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", a*sp.exp(p*x) + k*sp.exp(-p*x), f"{chr(32) if a == 1 else a}{chr(92)}mathrm{{e}}^{{{pe}}}+k{chr(92)}mathrm{{e}}^{{-{pe}}}".strip())}$, where $x\\in\\mathbb{{R}}$ and $k$ is a constant.</p>'
        A = q.part(f'<p>Given that $f$ is an {"odd" if odd else "even"} function, find the value of $k$.</p>', 3).ans('value', sp.Integer(c), f'k={c}')
        A.step(f'attempt to use $f(-x)={"-" if odd else ""}f(x)$', 'M1').step(rf'${"" if a == 1 else a}\mathrm{{e}}^{{-{pe}}}+k\mathrm{{e}}^{{{pe}}}={"-" if odd else ""}\left({"" if a == 1 else a}\mathrm{{e}}^{{{pe}}}+k\mathrm{{e}}^{{-{pe}}}\right)$', 'A1').step(f'$k={c}$', 'A1').slip(sp.Integer(-c), 'You used the condition for the other type. Odd: f(−x) = −f(x). Even: f(−x) = f(x).')
        A.note('Write f(−x) in full and compare the coefficients of each exponential.')
        sol = [ln(T)/p] if odd else [-ln(T)/p, ln(T)/p]
        st = ',\\;'.join('x=' + tx(v) for v in sol)
        B = q.part(f'<p>For this value of $k$, solve the equation $f(x)={q.g("M", a*M)}$.</p>', 5).ans('set', sol, st)
        qu = sp.expand(T*(x**2 + (-1 if odd else 1) - M*x))
        B.step(rf'multiplies by $\mathrm{{e}}^{{{pe}}}$ to form a quadratic', 'M1').step(f'${tx(qu).replace("x", "u")}=0$, where $u=\\mathrm{{e}}^{{{pe}}}$', 'A1', (qu.subs(x, T), 0)).step('attempt to solve the quadratic', 'M1')
        B.step(f'$u={T}$ ' + (f'(rejecting $u=-{tx(R(1, T))}$, since $\\mathrm{{e}}^{{{pe}}}&gt;0$)' if odd else f'or $u={tx(R(1, T))}$'), 'A1').step(f'${st}$', 'A1')
        B.note('Let u be the exponential. You get a quadratic in u. Reject any value of u that is not positive, and say why.')


@family('func.models', 'Exponential and logarithmic models', {'cooling': ['SL2.9', 'SL2.10'], 'half_life': ['SL2.9', 'SL2.10', 'SL1.5'], 'two_models': ['SL2.9', 'SL2.10', 'SL2.3']}, (2,), 'A', {'cooling': 2, 'half_life': 2, 'two_models': 3})
def models(q, r, route):
    if route == 'cooling':
        thing = r.choice(['cup of tea', 'bowl of soup', 'metal rod', 'loaf of bread', 'glass bottle', 'mug of coffee'])
        A0, B0 = r.int(16, 24), r.int(50, 75)
        t1 = r.int(4, 12)
        kk = r.uniform(.02, .08)
        T1 = round(A0 + B0*float(mp.exp(-kk*t1)))
        K = mp.log(mp.mpf(B0)/(T1-A0))/t1
        need(T1 < A0 + B0 - 5)
        T2 = r.int(A0+6, T1-8) if T1 - 8 > A0 + 6 else None
        need(T2)
        q.stem = f'<p>The temperature, $T$ °C, of a {thing} $t$ minutes after it is placed in a room is modelled by $T(t)={q.g("A", A0)}+a\\mathrm{{e}}^{{-kt}}$, where $a$ and $k$ are positive constants. The initial temperature is ${q.g("T0", A0+B0)}$ °C.</p>'
        A = q.part('<p>Find the value of $a$.</p>', 2).ans('value', sp.Integer(B0), f'a={B0}').step(f'substitutes $t=0$: ${A0}+a={A0+B0}$', '(M1)').step(f'$a={B0}$', 'A1').slip(sp.Integer(A0+B0), 'At t = 0 the exponential equals 1, so a is added to the constant. Subtract it.').note('“Initial” means t = 0, where e⁰ = 1.')
        B = q.part(f'<p>After ${q.g("t1", t1)}$ minutes the temperature is ${q.g("T1", T1)}$ °C. Find the value of $k$.</p>', 2).ans('value', K, sf=True)
        B.step(rf'${A0}+{B0}\mathrm{{e}}^{{-{t1}k}}={T1}$', '(M1)').step(f'$k={approx(K)}$', 'A1').note('Substitute the pair of values, then solve. Keep k unrounded in the calculator.', 'Equations → solver, or isolate the exponential and take ln.')
        tt = mp.log(mp.mpf(B0)/(T2-A0))/K
        k3 = F_(sf3(K))
        C = q.part(f'<p>Find the time at which the temperature is ${q.g("T2", T2)}$ °C.</p>', 2).ans('value', tt, sf=True, band=mp.log(mp.mpf(B0)/(T2-A0))/k3)
        C.step(rf'${A0}+{B0}\mathrm{{e}}^{{-kt}}={T2}$', '(M1)').step(f'$t={approx(tt)}$ (minutes)', 'A1').slip(tt - t1, 'You measured from the second reading. The time t is measured from the start.').note('Use the model again with the unrounded k.', 'Grapher: draw T(t) and the horizontal line, then Find → Intersection.')
        D = q.part('<p>State the temperature of the room, according to the model, giving a reason for your answer.</p>', 2).ans('value', sp.Integer(A0)).step(r'as $t\to\infty$, $\mathrm{e}^{-kt}\to 0$', 'R1').step(f'${A0}$ (°C)', 'A1').note('Describe what happens to the exponential term for large t. The constant that is left is the limit.')
    elif route == 'half_life':
        what, un, per = r.choice([('a radioactive substance', 'grams', 'days'), ('a medicine in the bloodstream', 'milligrams', 'hours'), ('a pollutant in a lake', 'kilograms', 'years'), ('a radioactive tracer', 'milligrams', 'minutes')])
        M0, H = r.int(12, 95)*5, r.int(4, 30)
        K = mp.log(2)/H
        t1 = r.int(2, 3*H)
        pc = r.choice([5, 10, 15, 20, 30])
        need(t1 % H)
        V = M0*mp.exp(-K*t1)
        tt = mp.log(mp.mpf(100)/pc)/K
        q.stem = f'<p>The mass, $M$ {un}, of {what} after $t$ {per} is modelled by $M(t)={q.g("M0", M0)}\\mathrm{{e}}^{{-kt}}$, where $k>{S("0")}$. The mass halves every ${q.g("H", H)}$ {per}.</p>'
        A = q.part('<p>Find the value of $k$.</p>', 3).ans('value', K, sf=True).step(rf'$\mathrm{{e}}^{{-{H}k}}=\frac{{1}}{{2}}$', '(M1)').step(rf'$k=\frac{{\ln 2}}{{{H}}}$', '(A1)').step(f'$={approx(K)}$', 'A1').slip(K*H, 'That is ln 2. Divide by the time taken to halve.').note('Halving means M(H) = ½M₀, so the starting mass cancels.')
        B = q.part(f'<p>Find the mass after ${q.g("t1", t1)}$ {per}.</p>', 2).ans('value', V, sf=True, band=M0*mp.exp(-F_(sf3(K))*t1)).step(rf'${M0}\mathrm{{e}}^{{-{t1}k}}$', '(M1)').step(f'$={approx(V)}$ ({un})', 'A1').slip(M0*(1 - F_(t1)/(2*H)), 'The mass does not decrease at a steady rate. Use the exponential model.').note('Substitute into the model with the unrounded k.')
        C = q.part(f'<p>Find the time taken for the mass to fall to ${q.g("pc", pc)}\\%$ of its initial value.</p>', 3).ans('value', tt, sf=True, band=mp.log(mp.mpf(100)/pc)/F_(sf3(K)))
        C.step(rf'$\mathrm{{e}}^{{-kt}}={tx(sp.Rational(pc, 100)) if 0 else str(pc/100)}$', 'M1A1').step(f'$t={approx(tt)}$ ({per})', 'A1').slip(mp.log(mp.mpf(100)/(100-pc))/K, f'You found when {pc}% has gone. The question asks when {pc}% is left.')
        C.note('A percentage of the initial value never needs the initial value: it cancels.')
    else:
        a1, b1, a2, b2 = r.int(8, 40)*10, r.int(20, 90), r.int(50, 160)*10, r.int(15, 70)
        w = r.choice([('rabbits', 'foxes', 'year'), ('subscribers to channel A', 'subscribers to channel B', 'month'), ('red squirrels', 'grey squirrels', 'year')])
        k1, k2 = F_(b1)/1000, F_(b2)/1000
        need(a2 > 1.5*a1)
        tt = mp.log(F_(a2)/a1)/(k1+k2)
        need(4 < tt < 60)
        t0 = r.int(2, 8)
        need(t0 < tt - 1)
        s1, s2 = str(k1).rstrip('0'), str(k2).rstrip('0')
        q.stem = (f'<p>The number of {w[0]} $t$ {w[2]}s after a study begins is modelled by $P(t)={q.g("a1", a1)}\\mathrm{{e}}^{{{q.g("k1", s1)}t}}$. '
                  f'The number of {w[1]} is modelled by $Q(t)={q.g("a2", a2)}\\mathrm{{e}}^{{-{q.g("k2", s2)}t}}$.</p>')
        v = a1*mp.exp(k1*t0)
        A = q.part(f'<p>Find the number of {w[0]} when $t={q.g("t0", t0)}$.</p>', 2).ans('value', v, sf=True).step(rf'${a1}\mathrm{{e}}^{{{s1}\times {t0}}}$', '(M1)').step(f'$={approx(v)}$', 'A1').note('Substitute into the correct model. Three significant figures are enough, but a whole number is also fine here.')
        B = q.part(f'<p>Find the value of $t$ at which the two numbers are equal.</p>', 3).ans('value', tt, sf=True).step(rf'${a1}\mathrm{{e}}^{{{s1}t}}={a2}\mathrm{{e}}^{{-{s2}t}}$', 'M1').step('attempt to solve, using a graph or logarithms', '(M1)').step(f'$t={approx(tt)}$', 'A1')
        if k1 != k2:
            B.slip(mp.log(F_(a2)/a1)/(k1-k2), 'When you combine the exponentials, the powers 0.0…t and −0.0…t subtract to give a sum. Check the signs.')
        B.note('Set the models equal. Dividing gives a single exponential.', 'Grapher: enter both functions, choose a sensible window, then Find → Intersection.')
        rate = -a2*k2*mp.exp(-k2*t0)
        C = q.part(f'<p>Find the rate of change of the number of {w[1]} when $t={q.g("t0", t0)}$.</p>', 2).ans('value', rate, sf=True).step(f"attempt to find $Q'({t0})$", '(M1)').step(f'$={approx(rate)}$ (per {w[2]})', 'A1').slip(-rate, 'The number is decreasing, so the rate of change is negative.').slip(-rate/k2, 'That is Q(t), the number itself. The rate of change is the derivative.').note('Rate of change means the derivative. A decreasing quantity has a negative rate.', 'Grapher → Calculate → Derivative, or diff(f(x), x, a) in the Toolbox.')


@family('func.graphs', 'Graphs and equations with technology', {'features': ['SL2.4', 'SL2.3', 'SL2.10'], 'intersections': ['SL2.4', 'SL2.10', 'SL5.11'], 'range_on_domain': ['SL2.2', 'SL2.3', 'SL2.4']}, (2,), 'A', {'features': 2, 'intersections': 3, 'range_on_domain': 3})
def graphs(q, r, route):
    lam = lambda e: sp.lambdify(x, e, 'mpmath')
    def zeros(f, a, b, m=400):
        pts = [mp.mpf(a) + (mp.mpf(b)-a)*i/m for i in range(m+1)]
        v = [f(p) for p in pts]
        need(all(abs(u) > 1e-9 for u in v))
        return [root(f, pts[i], pts[i+1]) for i in range(m) if v[i]*v[i+1] < 0]
    if route == 'features':
        a, b, c = r.int(2, 9), r.nz(-3, 3), r.choice([2, 3, 4, 5])
        need(not sp.sqrt(b*b + 4*a).is_integer)
        f = (x**2 + b*x - a)*sp.exp(-x/c)
        ft = rf'\left({tx(x**2+b*x-a)}\right)\mathrm{{e}}^{{-\frac{{x}}{{{c}}}}}'
        fl, d = lam(f), lam(sp.diff(f, x))
        zs = zeros(fl, -9, 9)
        cr = zeros(d, -9, 14)
        need(len(zs) == 2 and len(cr) == 2)
        mn, mx = cr
        q.stem = f'<p>Consider the function $f(x)={q.g("f", f, ft)}$, where $x\\in\\mathbb{{R}}$.</p>'
        A = q.part('<p>Find the $x$-coordinates of the points where the graph of $f$ crosses the $x$-axis.</p>', 2)
        st = f'x={sf3(zs[0])},\\;x={sf3(zs[1])}'
        A.ans('set', zs, st, sf=True).step('attempt to solve $f(x)=0$', '(M1)').step(f'${st}$', 'A1').note('Only the bracket can be zero, because an exponential never is.', 'Grapher → Calculate → Find → Zeros.')
        B = q.part('<p>Find the coordinates of the local minimum point of the graph of $f$.</p>', 2)
        ct = f'({sf3(mn)},\\,{sf3(fl(mn))})'
        B.ans('tuple', (mn, fl(mn)), ct, sf=True).step("attempt to find where $f'(x)=0$, or to use the graph", '(M1)').step(f'${ct}$', 'A1').note('Choose a window that shows the whole curve, and give both coordinates to three significant figures.', 'Grapher → Calculate → Find → Minimum.')
        top = fl(mx)
        C = q.part('<p>Find the set of values of $c$ for which the equation $f(x)=c$ has exactly three solutions.</p>', 3)
        tt = f'0{LT}c{LT}{sf3(top)}'
        C.ans('interval', (sp.Integer(0), top), tt, sf=True).step(f'local maximum value is ${approx(top)}$', '(A1)').step('recognises that the graph approaches the $x$-axis for large $x$', '(M1)').step(f'${tt}$', 'A1').note('Slide a horizontal line up the graph. Between the asymptote y = 0 and the local maximum it cuts the curve three times.', 'Grapher → Calculate → Find → Maximum.')
    elif route == 'intersections':
        f, g = r.choice([(sp.exp(-x/r.int(2, 4))*r.int(2, 5), x**2/r.int(2, 6) - r.int(1, 4)), (ln(x + r.int(3, 8)), x**2/r.int(2, 5) - r.int(1, 3)), (r.int(3, 8) - x**2/r.int(1, 4), sp.exp(x/r.int(2, 4))), (r.int(2, 5)*sp.cos(x/2), x**2/r.int(3, 8) - r.int(0, 2))])
        fl, gl = lam(f), lam(g)
        lo = -mp.mpf('2.95') if f.has(sp.log) else mp.mpf(-3.1) if f.has(sp.cos) else mp.mpf(-45)
        zs = zeros(lambda v: fl(v) - gl(v), lo, 45 if not f.has(sp.cos) else 3.1, 900)
        need(len(zs) == 2 and zs[1] - zs[0] > 1.5)
        q.stem = f'<p>Let $f(x)={q.g("f", f)}$ and $g(x)={q.g("g", g)}$' + (', for $x>' + S(str(-next(iter(f.atoms(sp.log))).args[0].subs(x, 0))) + '$' if f.has(sp.log) else ', for $-\\pi\\leq x\\leq\\pi$' if f.has(sp.cos) else ', where $x\\in\\mathbb{R}$') + '.</p>'
        A = q.part('<p>Find the $x$-coordinates of the points where the graphs of $f$ and $g$ intersect.</p>', 3)
        st = f'x={sf3(zs[0])},\\;x={sf3(zs[1])}'
        A.ans('set', zs, st, sf=True).step('attempt to solve $f(x)=g(x)$', '(M1)').step(f'$x={dots(zs[0])}$ and $x={dots(zs[1])}$', 'A1').step(f'${st}$', 'A1').note('Store both solutions unrounded: you need them as limits in the next part.', 'Grapher: enter both functions, then Calculate → Find → Intersection. Press the arrow to reach the second one.')
        ar = mp.quad(lambda v: fl(v)-gl(v), mp.linspace(zs[0], zs[1], 5))
        a3, b3 = [F_(sf3(z)) for z in zs]
        B = q.part('<p>Hence find the area of the region enclosed by the two graphs.</p>', 3).ans('value', ar, sf=True, band=mp.quad(lambda v: fl(v)-gl(v), [a3, b3]))
        B.step(r'$\int\left(f(x)-g(x)\right)\mathrm{d}x$ with their solutions as limits', 'M1').step('correct limits and integrand', 'A1').step(f'$={approx(ar)}$', 'A1').slip(-ar, 'You subtracted the upper curve from the lower one. An area cannot be negative.')
        B.note('Area = ∫(upper − lower). Write the integral down before using the calculator: that earns the method mark.', 'Toolbox → Calculus → int(f(x) − g(x), x, a, b), or Grapher → Area between curves.')
    else:
        a, b, c = r.nz(-3, 3), r.nz(-6, 6), r.nz(-5, 5)
        f, ft = r.choice([(x**3/3 + R(a, 2)*x**2 + b*x + c, None), (x*sp.sin(x) + sp.Integer(a), None), (x**2*sp.exp(-x) + sp.Integer(a), rf'x^2\mathrm{{e}}^{{-x}}{signed(a)}'), (ln(x**2 + abs(b)) + R(1, 2)*x, None)])
        lo, hi = r.int(-4, 0), r.int(2, 6)
        fl, d = lam(f), lam(sp.diff(f, x))
        cr = zeros(d, mp.mpf(lo)-mp.mpf('.0137'), mp.mpf(hi)+mp.mpf('.0211'))
        need(all(min(abs(v-lo), abs(v-hi)) > .1 for v in cr))
        cr = [v for v in cr if lo < v < hi]
        need(cr)
        cand = [mp.mpf(lo), mp.mpf(hi)] + cr
        vals = [fl(v) for v in cand]
        mn, mx = min(vals), max(vals)
        need(mx - mn > 1 and (vals.index(mn) > 1 or vals.index(mx) > 1) and sorted(vals)[1] - mn > .02 and mx - sorted(vals)[-2] > .02 and min(abs(mn), abs(mx)) > .01)
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, ft or tx(f))}$, for ${q.g("lo", lo)}\\leq x\\leq {q.g("hi", hi)}$.</p>'
        x1 = cr[0]
        need(abs(x1) > .01)
        kind = 'maximum' if fl(x1) > fl(x1-mp.mpf('.01')) else 'minimum'
        A = q.part(f'<p>Find the $x$-coordinate of the {"local "+kind+" point" if len(cr) == 1 else "first turning point, from left to right,"} of the graph of $f$.</p>', 2).ans('value', x1, sf=True).step("attempt to solve $f'(x)=0$, or to use the graph", '(M1)').step(f'$x={approx(x1)}$', 'A1').note('Set the window to the given domain before you start.', 'Grapher: set the domain of the function, then Find → Minimum or Maximum.')
        B = q.part('<p>Find the range of $f$.</p>', 4)
        tt = rf'{sf3(mn)}\leq f(x)\leq {sf3(mx)}'
        need(sf3(mn) != sf3(mx))
        B.ans('interval', (mn, mx), tt, sf=True).step('attempt to compare the values at the end points and at the turning points', 'M1').step(f'$f({lo})={approx(fl(mp.mpf(lo)))}$ and $f({hi})={approx(fl(mp.mpf(hi)))}$', 'A1').step(f'least value ${sf3(mn)}$, greatest value ${sf3(mx)}$', 'A1').step(f'${tt}$', 'A1')
        B.slip(tuple(sorted((fl(mp.mpf(lo)), fl(mp.mpf(hi))))), 'You used only the end points. A turning point inside the domain gives a more extreme value.')
        B.note('On a closed domain, check both end points and every turning point. The range is written with f(x) or y, not x.')
        D = q.part('<p>Write down the number of solutions of the equation $f(x)=' + S('0') + '$.</p>', 1)
        z = zeros(fl, mp.mpf(lo)+mp.mpf('.00013'), mp.mpf(hi)-mp.mpf('.00017'), 700)
        need(abs(fl(mp.mpf(lo))) > .03 and abs(fl(mp.mpf(hi))) > .03 and all(abs(fl(v)) > .05 for v in cr))
        D.ans('value', sp.Integer(len(z))).step(f'${len(z)}$', 'A1').note('Count how many times the graph meets the x-axis inside the domain only.')
