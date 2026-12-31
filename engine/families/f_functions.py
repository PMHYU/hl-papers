import math
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from ..fig import Axes
from .e_calculus import R, pi, ln, LT, GT, fr, ex, cf, px, pt

x, y, p, q_, t, th = sp.symbols('x y p q t theta')
oo = sp.oo
OR = r'\text{ or }'
inv_ = lambda f: rf'{f}^{{-1}}'
lb = lambda v: str(v) if sp.sympify(v).q == 1 else f'{sp.sympify(v).p}/{sp.sympify(v).q}'


@family('func.inverse_study', 'Functions and their inverses',
        {'odd_logarithm': ['AHL2.14', 'SL2.5', 'SL2.2', 'AHL5.16', 'SL2.9'], 'self_inverse': ['AHL2.14', 'SL2.8', 'SL2.5', 'AHL2.15', 'SL5.10'], 'restricted': ['AHL2.14', 'SL2.6', 'SL2.11', 'SL2.7', 'SL5.5']},
        (1,), 'B', {'odd_logarithm': 4, 'self_inverse': 3, 'restricted': 3}, points='')
def inverse_study(q, r, route):
    if route == 'odd_logarithm':
        a, c = r.int(1, 7), r.int(1, 4)
        f = c*ln((a+x)/(a-x))
        L = rf'\ln\left(\frac{{{a}+x}}{{{a}-x}}\right)'
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, cf(c) + L)}$, where $x\\in\\mathbb{{R}},\\;{q.g("lo", -a)}<x<{q.g("hi", a)}$.</p>'
        P = q.part('<p>Show that $f$ is an odd function.</p>', 2).proof()
        P.step(rf'$f(-x)={cf(c)}\ln\left(\frac{{{a}-x}}{{{a}+x}}\right)$', 'M1', (f.subs(x, -x), c*ln((a-x)/(a+x)))).step(rf'by the laws of logarithms this equals $-{cf(c)}{L}$, which is $-f(x)$', 'A1').step('so $f$ is an odd function', 'AG')
        P.note('Replace every x by −x, then use ln(1/u) = −ln u. Finish by writing that f(−x) = −f(x).')
        f1 = R(2*a*c)/(a*a-x**2)
        P = q.part(f"<p>Show that $f'(x)={q.g('f1', f1, fr(2*a*c, f'{a*a}-x^2'))}$.</p>", 3).proof()
        P.step(rf'${cf(c)}{L}={cf(c)}\ln\left({a}+x\right)-{cf(c)}\ln\left({a}-x\right)$', 'M1').step(rf"$f'(x)=\frac{{{c}}}{{{a}+x}}+\frac{{{c}}}{{{a}-x}}$", 'A1', (R(c)/(a+x) + R(c)/(a-x), f1)).step(rf"$=\frac{{{cf(c)}\left({a}-x\right)+{cf(c)}\left({a}+x\right)}}{{\left({a}+x\right)\left({a}-x\right)}}$", 'A1', (f1, R(c)*(2*a)/((a+x)*(a-x)))).step(f"$f'(x)={fr(2*a*c, f'{a*a}-x^2')}$", 'AG')
        P.note('Split the logarithm of a quotient before you differentiate. The derivative of ln(a − x) has a minus sign from the chain rule.')
        P = q.part('<p>Hence explain why $f$ has an inverse function.</p>', 2).proof()
        P.step(rf"for ${-a}{LT}x{LT}{a}$, $x^2{LT}{a*a}$, so $f'(x){GT}0$", 'R1').step('$f$ is always increasing, so it is one-to-one and has an inverse', 'R1').note('An inverse exists when the function is one-to-one. A derivative that never changes sign proves this.')
        u = ex('x' if c == 1 else fr('x', c))
        w = sp.exp(x/c)
        F = a*(w-1)/(w+1)
        Ft = fr(f'{u}-1' if a == 1 else rf'{a}\left({u}-1\right)', f'{u}+1')
        P = q.part(f'<p>Find an expression for ${inv_("f").replace("1", S("1"))}(x)$.</p>', 4).ans('expr', F, Ft)
        v = ex('y' if c == 1 else fr('y', c))
        P.step(rf'${v}=\frac{{{a}+x}}{{{a}-x}}$', 'M1').step(rf'${v}\left({a}-x\right)={a}+x$', 'A1').step(rf'attempt to collect the terms in $x$: $x\left({v}+1\right)={cf(a)}{v}-{a}$' if a > 1 else rf'attempt to collect the terms in $x$: $x\left({v}+1\right)={v}-1$', 'M1').step(f'${inv_("f")}(x)={Ft}$', 'A1', (f.subs(x, F).subs(x, R(1, 3)), R(1, 3)))
        P.slip(a*(w+1)/(w-1), 'The signs in the numerator and denominator are swapped. Check with x = 0: f(0) = 0, so the inverse must also give 0.').note('Write y = f(x), remove the logarithm first, then collect every x on one side and factorize. Swap the letters at the end.')
        P = q.part(f'<p>State the range of ${inv_("f").replace("1", S("1"))}$.</p>', 1).ans('interval', (sp.Integer(-a), sp.Integer(a)), f'{-a}{LT}y{LT}{a}').step(f'${-a}{LT}y{LT}{a}$', 'A1').note('The range of the inverse is the domain of the original function.')
        k = r.int(2, 6)
        X = R(a*(k-1), k+1)
        P = q.part(f'<p>Solve the equation $f(x)={q.g("w", c*ln(k), cf(c) + chr(92) + f"ln {k}")}$.</p>', 2).ans('value', X, f'x={tx(X)}')
        P.step(rf'$\frac{{{a}+x}}{{{a}-x}}={k}$ &nbsp; <b>or</b> &nbsp; substitutes ${cf(c)}\ln {k}$ into ${inv_("f")}$', 'M1', ((a+X)/(a-X), k)).step(f'$x={tx(X)}$', 'A1').note('Solving f(x) = w is the same as finding the inverse at w.')
        T, (n1, b1), (n2, b2) = r.choice([(R(1, 2), (R(3, 2), 3), (2, 2)), (R(1, 3), (R(10, 3), 2), (2, 3)), (R(3, 5), (R(26, 5), 2), (2, 5))])
        U = a*T
        ar = a*c*(n1*ln(b1) - n2*ln(b2))
        need(U not in (X,))
        at = rf'{cf(a*c*n1)}\ln {b1}-{cf(a*c*n2)}\ln {b2}'
        P = q.part(f'<p>Find the exact area of the region enclosed by the graph of $f$, the $x$-axis and the line $x={q.g("u", U)}$. Give your answer in the form $m\\ln {q.g("b1", b1)}-n\\ln {q.g("b2", b2)}$, where $m,\\,n\\in\\mathbb{{Q}}$.</p>', 5).ans('value', ar, at)
        ub = tx(U)
        P.step(rf'attempt to use integration by parts on $\int {cf(c)}{L}\,\mathrm{{d}}x$', 'M1').step(rf'$=\left[{cf(c)}x{L}\right]_0^{{{ub}}}-\int_0^{{{ub}}}\frac{{{cf(2*a*c)}x}}{{{a*a}-x^2}}\,\mathrm{{d}}x$', 'A1')
        P.step(rf'$=\left[{cf(c)}x{L}+{cf(a*c)}\ln\left({a*a}-x^2\right)\right]_0^{{{ub}}}$', 'A1', (sp.diff(x*f + a*c*ln(a*a-x**2), x), f)).step(rf'${cf(c*U)}\ln {tx((1+T)/(1-T))}+{cf(a*c)}\ln {tx(a*a-U*U) if (a*a-U*U).q == 1 else chr(92) + "left(" + tx(a*a-U*U) + chr(92) + "right)"}-{cf(a*c)}\ln {a*a}$', 'M1', (c*U*ln((1+T)/(1-T)) + a*c*ln(a*a-U*U) - a*c*ln(a*a), ar)).step(f'area $={at}$', 'A1')
        P.note('Take the logarithm as u, because you already know its derivative from part (b). The integral left over is another logarithm.')
    elif route == 'self_inverse':
        a, s = r.nz(-5, 5), r.int(1, 7)
        b = s*s - a*a
        need(b != 0)
        f = (a*x+b)/(x-a)
        nt, dt = lin([(b, ''), (a, 'x')] if a < 0 < b else [(a, 'x'), (b, '')]), lin([(1, 'x'), (-a, '')])
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, fr(nt, dt))}$, where $x\\in\\mathbb{{R}},\\;x\\neq {q.g("a", a)}$.</p>'
        P = q.part('<p>Show that $f$ is a self-inverse function.</p>', 3).proof()
        ab = lambda v: f'{v}' if v > 0 else rf'\left({v}\right)'
        P.step(rf'attempt to find $(f\circ f)(x)$, or to rearrange $y={fr(nt, dt)}$ to make $x$ the subject', 'M1').step(rf'$f(f(x))=\frac{{{"" if a == 1 else "-" if a == -1 else a}\left({nt}\right){signed(b) if abs(b) != 1 else "+" if b > 0 else "-"}\left({dt}\right)}}{{{nt}{signed(-a) if abs(a) != 1 else "-" if a > 0 else "+"}\left({dt}\right)}}$', 'A1', ((a*(a*x+b) + b*(x-a))/(a*x+b - a*(x-a)), x)).step(rf'$=\frac{{{cf(s*s)}x}}{{{s*s}}}=x$', 'A1', (sp.expand(a*x+b - a*(x-a)), s*s)).step('so $f$ is a self-inverse function', 'AG')
        P.note('Self-inverse means f(f(x)) = x. Multiply the top and bottom by the denominator to clear the fractions inside.')
        P = q.part('<p>Write down the equations of the vertical asymptote and the horizontal asymptote of the graph of $f$.</p>', 2).ans('value', sp.Integer(a), f'x={a}', names=('vertical asymptote',)).ans('value', sp.Integer(a), f'y={a}', names=('horizontal asymptote',)).step(f'$x={a}$', 'A1').step(f'$y={a}$', 'A1').note('The vertical one makes the denominator zero. For the horizontal one, compare the coefficients of x.')
        P = q.part('<p>Find the $x$-coordinates of the points where the graph of $f$ meets the line $y=x$.</p>', 3).ans('set', [sp.Integer(a-s), sp.Integer(a+s)], f'x={a-s},\\;x={a+s}')
        P.step(rf'${nt}=x\left({dt}\right)$', 'M1').step(f'${lin([(1, "x^2"), (-2*a, "x"), (-b, "")])}=0$', 'A1').step(f'$x={a-s},\\;x={a+s}$', 'A1', (f.subs(x, a+s), a+s), (f.subs(x, a-s), a-s)).note('Set the function equal to x, multiply by the denominator and solve the quadratic equation.')
        P = q.part('<p>Sketch the graph of $f$, clearly showing the asymptotes, the axis intercepts and the line $y=x$.</p>', 4).proof()
        W = max(2.6*s, abs(a) + 2.0, abs(b/a) - abs(a) + 1.5)
        need(W < 16 and abs(R(b, a) + a) > R(1, 2))
        F = sp.lambdify(x, f)
        g = Axes(a-W, a+W, a-W, a+W, 270, 270).plot(F).plot(lambda u: u, width=1).vline(a).hline(a)
        ic = -R(b, a)
        g.dot(float(ic), 0).dot(0, float(ic))
        P.step('{FIG}').figure = g.svg()
        P.step(f'two branches in the correct regions, approaching the asymptotes $x={a}$ and $y={a}$', 'A1').step('both asymptotes drawn and labelled', 'A1').step(f'intercepts at ${pt(tx(ic), 0)}$ and ${pt(0, tx(ic))}$', 'A1', (f.subs(x, ic), 0), (f.subs(x, 0), ic)).step(f'symmetrical about the line $y=x$, crossing it at $x={a-s}$ and $x={a+s}$', 'A1')
        P.note('A self-inverse graph is its own reflection in y = x. Use this to check your intercepts and your two crossing points.')
        c1 = lambda v: '' if v == 1 else str(v)
        h = a + s*s*sp.exp(-x)
        ht = f'{a}+{c1(s*s)}{ex("-x")}'
        P = q.part(rf'<p>The function $g$ is defined by $g(x)={q.g("g", sp.exp(x) + a, ex("x") + signed(a))}$, where $x\in\mathbb{{R}}$.</p><p>Find $(f\circ g)(x)$, giving your answer in the form $m+n{ex("-x")}$, where $m,\,n\in\mathbb{{Z}}$.</p>', 2).ans('expr', h, ht)
        mm = '' if a == 1 else '-' if a == -1 else str(a)
        P.step(rf'$(f\circ g)(x)=\frac{{{mm}\left({ex("x")}{signed(a)}\right){signed(b)}}}{{{ex("x")}}}$', 'M1', ((a*(sp.exp(x)+a)+b)/sp.exp(x), h)).step(f'$={ht}$', 'A1').note('Work from the inside: put g(x) into f. The denominator simplifies because the constants cancel.')
        k = r.int(2, 6)
        ar = s*s*(1-R(1, k))
        P = q.part(rf'<p>Hence find the area of the region enclosed by the graph of $y=(f\circ g)(x)$, the line $y={q.g("a", a)}$, the $y$-axis and the line $x={q.g("u", ln(k))}$.</p>', 3).ans('value', ar)
        P.step(rf'$\int_0^{{\ln {k}}}{c1(s*s)}{ex("-x")}\,\mathrm{{d}}x$', 'M1').step(rf'$=\left[-{c1(s*s)}{ex("-x")}\right]_0^{{\ln {k}}}$', 'A1', (sp.diff(-s*s*sp.exp(-x), x), h - a)).step(f'area $={tx(ar)}$', 'A1', (sp.integrate(h-a, (x, 0, ln(k))), ar)).note('The region lies between the curve and a horizontal line, so subtract the line before you integrate.')
        rt = f'x{LT}{a-s}{OR}{a}{LT}x{LT}{a+s}'
        P = q.part('<p>Find the set of values of $x$ for which $f(x)>x$.</p>', 2).ans('region', [(-oo, sp.Integer(a-s)), (sp.Integer(a), sp.Integer(a+s))], rt).step('uses the sketch, or the sign of $f(x)-x$ on each side of the asymptote', '(M1)').step(f'${rt}$', 'A1').slip([(sp.Integer(a-s), sp.Integer(a)), (sp.Integer(a+s), oo)], 'That is where the graph is below the line.')
        P.note('Read it from the sketch. The answer can change at the crossing points and also at the vertical asymptote.')
    else:
        A, h, k = r.choice([2, 3, 4]), r.nz(-4, 4), r.int(-6, 6)
        up = r.choice([True, False])
        w = r.int(1, 6)
        need(w*w % A == 0 and k != 0)
        d = A*h*h + k - w*w//A
        n = r.int(1, 3)
        need(d != 0 and abs(d) < 60)
        f = A*(x-h)**2 + k
        sq = rf'{A}\left(x{signed(-h)}\right)^2{signed(k)}'
        full = lin([(A, 'x^2'), (-2*A*h, 'x'), (A*h*h+k, '')])
        need(A*h*h + k != 0)
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", sp.expand(f), full)}$, where $x\\in\\mathbb{{R}}$.</p>'
        P = q.part(f'<p>Show that $f(x)={q.g("f2", f, sq)}$.</p>', 2).proof()
        P.step(rf'attempt to complete the square: ${A}\left(x^2{signed(-2*h) if abs(h) > 0 else ""}x\right){signed(A*h*h+k)}$', 'M1', (A*(x**2-2*h*x) + A*h*h + k, sp.expand(f))).step(rf'$={A}\left(\left(x{signed(-h)}\right)^2-{h*h}\right){signed(A*h*h+k)}$', 'A1', (A*((x-h)**2-h*h) + A*h*h + k, sp.expand(f))).step(f'$f(x)={sq}$', 'AG').note('You may also expand the right-hand side, as long as you show every term.')
        dirs = f'{abs(h)} unit{"s" if abs(h) > 1 else ""} {"right" if h > 0 else "left"} and {abs(k)} unit{"s" if abs(k) > 1 else ""} {"up" if k > 0 else "down"}'
        P = q.part(f'<p>Describe a sequence of transformations that maps the graph of $y=x^{S("2")}$ onto the graph of $y=f(x)$.</p>', 3).proof()
        P.step(f'a vertical stretch with scale factor ${A}$', 'A1').step(f'a translation', 'A1').step(rf'by the vector $\begin{{pmatrix}}{h}\\{k}\end{{pmatrix}}$, that is, {dirs}', 'A1').step('<i>Accept other correct sequences in a correct order.</i>').note('Name each transformation and give its size and direction. The stretch must come before the vertical translation.')
        sg = r'\geq' if up else r'\leq'
        P = q.part(f'<p>The function $g$ is defined by $g(x)=f(x)$, for $x{sg} m$.</p><p>Write down the {"least" if up else "greatest"} value of $m$ for which $g$ has an inverse function.</p>', 1).ans('value', sp.Integer(h), f'm={h}').step(f'$m={h}$', 'A1').note('A quadratic is one-to-one on either side of its axis of symmetry.')
        rad = rf'\sqrt{{\frac{{x{signed(-k)}}}{{{A}}}}}'
        G = h + (1 if up else -1)*sp.sqrt((x-k)/A)
        Gt = f'{h}{"+" if up else "-"}{rad}'
        P = q.part(f'<p>For this value of $m$, find an expression for ${inv_("g").replace("1", S("1"))}(x)$ and state its domain.</p>', 4).ans('expr', G, Gt).ans('region', [(sp.Integer(k), oo)], rf'x\geq {k}')
        P.step(rf'$\left(x{signed(-h)}\right)^2=\frac{{y{signed(-k)}}}{{{A}}}$', 'M1').step(rf'$x={h}\pm\sqrt{{\frac{{y{signed(-k)}}}{{{A}}}}}$', 'A1').step(rf'${inv_("g")}(x)={Gt}$, because $x{sg} {h}$', 'A1', (sp.expand(f.subs(x, G)), x)).step(rf'domain $x\geq {k}$', 'A1')
        P.slip(h - (1 if up else -1)*sp.sqrt((x-k)/A), 'You chose the wrong square root. The inverse must give values in the domain of g.').note('Use the completed square to make x the subject. Then choose the sign of the root from the domain of g.')
        t1, t2 = sorted((-2*A*h - 2*w, -2*A*h + 2*w))
        P = q.part(f'<p>The line $y=tx{signed(d).replace(str(abs(d)), "")}{q.g("d", abs(d))}$ is a tangent to the graph of $f$. Find the possible values of $t$.</p>', 4).ans('set', [sp.Integer(t1), sp.Integer(t2)], f't={t1},\\;t={t2}')
        B, C = -2*A*h, A*h*h + k - d
        P.step(rf'attempt to equate the line and the curve: ${lin([(A, "x^2")])}+\left({B}-t\right)x+{C}=0$', 'M1').step('recognises that the discriminant is zero', 'M1').step(rf'$\left({B}-t\right)^2-4\times {A}\times {C}=0$', 'A1', ((B-t1)**2, 4*A*C), ((B-t2)**2, 4*A*C)).step(f'$t={t1},\\;t={t2}$', 'A1')
        P.note('A tangent meets the curve once, so the equation for the meeting point has a repeated root: its discriminant is zero.')
        P = q.part('<p>Hence write down the set of values of $t$ for which this line does not meet the graph of $f$.</p>', 1).ans('interval', (sp.Integer(t1), sp.Integer(t2)), f'{t1}{LT}t{LT}{t2}').step(f'${t1}{LT}t{LT}{t2}$', 'A1').note('The discriminant is negative between the two values from the part before.')
        ar = R(4, 3)*A*n**3
        P = q.part(f'<p>Find the area of the region enclosed by the graph of $f$ and the line $y={q.g("L", k + A*n*n)}$.</p>', 4).ans('value', ar)
        x1, x2 = h-n, h+n
        P.step(rf'attempt to find where they meet: $\left(x{signed(-h)}\right)^2={n*n}$, so $x={x1}$ and $x={x2}$', 'M1A1', (f.subs(x, x1), k+A*n*n), (f.subs(x, x2), k+A*n*n)).step(rf'$\int_{{{x1}}}^{{{x2}}}\left({A*n*n}-{A}\left(x{signed(-h)}\right)^2\right)\mathrm{{d}}x$', '(M1)').step(f'area $={tx(ar)}$', 'A1', (sp.integrate(k+A*n*n-f, (x, x1, x2)), ar))
        P.note('Line minus curve, between the two meeting points. The completed square makes both the limits and the integral quick.')


@family('func.related_graphs', 'Graphs related to a given graph',
        {'reciprocal': ['AHL2.16', 'AHL2.13', 'AHL1.11', 'SL2.6', 'SL5.10'], 'modulus': ['AHL2.16', 'AHL5.12', 'SL2.3', 'SL5.11', 'AHL2.15'], 'hidden_quadratic': ['SL2.9', 'AHL2.16', 'SL2.7', 'SL2.11', 'SL5.10']},
        (1,), 'B', {'reciprocal': 3, 'modulus': 4, 'hidden_quadratic': 4}, points='')
def related_graphs(q, r, route):
    if route == 'reciprocal':
        r1 = r.nz(-6, 4)
        d = r.int(2, 6)
        r2 = r1 + d
        need(r2 != 0 and abs(r2) <= 6)
        f = sp.expand((x-r1)*(x-r2))
        h, k = R(r1+r2, 2), -R(d*d, 4)
        ft = lin([(1, 'x^2'), (-(r1+r2), 'x'), (r1*r2, '')])
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, ft)}$, where $x\\in\\mathbb{{R}}$.</p>'
        fF = sp.lambdify(x, f)
        P = q.part('<p>Sketch the graph of $y=f(x)$, showing the coordinates of the axis intercepts and of the vertex.</p>', 4).proof()
        W = max(d*.95, abs(float(h)) + .8)
        kk = float(-k)
        hi = max(1.2*kk, 1.25*r1*r2, 2)
        g = Axes(float(h)-W, float(h)+W, -1.25*kk, hi, 290, 220).plot(fF)
        g.dot(r1, 0).dot(r2, 0).dot(0, r1*r2).dot(float(h), -kk)
        P.step('{FIG}').figure = g.svg()
        P.step('a parabola opening upwards', 'A1').step(f'crosses the $x$-axis at ${pt(r1, 0)}$ and ${pt(r2, 0)}$', 'A1', (f.subs(x, r1), 0), (f.subs(x, r2), 0)).step(f'crosses the $y$-axis at ${pt(0, r1*r2)}$', 'A1').step(f'vertex at ${pt(tx(h), tx(k))}$', 'A1', (f.subs(x, h), k)).note('Factorize to find the roots. The vertex is halfway between them.')
        P = q.part(r'<p>Sketch the graph of $y=\dfrac{⟦!¦1⟧}{f(x)}$, showing the asymptotes with their equations and the coordinates of the local maximum point.</p>', 4).proof()
        top = 4/kk + .6/kk
        g = Axes(float(h)-1.35*W, float(h)+1.35*W, -top, top, 300, 230).plot(lambda u: 1/fF(u)).vline(r1, f'x={r1}').vline(r2, f'x={r2}').dot(float(h), -1/kk)
        P.step('{FIG}').figure = g.svg()
        P.step(f'vertical asymptotes $x={r1}$ and $x={r2}$', 'A1').step('horizontal asymptote $y=0$', 'A1').step('outer branches above the $x$-axis and the middle branch below it', 'A1').step(f'local maximum at ${pt(tx(h), tx(1/k))}$', 'A1', (1/f.subs(x, h), 1/k))
        P.note('Zeros of f become vertical asymptotes, and a minimum of f with a negative value becomes a local maximum of 1/f at the same x.')
        ct = rf'{tx(1/k)}{LT}c\leq 0'
        P = q.part(r'<p>Find the set of values of $c$ for which the equation $\dfrac{⟦!¦1⟧}{f(x)}=c$ has no real solutions.</p>', 2).ans('interval', (1/k, sp.Integer(0)), ct).step('considers horizontal lines on the sketch in part (b)', '(M1)').step(f'${ct}$', 'A1').note('Slide a horizontal line up your sketch. It misses the graph between the local maximum and the x-axis, and also on the x-axis itself.')
        br = lambda c: rf'x{signed(-c)}'
        P = q.part(rf'<p>Find the values of the constants $A$ and $B$ for which $\dfrac{{{S("1")}}}{{f(x)}}=\dfrac{{A}}{{{q.g("d1", x-r1, br(r1))}}}+\dfrac{{B}}{{{q.g("d2", x-r2, br(r2))}}}$.</p>', 3)
        P.ans('value', -R(1, d), f'A={tx(-R(1, d))}', names=('A',)).ans('value', R(1, d), f'B={tx(R(1, d))}', names=('B',))
        P.step(rf'$1=A\left({br(r2)}\right)+B\left({br(r1)}\right)$', 'M1').step(f'$A={tx(-R(1, d))}$', 'A1', (-R(1, d)*(r1-r2), 1)).step(f'$B={tx(R(1, d))}$', 'A1').note('Multiply by both brackets, then substitute the x-value that makes each bracket zero.')
        u = r2 + r.int(1, 3)
        v = u + r.int(1, 4)
        base = R((v-r2)*(u-r1), (v-r1)*(u-r2))
        need(base.p < 60 and base.q < 60)
        ar = ln(base)/d
        at = rf'{fr(1, d)}\ln {tx(base) if base.q == 1 else chr(92) + "left(" + tx(base) + chr(92) + "right)"}'
        P = q.part(rf'<p>Hence find the exact area of the region enclosed by the graph of $y=\dfrac{{{S("1")}}}{{f(x)}}$, the $x$-axis and the lines $x={q.g("u", u)}$ and $x={q.g("v", v)}$. Give your answer in the form $m\ln n$, where $m,\,n\in\mathbb{{Q}}$.</p>', 4).ans('value', ar, at)
        P.step(rf'${fr(1, d)}\int_{{{u}}}^{{{v}}}\left(\frac{{1}}{{{br(r2)}}}-\frac{{1}}{{{br(r1)}}}\right)\mathrm{{d}}x$', 'M1').step(rf'$={fr(1, d)}\left[\ln\left({br(r2)}\right)-\ln\left({br(r1)}\right)\right]_{{{u}}}^{{{v}}}$', 'A1', (sp.simplify(sp.diff((ln(x-r2)-ln(x-r1))/d, x) - 1/f), 0)).step(rf'${fr(1, d)}\left(\ln {tx(R(v-r2, v-r1)) if R(v-r2, v-r1).q == 1 else fr(v-r2, v-r1)}-\ln {fr(u-r2, u-r1)}\right)$', 'A1', ((ln(R(v-r2, v-r1))-ln(R(u-r2, u-r1)))/d, ar)).step(f'area $={at}$', 'A1')
        P.note('Use the partial fractions from part (d). Combine the logarithms into one at the end.')
        P = q.part('<p>Find the set of values of $c$ for which the equation $|f(x)|=c$ has exactly four real solutions.</p>', 2).ans('interval', (sp.Integer(0), -k), f'0{LT}c{LT}{tx(-k)}').step('considers the graph of $y=|f(x)|$, where the part below the $x$-axis is reflected', '(M1)').step(f'$0{LT}c{LT}{tx(-k)}$', 'A1').note('After the reflection the vertex becomes a local maximum. A horizontal line below it meets the graph four times.')
    elif route == 'modulus':
        a = r.int(2, 16)
        n = r.int(1, a-1)
        m = R(a, 2)
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", x*sp.Abs(x-a), f"x|x-{a}|")}$, where $x\\in\\mathbb{{R}}$.</p>'
        P = q.part(f'<p>Write down an expression for $f(x)$ without a modulus sign, for $x\\geq {q.g("a", a)}$ and for $x<{q.g("a", a)}$.</p>', 2).ans('expr', x**2 - a*x, f'x^2-{a}x', names=(f'x ≥ {a}',)).ans('expr', a*x - x**2, f'{a}x-x^2', names=(f'x < {a}',))
        P.step(f'for $x\\geq {a}$: $f(x)=x^2-{a}x$', 'A1').step(f'for $x{LT}{a}$: $f(x)={a}x-x^2$', 'A1').note('Where the inside of the modulus is negative, change its sign.')
        P = q.part('<p>Sketch the graph of $f$, showing the axis intercepts and the coordinates of the local maximum point.</p>', 3).proof()
        F = lambda u: u*abs(u-a)
        g = Axes(-.35*a, 1.42*a, -.45*a*a*.8, .62*a*a, 300, 220).plot(F).dot(a/2, a*a/4).dot(a, 0).dot(0, 0)
        P.step('{FIG}').figure = g.svg()
        P.step(f'passes through ${pt(0, 0)}$ and meets the $x$-axis at ${pt(a, 0)}$ with a sharp corner there', 'A1').step('correct shape: increasing, then decreasing to the corner, then increasing', 'A1').step(f'local maximum at ${pt(tx(m), tx(m*m))}$', 'A1', (a*m - m*m, m*m)).note(f'Draw each parabola only on its own side of x = {a}. The maximum belongs to the left-hand piece.')
        P = q.part('<p>Find the set of values of $c$ for which the equation $f(x)=c$ has exactly three solutions.</p>', 2).ans('interval', (sp.Integer(0), m*m), f'0{LT}c{LT}{tx(m*m)}').step('considers horizontal lines on the sketch', '(M1)').step(f'$0{LT}c{LT}{tx(m*m)}$', 'A1').note('Count where a horizontal line crosses your sketch. At the two end values there are only two solutions.')
        P = q.part(f'<p>Show that $f$ is continuous at $x={q.g("a", a)}$, but not differentiable at $x={q.g("a", a)}$.</p>', 4).proof()
        lim = lambda s: rf'\lim_{{x\to {a}^{s}}}'
        P.step(rf'${lim("-")}f(x)={a}\times {a}-{a}^2=0$ and ${lim("+")}f(x)={a}^2-{a}\times {a}=0$', 'M1').step(f'both limits are equal to $f({a})$, so $f$ is continuous at $x={a}$', 'R1').step(rf'the gradient on the left is ${a}-2\times {a}=-{a}$ and the gradient on the right is $2\times {a}-{a}={a}$', 'A1', (sp.diff(a*x-x**2, x).subs(x, a), -a), (sp.diff(x**2-a*x, x).subs(x, a), a)).step(f'the gradients are different, so $f$ is not differentiable at $x={a}$', 'R1')
        P.note('Continuous: both one-sided limits equal the value of the function. Differentiable: the gradients from the two sides must also agree.')
        ar = R(a**3, 6)
        P = q.part('<p>Find the area of the region enclosed by the graph of $f$ and the $x$-axis.</p>', 3).ans('value', ar).step(rf'$\int_0^{{{a}}}\left({a}x-x^2\right)\mathrm{{d}}x$', 'M1').step(rf'$=\left[{fr(f"{a}x^2", 2) if a % 2 else cf(R(a, 2)) + "x^2"}-\frac{{x^3}}{{3}}\right]_0^{{{a}}}$', 'A1', (sp.diff(m*x**2-x**3/3, x), a*x-x**2)).step(f'area $={tx(ar)}$', 'A1').note('Only the left-hand piece encloses a region with the x-axis, between the two zeros.')
        nn = cf(n) + 'x'
        st = f'x=0,\\;x={a-n},\\;x={a+n}'
        P = q.part(f'<p>Solve the equation $f(x)={q.g("ln", n*x, nn)}$.</p>', 3).ans('set', [sp.Integer(0), sp.Integer(a-n), sp.Integer(a+n)], st).step(rf'$x\left(|x-{a}|-{n}\right)=0$', 'M1').step(rf'$x=0$ or $x-{a}=\pm {n}$', 'A1').step(f'${st}$', 'A1', ((a-n)*n, n*(a-n)), ((a+n)*n, n*(a+n)))
        P.slip([sp.Integer(a-n), sp.Integer(a+n)], 'You divided by x and lost the solution x = 0.').note('Do not divide by x. Take everything to one side and factorize, so that x = 0 is not lost.')
        rt = f'0{LT}x{LT}{a-n}{OR}x{GT}{a+n}'
        P = q.part(f'<p>Hence solve the inequality $f(x)>{q.g("ln", n*x, nn)}$.</p>', 2).ans('region', [(sp.Integer(0), sp.Integer(a-n)), (sp.Integer(a+n), oo)], rt).step(f'considers where the graph of $f$ is above the line $y={nn}$', '(M1)').step(f'${rt}$', 'A1').slip([(-oo, sp.Integer(0)), (sp.Integer(a-n), sp.Integer(a+n))], 'That is where the graph is below the line.').note('Add the line to your sketch. The three solutions from the part before are the only places where the answer can change.')
    else:
        a, b = sorted(r.sample(range(1, 13), 2))
        if r.int(0, 2) == 0:
            a = r.int(1, 2)
            b = r.int(6*a, 15)
        D = R((b-a)**2, 4)
        need(D != a*b)
        f = sp.exp(2*x) - (a+b)*sp.exp(x) + a*b
        ft = f'{ex("2x")}-{a+b}{ex("x")}+{a*b}'
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, ft)}$, where $x\\in\\mathbb{{R}}$.</p>'
        Ls = lambda v: '0' if v == 1 else rf'\ln {tx(v)}' if sp.sympify(v).q == 1 else rf'\ln {tx(v)}'
        rt = f'x={Ls(a)},\\;x={Ls(b)}'
        P = q.part(f'<p>Solve the equation $f(x)={S("0")}$.</p>', 3).ans('set', [ln(a), ln(b)], rt).step(f'recognises a quadratic in ${ex("x")}$', 'M1').step(rf'$\left({ex("x")}-{a}\right)\left({ex("x")}-{b}\right)=0$', 'A1', (sp.expand((sp.exp(x)-a)*(sp.exp(x)-b)), f)).step(f'${rt}$', 'A1').note('Let u be the exponential, so its square is e²ˣ. Solve for u, then take logarithms.')
        M = R(a+b, 2)
        P = q.part('<p>Find the coordinates of the minimum point on the graph of $f$.</p>', 4).ans('tuple', (ln(M), -D), pt(Ls(M), tx(-D)))
        P.step(rf"$f'(x)=2{ex('2x')}-{a+b}{ex('x')}$", 'A1', (sp.diff(f, x), 2*sp.exp(2*x)-(a+b)*sp.exp(x))).step(rf"$f'(x)=0$, so ${ex('x')}={tx(M)}$", 'M1').step(f'$x={Ls(M)}$', 'A1').step(f'$y={tx(-D)}$, so the point is ${pt(Ls(M), tx(-D))}$', 'A1', (M*M-(a+b)*M+a*b, -D))
        P.note('The exponential is never zero, so divide it out. For the y-coordinate, use the value of eˣ directly instead of the logarithm.')
        P = q.part('<p>Write down the equation of the horizontal asymptote of the graph of $f$.</p>', 1).ans('value', sp.Integer(a*b), f'y={a*b}').step(f'$y={a*b}$', 'A1').note('As x becomes large and negative, both exponentials tend to 0.')
        P = q.part('<p>Sketch the graph of $f$, showing the asymptote, the axis intercepts and the minimum point.</p>', 3).proof()
        x0, x1 = min(-1.2, math.log(a) - 2.6), math.log(b) + .45
        F = lambda u: math.exp(2*u) - (a+b)*math.exp(u) + a*b
        yi = (1-a)*(1-b)
        hi = max(1.35*a*b, float(D))
        g = Axes(x0, x1, -1.25*float(D), hi, 310, 220).plot(F).hline(a*b).dot(math.log(float(M)), -float(D)).dot(math.log(a), 0).dot(math.log(b), 0)
        P.step('{FIG}').figure = g.svg()
        P.step(f'approaches $y={a*b}$ from below on the left and increases without limit on the right', 'A1').step(f'crosses the $x$-axis at ${rt.replace("x=", "")}$ and the $y$-axis at ${yi}$', 'A1', (f.subs(x, 0), yi)).step(f'a single minimum point, at ${pt(Ls(M), tx(-D))}$', 'A1').note('Draw the asymptote first, then the minimum and the intercepts, and join them with one smooth curve.')
        P = q.part('<p>The graph of $f$ is translated by the vector $\\begin{pmatrix}⟦!¦0⟧\\\\t\\end{pmatrix}$, so that the $x$-axis is a tangent to the new graph. Find the value of $t$.</p>', 2).ans('value', D, f't={tx(D)}').step('the minimum point must move to the $x$-axis', '(M1)').step(f'$t={tx(D)}$', 'A1').note('Touching the x-axis means that the least value of the new function is 0.')
        lo = min(D, sp.Integer(a*b))
        P = q.part('<p>Find the set of values of $c$ for which the equation $|f(x)|=c$ has exactly four solutions.</p>', 2).ans('interval', (sp.Integer(0), lo), f'0{LT}c{LT}{tx(lo)}').step('considers the graph of $y=|f(x)|$, with the part below the $x$-axis reflected', '(M1)').step(f'$0{LT}c{LT}{tx(lo)}$, because the line must be below both the reflected minimum, ${tx(D)}$, and the asymptote $y={a*b}$', 'A1')
        P.slip((sp.Integer(0), max(D, sp.Integer(a*b))), 'Above the lower of these two values, some of the crossings are lost.').note('The line has to cross four times, so it must stay below the reflected minimum and below the asymptote.')
        ar = R(b*b-a*a, 2) - a*b*ln(R(b, a))
        lt = Ls(R(b, a)) if R(b, a).q == 1 else rf'\ln\left({tx(R(b, a))}\right)'
        at = f'{tx(R(b*b-a*a, 2))}-{cf(a*b)}{lt}'
        P = q.part('<p>Find the exact area of the region enclosed by the graph of $f$ and the $x$-axis.</p>', 4).ans('value', ar, at)
        P.step(rf'$-\int_{{{Ls(a)}}}^{{{Ls(b)}}}\left({ft}\right)\mathrm{{d}}x$', 'M1').step(rf'$=-\left[\frac{{1}}{{2}}{ex("2x")}-{a+b}{ex("x")}+{a*b}x\right]_{{{Ls(a)}}}^{{{Ls(b)}}}$', 'A1', (sp.diff(sp.exp(2*x)/2-(a+b)*sp.exp(x)+a*b*x, x), f)).step(rf'$-\frac{{1}}{{2}}\left({b*b}-{a*a}\right)+{a+b}\left({b}-{a}\right)-{cf(a*b)}{lt}$', 'M1', (-R(b*b-a*a, 2) + (a+b)*(b-a) - a*b*ln(R(b, a)), ar)).step(f'area $={at}$', 'A1')
        P.note('The region is below the x-axis, so change the sign of the integral. Powers of e with logarithms turn back into whole numbers.')


@family('calc.tangent_study', 'Tangents, normals and areas',
        {'parabola': ['SL5.4', 'SL2.1', 'SL5.3', 'SL5.5', 'SL5.11'], 'cubic': ['SL5.4', 'SL5.3', 'AHL2.12', 'SL5.11', 'SL1.6'], 'hyperbola': ['SL5.4', 'SL2.8', 'SL2.1', 'SL5.11', 'AHL5.17']},
        (1,), 'B', {'parabola': 4, 'cubic': 5, 'hyperbola': 4}, points='ABOPQRT')
def tangent_study(q, r, route):
    if route == 'parabola':
        a, ps = r.choice([(R(1, 8), (2, 4, 8, 1)), (R(1, 6), (1, 3, 9)), (R(1, 4), (1, 2, 4, 8)), (R(1, 2), (R(1, 2), 1, 2, 3)), (sp.Integer(1), (R(1, 4), R(1, 2), 1)), (sp.Integer(2), (R(1, 4), R(1, 2)))])
        c, q0 = r.int(-6, 8), -sp.sympify(r.choice(ps))
        q1 = -1/(4*a*a*q0)
        f = a*x**2 + c
        cc = signed(c) if c else ''
        co = lambda k, s: cf(k) + s if k.q == 1 else (fr(s if k.p == 1 else f'{k.p}{s}', k.q))
        ft = co(a, 'x^2') + cc
        q.stem = f'<p>The curve $C$ has equation $y={q.g("f", f, ft)}$. The points $P$ and $Q$ lie on $C$ and have $x$-coordinates $p$ and $q$ respectively, where $p\\neq q$.</p>'
        tg = 2*a*p*x - a*p**2 + c
        tt = f'{co(2*a, "px")}-{co(a, "p^2")}{cc}'
        P = q.part(f'<p>Show that the tangent to $C$ at $P$ has equation $y={q.g("tg", tg, tt)}$.</p>', 3).proof()
        P.step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={co(2*a, "x")}$, so the gradient at $P$ is ${co(2*a, "p")}$', 'A1', (sp.diff(f, x), 2*a*x)).step(rf'attempt to use the point: $y-\left({co(a, "p^2")}{cc}\right)={co(2*a, "p")}\left(x-p\right)$', 'M1').step(f'$y={co(2*a, "px")}-{co(2*a, "p^2")}+{co(a, "p^2")}{cc}$', 'A1', (2*a*p*x - 2*a*p**2 + a*p**2 + c, tg)).step(f'$y={tt}$', 'AG')
        P.note('Gradient at the point first, then the equation of a line through the point. Show the expansion before you simplify.')
        ty = f'{co(a, "pq")}{cc}'
        P = q.part('<p>The tangents to $C$ at $P$ and $Q$ meet at the point $T$. Find the coordinates of $T$ in terms of $p$ and $q$.</p>', 4).ans('expr', (p+q_)/2, r'\frac{p+q}{2}', names=('x-coordinate',)).ans('expr', a*p*q_ + c, ty, names=('y-coordinate',))
        P.step(f'${tt}={tt.replace("p", "q")}$', 'M1').step(rf'${co(2*a, "x")}\left(p-q\right)={co(a, "")if a != 1 else ""}\left(p^2-q^2\right)$'.replace(r'\frac{}', r'\frac{1}'), 'A1').step(r'$x=\frac{p+q}{2}$', 'A1', (tg.subs(x, (p+q_)/2), tg.subs(p, q_).subs(x, (p+q_)/2))).step(rf'$y={ty}$', 'A1', (tg.subs(x, (p+q_)/2), a*p*q_ + c))
        P.note('The second tangent has the same equation with q in place of p. Factorize the difference of two squares, then divide by p − q.')
        yl = c - 1/(4*a)
        P = q.part(f'<p>The tangents to $C$ at $P$ and $Q$ are perpendicular. Show that $T$ lies on the line $y={q.g("yl", yl)}$.</p>', 3).proof()
        P.step(rf'${co(2*a, "p")}\times {co(2*a, "q")}=-1$', 'M1').step(rf'$pq={tx(-1/(4*a*a))}$', 'A1', (4*a*a*(-1/(4*a*a)), -1)).step(rf'the $y$-coordinate of $T$ is ${cf(a) if a.q == 1 else tx(a)}\left({tx(-1/(4*a*a))}\right){cc}$', 'A1', (a*(-1/(4*a*a)) + c, yl)).step(f'$y={tx(yl)}$', 'AG').note('Perpendicular gradients multiply to −1. That gives the value of pq, which is all you need for the y-coordinate.')
        s6 = R(a, 6)
        Ar = s6*(q_-p)**3
        cub = r'\left(q-p\right)^3'
        art = fr(cub if s6.p == 1 else f'{s6.p}{cub}', s6.q)
        P = q.part(f'<p>Given that $q>p$, show that the area of the region enclosed by $C$ and the line segment $[PQ]$ is ${q.g("Ar", Ar, art)}$.</p>', 5).proof()
        pre = '' if a == 1 else tx(a)
        P.step(rf'the line $(PQ)$ has gradient ${pre}\left(p+q\right)$ and equation $y={pre}\left(p+q\right)x-{co(a, "pq")}{cc}$', 'M1A1', (a*(p+q_)*p - a*p*q_ + c, f.subs(x, p)), (a*(p+q_)*q_ - a*p*q_ + c, f.subs(x, q_)))
        P.step(rf'area $=\int_p^q\left({pre}\left(p+q\right)x-{co(a, "pq")}-{co(a, "x^2")}\right)\mathrm{{d}}x$', 'M1').step(rf'$={pre}\left[\frac{{\left(p+q\right)x^2}}{{2}}-pqx-\frac{{x^3}}{{3}}\right]_p^q$', 'A1', (sp.diff(a*((p+q_)*x**2/2 - p*q_*x - x**3/3), x), a*(p+q_)*x - a*p*q_ - a*x**2)).step(rf'${pre}\times\frac{{q^3-3q^2p+3qp^2-p^3}}{{6}}$', 'A1', (sp.expand(a*(q_**3-3*q_**2*p+3*q_*p**2-p**3)/6), sp.expand(Ar))).step(f'area $={art}$', 'AG')
        P.note('Chord minus curve. Collect the terms over 6 and look for the expansion of a cube.')
        ex_ = Ar.subs({p: q0, q_: q1})
        P = q.part(f'<p>The tangents to $C$ at $P$ and $Q$ are perpendicular and $p={q.g("p0", q0)}$. Find the value of $q$ and hence the area of the region in part (d).</p>', 3).ans('value', q1, f'q={tx(q1)}', names=('q',)).ans('value', ex_, names=('area',))
        P.step(rf'$q={tx(q1)}$', 'A1', (4*a*a*q0*q1, -1)).step(rf'attempt to substitute both values: ${fr(1 if s6.p == 1 else s6.p, s6.q)}\left({tx(q1)}{signed(-q0)}\right)^3$', 'M1', (s6*(q1-q0)**3, ex_)).step(f'area $={tx(ex_)}$', 'A1').note('Use the value of pq from part (c), then the result printed in part (d).')
    elif route == 'cubic':
        a, b = r.int(1, 12), r.int(-6, 6)
        f = x**3 - a*x + b
        ft = lin([(1, 'x^3'), (-a, 'x'), (b, '')])
        bb = signed(b) if b else ''
        q.stem = f'<p>The curve $C$ has equation $y={q.g("f", f, ft)}$. The point $P$ lies on $C$ and has $x$-coordinate $t$, where $t>{S("0")}$.</p>'
        tg = (3*t**2-a)*x - 2*t**3 + b
        tt = rf'\left(3t^2-{a}\right)x-2t^3{bb}'
        P = q.part(f'<p>Show that the tangent to $C$ at $P$ has equation $y={q.g("tg", tg, tt)}$.</p>', 3).proof()
        P.step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}=3x^2-{a}$, so the gradient at $P$ is $3t^2-{a}$', 'A1', (sp.diff(f, x), 3*x**2-a)).step(rf'$y-\left({lin([(1, "t^3"), (-a, "t"), (b, "")])}\right)=\left(3t^2-{a}\right)\left(x-t\right)$', 'M1').step(rf'$y=\left(3t^2-{a}\right)x-3t^3+{cf(a)}t+t^3-{cf(a)}t{bb}$', 'A1', ((3*t**2-a)*x - 3*t**3 + a*t + t**3 - a*t + b, tg)).step(f'$y={tt}$', 'AG').note('Gradient at the point, then the equation of a line through the point. Expand fully before you collect terms.')
        P = q.part('<p>The tangent to $C$ at $P$ meets $C$ again at the point $Q$. Show that the $x$-coordinate of $Q$ is $-⟦!¦2⟧t$.</p>', 4).proof()
        P.step(f'attempt to equate the curve and the tangent', 'M1').step('$x^3-3t^2x+2t^3=0$', 'A1', (sp.expand(f-tg), x**3-3*t**2*x+2*t**3)).step('recognises that $x=t$ is a repeated root', 'M1').step(r'$\left(x-t\right)^2\left(x+2t\right)=0$', 'A1', (sp.expand((x-t)**2*(x+2*t)), x**3-3*t**2*x+2*t**3)).step('the $x$-coordinate of $Q$ is $-2t$', 'AG').note('The line touches the curve at P, so (x − t)² must be a factor. The constant term then gives the third factor.')
        t0 = r.int(1, 3)
        y0 = b - 2*t0**3
        P = q.part(f'<p>Find the value of $t$ for which the tangent to $C$ at $P$ passes through the point ${q.g("K", (sp.Integer(0), sp.Integer(y0)), pt(0, y0))}$.</p>', 2).ans('value', sp.Integer(t0), f't={t0}').step(f'$-2t^3{bb}={y0}$', 'M1', (tg.subs({x: 0, t: t0}), y0)).step(f'$t={t0}$', 'A1').note('Substitute the point into the equation of the tangent from part (a).')
        P = q.part(r'<p>Show that the area of the region enclosed by $C$ and the tangent at $P$ is $⟦Ar¦\frac{27t^4}{4}⟧$.</p>', 5).proof()
        q.given['Ar'] = 27*t**4/4
        P.step(r'attempt to integrate the difference between the curve and the tangent', 'M1').step(r'area $=\int_{-2t}^{t}\left(x^3-3t^2x+2t^3\right)\mathrm{d}x$', 'A1').step(r'$=\left[\frac{x^4}{4}-\frac{3t^2x^2}{2}+2t^3x\right]_{-2t}^{t}$', 'A1', (sp.diff(x**4/4-3*t**2*x**2/2+2*t**3*x, x), x**3-3*t**2*x+2*t**3)).step(r'$\left(\frac{t^4}{4}-\frac{3t^4}{2}+2t^4\right)-\left(4t^4-6t^4-4t^4\right)$', 'M1A1', (t**4/4-3*t**4/2+2*t**4-(4*t**4-6*t**4-4*t**4), 27*t**4/4)).step(r'area $=\frac{27t^4}{4}$', 'AG')
        P.note('Curve minus tangent, from Q to P. You already have the difference as a cubic in part (b), so integrate that.')
        P = q.part('<p>The tangent to $C$ at $Q$ meets $C$ again at the point $R$.</p><p>Write down the $x$-coordinate of $R$ in terms of $t$, and hence find the area of the region enclosed by $C$ and the tangent at $Q$ in terms of $t$.</p>', 3).ans('expr', 4*t, '4t', names=('x-coordinate of R',)).ans('expr', 108*t**4, '108t^4', names=('area',))
        P.step('the $x$-coordinate of $R$ is $4t$', 'A1').step(r'replaces $t$ by $-2t$ in the result of part (d): $\frac{27\left(-2t\right)^4}{4}$', 'M1', (R(27)*(-2*t)**4/4, 108*t**4)).step('area $=108t^4$', 'A1').note('Parts (b) and (d) work for any starting point. Q has x-coordinate −2t, so replace t by −2t.')
        t1 = r.choice([1, 2, 3, 4])
        n = 3*t1*t1 - a
        need(n > 1 and t1 != t0)
        P = q.part(f'<p>Find the value of $t$ for which the normal to $C$ at $P$ is parallel to the line $x+{q.g("n", n)}y={S("0")}$.</p>', 3).ans('value', sp.Integer(t1), f't={t1}').step(rf'the gradient of the normal is $-\frac{{1}}{{{n}}}$, so the gradient of the tangent is ${n}$', '(M1)').step(f'$3t^2-{a}={n}$', 'A1', (3*t1**2-a, n)).step(f'$t={t1}$, since $t{GT}0$', 'A1').note('Find the gradient of the given line, then use the negative reciprocal to get the gradient of the tangent.')
    else:
        k = r.choice([2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 18, 20, 24])
        n = r.choice([2, 3, 4])
        p0 = r.int(1, 6)
        W = R(k*k*(n-1), n*p0)
        need(W.q <= 3)
        q.stem = f'<p>The curve $C$ has equation $y={q.g("f", R(k)/x, fr(k, "x"))}$, where $x>{S("0")}$. The point $P$ lies on $C$ and has $x$-coordinate $p$.</p>'
        tg = -k*x/p**2 + 2*k/p
        tt = rf'-\frac{{{k}}}{{p^2}}x+\frac{{{2*k}}}{{p}}'
        P = q.part(f'<p>Show that the tangent to $C$ at $P$ has equation $y={q.g("tg", tg, tt)}$.</p>', 3).proof()
        P.step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}=-\frac{{{k}}}{{x^2}}$, so the gradient at $P$ is $-\frac{{{k}}}{{p^2}}$', 'A1', (sp.diff(R(k)/x, x), -k/x**2)).step(rf'$y-\frac{{{k}}}{{p}}=-\frac{{{k}}}{{p^2}}\left(x-p\right)$', 'M1').step(rf'$y=-\frac{{{k}}}{{p^2}}x+\frac{{{k}}}{{p}}+\frac{{{k}}}{{p}}$', 'A1', (-k*x/p**2 + k/p + k/p, tg)).step(f'$y={tt}$', 'AG').note('Write the function as a power of x to differentiate it. Show where the second k/p comes from.')
        P = q.part(f'<p>The tangent to $C$ at $P$ meets the $x$-axis at $A$ and the $y$-axis at $B$. The origin is $O$.</p><p>Show that the area of triangle $OAB$ is ${q.g("Ar", 2*k)}$ for all values of $p$.</p>', 3).proof()
        P.step(r'$A$ has $x$-coordinate $2p$', 'A1', (tg.subs(x, 2*p), 0)).step(rf'$B$ has $y$-coordinate $\frac{{{2*k}}}{{p}}$', 'A1').step(rf'area $=\frac{{1}}{{2}}\times 2p\times\frac{{{2*k}}}{{p}}$', 'M1', (R(1, 2)*2*p*2*k/p, 2*k)).step(f'area $={2*k}$, which does not depend on $p$', 'AG').note('Put y = 0 and then x = 0 into the tangent. The parameter must cancel in the area.')
        P = q.part('<p>Show that $P$ is the midpoint of $[AB]$.</p>', 2).proof().step(rf'the midpoint is $\left(\frac{{2p+0}}{{2}},\,\frac{{1}}{{2}}\times\frac{{{2*k}}}{{p}}\right)$', 'M1').step(rf'$=\left(p,\,\frac{{{k}}}{{p}}\right)$, which are the coordinates of $P$', 'A1').note('Average the coordinates of A and B, and compare with the point P.')
        rt = sp.sqrt(k)
        P = q.part('<p>Find the value of $p$ for which the normal to $C$ at $P$ passes through $O$.</p>', 3).ans('value', rt, f'p={tx(rt)}').step(rf'the gradient of the normal is $\frac{{p^2}}{{{k}}}$', 'A1').step(rf'equates this to the gradient of $(OP)$: $\frac{{p^2}}{{{k}}}=\frac{{{k}}}{{p^2}}$', 'M1').step(f'$p^4={k*k}$, so $p={tx(rt)}$', 'A1', (rt**4, k*k)).note('If the normal goes through the origin, it is the line OP. Compare the two gradients.')
        ar = k*(R(n*n-1, 2*n) - ln(n))
        at = rf'{tx(k*R(n*n-1, 2*n))}-{cf(k) if n != 4 else cf(2*k)}\ln {n if n != 4 else 2}'
        P = q.part(f'<p>The point $Q$ lies on $C$ and has $x$-coordinate ${q.g("n", n)}p$. Find the exact area of the region enclosed by $C$ and the line segment $[PQ]$, and hence state how this area depends on $p$.</p>', 5).ans('value', ar, at)
        P.step(rf'area of the trapezium under $[PQ]$: $\frac{{1}}{{2}}\left(\frac{{{k}}}{{p}}+\frac{{{k}}}{{{n}p}}\right)\left({n}p-p\right)={tx(k*R(n*n-1, 2*n))}$', 'M1A1', (sp.simplify(R(1, 2)*(k/p + k/(n*p))*(n*p-p)), k*R(n*n-1, 2*n)))
        P.step(rf'area under the curve: $\int_p^{{{n}p}}\frac{{{k}}}{{x}}\,\mathrm{{d}}x={k}\ln\left({n}p\right)-{k}\ln p={k}\ln {n}$', 'M1').step(f'area $={at}$', 'A1').step('the area does not change, because $p$ has cancelled', 'R1').note('The chord is above the curve, so subtract the area under the curve from the trapezium. The logarithm law removes p.')
        P = q.part(rf'<p>The region under $C$ between $x=p$ and $x={q.g("n", n)}p$ is rotated through ${S("2")}\pi$ radians about the $x$-axis. The volume of the solid formed is ${q.g("V", W*pi, cf(W) + chr(92) + "pi")}$. Find the value of $p$.</p>', 4).ans('value', sp.Integer(p0), f'p={p0}')
        P.step(rf'$\pi\int_p^{{{n}p}}\frac{{{k*k}}}{{x^2}}\,\mathrm{{d}}x$', 'M1').step(rf'$=\pi\left[-\frac{{{k*k}}}{{x}}\right]_p^{{{n}p}}$', 'A1').step(rf'$\frac{{{k*k}\pi}}{{p}}-\frac{{{k*k}\pi}}{{{n}p}}={cf(W)}\pi$', 'A1', (R(k*k, p0) - R(k*k, n*p0), W)).step(f'$p={p0}$', 'A1').note('Square the function before you integrate. The answer is a multiple of 1/p, so the last equation is short.')


WAVE = [(sp.sqrt(3), 1, sp.Integer(2), 6), (1, 1, sp.sqrt(2), 4), (1, sp.sqrt(3), sp.Integer(2), 3)]


def ang(v):
    v = sp.sympify(v)
    if v == 0:
        return '0'
    return ('' if v.p == 1 else str(v.p)) + r'\pi' if v.q == 1 else rf'\frac{{{"" if v.p == 1 else v.p}\pi}}{{{v.q}}}'


@family('trig.function_study', 'Trigonometric functions in depth',
        {'single_wave': ['AHL3.10', 'SL3.7', 'SL3.8', 'AHL2.16', 'SL5.10'], 'half_angles': ['SL3.6', 'SL3.5', 'SL3.8', 'AHL3.9', 'AHL3.11'], 'two_maxima': ['AHL3.11', 'SL3.6', 'SL5.6', 'SL5.8', 'SL3.7']},
        (1,), 'B', {'single_wave': 3, 'half_angles': 4, 'two_maxima': 4}, points='')
def trig_study(q, r, route):
    X_ = f'{S("0")}\\leq x\\leq {S("2")}\\pi'
    if route == 'single_wave':
        m = r.int(1, 4)
        u, v, rr, al = r.choice(WAVE)
        sg = r.choice([1, -1])
        A_ = m*rr
        a = R(1, al)
        f = m*u*sp.sin(x) + sg*m*v*sp.cos(x)
        ft = f'{cf(m*u)}\\sin x{"+" if sg > 0 else "-"}{cf(m*v)}\\cos x'
        arg = rf'x{"+" if sg > 0 else "-"}{ang(a)}'
        gt = rf'{tx(A_)}\sin\left({arg}\right)'
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, ft)}$, for ${X_}$.</p>'
        P = q.part(f'<p>Show that $f(x)={q.g("f2", A_*sp.sin(x + sg*a*pi), gt)}$.</p>', 3).proof()
        P.step(rf'attempt to use the compound angle identity: ${tx(A_)}\left(\sin x\cos {ang(a)}{"+" if sg > 0 else "-"}\cos x\sin {ang(a)}\right)$', 'M1').step(rf'$\cos {ang(a)}={tx(sp.cos(a*pi))}$ and $\sin {ang(a)}={tx(sp.sin(a*pi))}$', 'A1').step(rf'${tx(A_)}\times {tx(sp.cos(a*pi))}={tx(m*u)}$ and ${tx(A_)}\times {tx(sp.sin(a*pi))}={tx(m*v)}$', 'A1', (A_*sp.cos(a*pi), m*u), (A_*sp.sin(a*pi), m*v)).step(f'$f(x)={gt}$', 'AG')
        P.note('Expand the right-hand side with the compound angle identity from the formula booklet, then put in the exact values.')
        xm = R(1, 2) - sg*a
        P = q.part('<p>Find the maximum value of $f(x)$ and the value of $x$ for which it occurs.</p>', 3).ans('value', A_, names=('maximum value',)).ans('value', xm*pi, f'x={ang(xm)}', names=('x',))
        P.step(f'the maximum value is ${tx(A_)}$', 'A1').step(rf'${arg}=\frac{{\pi}}{{2}}$', 'M1', (xm + sg*a, R(1, 2))).step(f'$x={ang(xm)}$', 'A1').note('A sine is greatest when its angle is π/2. Use the single-sine form, not the original.')
        sv, base = r.choice([(R(1, 2), R(1, 6)), (-R(1, 2), -R(1, 6)), (sp.sqrt(2)/2, R(1, 4)), (-sp.sqrt(2)/2, -R(1, 4)), (sp.sqrt(3)/2, R(1, 3)), (-sp.sqrt(3)/2, -R(1, 3))])
        sol = sorted({(b_ - sg*a) % 2 for b_ in (base, 1-base)})
        need(len(sol) == 2 and 0 not in sol)
        w = sp.nsimplify(A_*sv)
        rt = f'x={ang(sol[0])},\\;x={ang(sol[1])}'
        P = q.part(f'<p>Solve the equation $f(x)={q.g("w", w)}$, for ${X_}$.</p>', 4).ans('set', [s*pi for s in sol], rt)
        P.step(rf'$\sin\left({arg}\right)={tx(sv)}$', 'M1', (w/A_, sv))
        want = sorted(s + sg*a for s in sol)
        P.step(rf'${arg}={ang(want[0])}$ or ${ang(want[1])}$', 'A1A1', (sp.sin(want[0]*pi), sv), (sp.sin(want[1]*pi), sv)).step(f'${rt}$', 'A1').note('Change the interval as well: find where the whole angle starts and ends, list every angle in that range, then solve for x.')
        P = q.part('<p>Sketch the graph of $f$, showing the $x$-intercepts and the coordinates of the maximum and minimum points.</p>', 3).proof()
        AF = float(A_)
        g = Axes(-.35, 6.9, -1.2*AF, 1.2*AF, 330, 210).plot(lambda s: AF*math.sin(s + sg*math.pi*float(a)), 0, 2*math.pi)
        z = sorted((n_ - sg*a) for n_ in range(-1, 4) if 0 <= n_ - sg*a <= 2)
        mn = xm + 1
        g.dot(float(xm)*math.pi, AF).dot(float(mn)*math.pi, -AF)
        for zz in z:
            g.dot(float(zz)*math.pi, 0)
        P.step('{FIG}').figure = g.svg()
        P.step('one complete sine wave with the correct start and end', 'A1').step(f'$x$-intercepts at $x={ang(z[0])}$ and $x={ang(z[1])}$', 'A1', *[(sp.sin((zz + sg*a)*pi), 0) for zz in z]).step(f'maximum at ${pt(ang(xm), tx(A_))}$ and minimum at ${pt(ang(mn), tx(-A_))}$', 'A1').note('The graph is a sine curve stretched vertically and moved sideways. Mark the zeros, maximum and minimum first.')
        ar = sp.expand(A_*(1 + sg*sp.cos(a*pi)))
        z0 = z[0]
        P = q.part('<p>Find the exact area of the region enclosed by the graph of $f$, the $x$-axis and the $y$-axis, for $⟦!¦0⟧\\leq x\\leq k$, where $k$ is the smallest $x$-intercept of the graph.</p>', 4).ans('value', ar)
        mns = '' if sg > 0 else '-'
        P.step(rf'${mns}\int_0^{{{ang(z0)}}}{gt}\,\mathrm{{d}}x$', 'M1').step(rf'$=\left[{"-" if sg > 0 else ""}{tx(A_)}\cos\left({arg}\right)\right]_0^{{{ang(z0)}}}$', 'A1').step((rf'$-{tx(A_)}\cos \pi+{tx(A_)}\cos {ang(a)}$' if sg > 0 else rf'${tx(A_)}\cos 0-{tx(A_)}\cos {ang(a)}$'), 'A1', ((-A_*sp.cos(pi) if sg > 0 else A_) + sg*A_*sp.cos(a*pi), ar)).step(f'area $={tx(ar)}$', 'A1')
        P.note('Integrate the single-sine form. ' + ('The upper limit makes the angle equal to π.' if sg > 0 else 'This region is below the x-axis, so change the sign.'))
        c = int(math.floor(AF)) + r.int(1, 4)
        N = r.choice([1, 2, 3, 4, 6, 10, 12])
        lo, hi = [sp.radsimp(sp.sympify(N)/(c + s*A_)) for s in (1, -1)]
        need(max(sp.fraction(sp.together(lo))[1], sp.fraction(sp.together(hi))[1]) < 60)
        rg = rf'{tx(lo)}\leq y\leq {tx(hi)}'
        P = q.part(rf'<p>The function $g$ is defined by $g(x)=\dfrac{{{q.g("N", N)}}}{{f(x)+{q.g("c", c)}}}$, for ${X_}$. Find the range of $g$.</p>', 3).ans('interval', (lo, hi), rg)
        P.step(rf'uses $-{tx(A_)}\leq f(x)\leq {tx(A_)}$', 'M1').step(rf'least value $\frac{{{N}}}{{{c}+{tx(A_)}}}$ and greatest value $\frac{{{N}}}{{{c}-{tx(A_)}}}$', 'A1', (N/(c+A_), lo), (N/(c-A_), hi)).step(f'${rg}$', 'A1').note('The fraction is smallest when its denominator is greatest. The denominator is never zero here, so there are no asymptotes.')
    elif route == 'half_angles':
        T = r'\tan\theta'
        P = q.part(rf'<p>Show that $\dfrac{{{S("1")}-\cos {S("2")}\theta}}{{\sin {S("2")}\theta}}=\tan\theta$, for ${S("0")}<\theta<\dfrac{{\pi}}{{{S("2")}}}$.</p>', 3).proof()
        P.step(r'attempt to use $\cos 2\theta=1-2\sin^2\theta$ and $\sin 2\theta=2\sin\theta\cos\theta$', 'M1').step(r'$\frac{2\sin^2\theta}{2\sin\theta\cos\theta}$', 'A1', (2*sp.sin(th)**2/(2*sp.sin(th)*sp.cos(th)), sp.tan(th))).step(r'$=\frac{\sin\theta}{\cos\theta}$', 'A1').step(r'$=\tan\theta$', 'AG').note('Choose the version of cos 2θ that makes the 1 disappear.')
        ph, val, k8 = r.choice([(R(1, 4), sp.sqrt(2)-1, R(1, 8)), (R(1, 6), 2-sp.sqrt(3), R(1, 12)), (R(3, 4), sp.sqrt(2)+1, R(3, 8)), (R(5, 6), 2+sp.sqrt(3), R(5, 12))])
        vt = {R(1, 8): r'\sqrt{2}-1', R(1, 12): r'2-\sqrt{3}', R(3, 8): r'\sqrt{2}+1', R(5, 12): r'2+\sqrt{3}'}[k8]
        P = q.part(rf'<p>Hence find the exact value of $\tan {q.g("ph", k8*pi, ang(k8))}$, giving your answer in its simplest form.</p>', 3).ans('value', val, vt)
        cs, sn = sp.cos(ph*pi), sp.sin(ph*pi)
        P.step(rf'uses part (a) with $2\theta={ang(ph)}$', 'M1').step(rf'$\frac{{1{"-" if cs > 0 else "+"}{tx(abs(cs))}}}{{{tx(sn)}}}$', 'A1', ((1-cs)/sn, val)).step(f'$={vt}$', 'A1').note('Double the angle you want: that gives an angle whose sine and cosine you know. Then rationalize the denominator.')
        a_, b_ = r.choice([(1, 3), (1, 4), (3, 5), (4, 5), (5, 13), (7, 25), (2, 3), (3, 4), (1, 5), (1, 9), (12, 13), (7, 9)])
        sb = sp.sqrt(b_*b_-a_*a_)
        tb = sp.radsimp((b_+a_)/sb)
        P = q.part(rf'<p>It is given that $\cos\beta={q.g("cb", -R(a_, b_), "-" + fr(a_, b_))}$, where $\dfrac{{\pi}}{{{S("2")}}}<\beta<\pi$. Use part (a) to find the exact value of $\tan\dfrac{{\beta}}{{{S("2")}}}$.</p>', 3).ans('value', tb)
        P.step(rf'$\sin\beta={tx(sb/b_)}$, positive because $\beta$ is in the second quadrant', 'A1', (sb**2/b_**2 + R(a_, b_)**2, 1)).step(rf'$\tan\frac{{\beta}}{{2}}=\frac{{1+{fr(a_, b_)}}}{{{tx(sb/b_)}}}$', 'M1', ((1+R(a_, b_))*b_/sb, tb)).step(rf'$\tan\frac{{\beta}}{{2}}={tx(tb)}$', 'A1').slip(sp.radsimp((b_-a_)/sb), 'The cosine is negative here, so 1 − cos β is greater than 1.').note('Find sin β from the cosine and the quadrant. The formula then needs no half-angle signs.')
        c, s0 = r.choice([(sp.Integer(1), R(1, 4)), (sp.Integer(2), R(1, 3)), (R(2, 3), R(1, 6))])
        ct = '' if c == 1 else tx(c)
        rt = f'x=0,\\;x={ang(s0)},\\;x={ang(1-s0)},\\;x=\\pi'
        P = q.part(rf'<p>Solve the equation $\tan x={q.g("eq", c*sp.sin(2*x), ct + chr(92) + "sin 2x")}$, for ${S("0")}\leq x\leq\pi$, $x\neq\dfrac{{\pi}}{{{S("2")}}}$.</p>', 5).ans('set', [sp.Integer(0), s0*pi, (1-s0)*pi, pi], rt)
        P.step(rf'$\frac{{\sin x}}{{\cos x}}={tx(2*c)}\sin x\cos x$', 'M1').step(rf'$\sin x\left(1-{tx(2*c)}\cos^2x\right)=0$', 'A1').step(r'$\sin x=0$, so $x=0$ or $x=\pi$', 'A1').step(rf'$\cos^2x={tx(1/(2*c))}$, so $\cos x=\pm{tx(sp.sqrt(1/(2*c)))}$', 'A1', (sp.cos(s0*pi)**2, 1/(2*c))).step(f'${rt}$', 'A1')
        P.slip([s0*pi, (1-s0)*pi], 'You divided by sin x and lost the solutions x = 0 and x = π.').note('Do not divide by sin x. Bring everything to one side and factorize. Keep both signs of the square root.')
        (l1, l2, iv, it) = r.choice([(R(1, 6), R(1, 4), ln(R(3, 2))/2, r'\frac{1}{2}\ln\frac{3}{2}'), (R(1, 6), R(1, 3), ln(3)/2, r'\frac{1}{2}\ln 3'), (R(1, 4), R(1, 3), ln(2)/2, r'\frac{1}{2}\ln 2')])
        P = q.part(rf'<p>Find the exact value of $\displaystyle\int_{{{q.g("l1", l1*pi, ang(l1))}}}^{{{q.g("l2", l2*pi, ang(l2))}}}\frac{{{S("1")}-\cos {S("2")}x}}{{\sin {S("2")}x}}\,\mathrm{{d}}x$, giving your answer in the form $\dfrac{{{S("1")}}}{{{S("2")}}}\ln k$.</p>', 3).ans('value', iv, it)
        P.step(rf'uses part (a): $\int\tan x\,\mathrm{{d}}x=-\ln|\cos x|+C$', 'M1A1').step(rf'$\ln\left({tx(sp.cos(l1*pi))}\right)-\ln\left({tx(sp.cos(l2*pi))}\right)={it}$', 'A1', (ln(sp.cos(l1*pi)) - ln(sp.cos(l2*pi)), iv)).note('The integrand is just tan x. Write tan x as sin x over cos x: the top is minus the derivative of the bottom.')
        w, g0 = r.choice([(sp.Integer(4), R(1, 12)), (4*sp.sqrt(3)/3, R(1, 6)), (2*sp.sqrt(2), R(1, 8))])
        P = q.part(rf'<p>Show that $\tan\theta+\dfrac{{{S("1")}}}{{\tan\theta}}=\dfrac{{{S("2")}}}{{\sin {S("2")}\theta}}$, and hence solve $\tan\theta+\dfrac{{{S("1")}}}{{\tan\theta}}={q.g("w", w)}$ for ${S("0")}<\theta<\dfrac{{\pi}}{{{S("2")}}}$.</p>', 5)
        gt = rf'\theta={ang(g0)},\;\theta={ang(R(1, 2)-g0)}'
        P.ans('set', [g0*pi, (R(1, 2)-g0)*pi], gt)
        P.step(r'$\frac{\sin\theta}{\cos\theta}+\frac{\cos\theta}{\sin\theta}=\frac{\sin^2\theta+\cos^2\theta}{\sin\theta\cos\theta}$', 'M1').step(r'$=\frac{1}{\sin\theta\cos\theta}=\frac{2}{\sin 2\theta}$', 'A1', (1/(sp.sin(th)*sp.cos(th)), 2/sp.sin(2*th))).step(rf'$\sin 2\theta={tx(sp.radsimp(2/w))}$', 'M1', (sp.sin(2*g0*pi), 2/w)).step(rf'$2\theta={ang(2*g0)}$ or ${ang(1-2*g0)}$', 'A1').step(f'${gt}$', 'A1')
        P.note('Add the two fractions first: the top becomes 1. When you solve for 2θ, remember that 2θ goes up to π.')
    else:
        m, e = r.int(1, 5), r.int(-4, 4)
        s2, k6 = r.choice([(sp.Integer(1), 6), (sp.sqrt(2), 4), (sp.sqrt(3), 3)])
        c = 2*m*s2
        f = m*sp.cos(2*x) + c*sp.sin(x) + e
        ft = rf'{cf(m)}\cos 2x+{tx(c)}\sin x{signed(e) if e else ""}'
        q.stem = f'<p>The function $f$ is defined by $f(x)={q.g("f", f, ft)}$, for ${S("0")}\\leq x\\leq\\pi$.</p>'
        dd = sp.cos(x)*(c - 4*m*sp.sin(x))
        P = q.part(rf"<p>Show that $f'(x)={q.g('f1', dd, rf'\cos x\left({tx(c)}-{4*m}\sin x\right)')}$.</p>", 3).proof()
        P.step(rf"$f'(x)=-{2*m}\sin 2x+{tx(c)}\cos x$", 'A1', (sp.diff(f, x), -2*m*sp.sin(2*x) + c*sp.cos(x))).step(r'attempt to use $\sin 2x=2\sin x\cos x$', 'M1').step(rf"$f'(x)=-{4*m}\sin x\cos x+{tx(c)}\cos x$", 'A1', (-4*m*sp.sin(x)*sp.cos(x) + c*sp.cos(x), dd)).step(rf"$f'(x)=\cos x\left({tx(c)}-{4*m}\sin x\right)$", 'AG').note('Differentiate first, then use the double angle identity so that you can take out cos x.')
        x1, x2 = R(1, k6), 1-R(1, k6)
        rt = rf'x={ang(x1)},\;x=\frac{{\pi}}{{2}},\;x={ang(x2)}'
        P = q.part('<p>Find the $x$-coordinates of the stationary points on the graph of $f$.</p>', 4).ans('set', [x1*pi, pi/2, x2*pi], rt)
        P.step(rf'$\cos x=0$, so $x=\frac{{\pi}}{{2}}$', 'A1').step(rf'$\sin x={tx(s2/2)}$', 'M1', (c - 4*m*s2/2, 0)).step(f'${rt}$', 'A1A1').slip([x1*pi, pi/2], 'The sine has the same value at two angles between 0 and π.').note('Set each factor equal to zero. A sine equation has two solutions between 0 and π.')
        M, mid = sp.expand(m*sp.cos(2*pi/k6) + c*s2/2 + e), sp.expand(-m + c + e)
        P = q.part('<p>Find the coordinates of the two local maximum points and of the local minimum point.</p>', 3)
        P.ans('value', M, names=('y-coordinate of both maximum points',)).ans('value', mid, names=('y-coordinate of the minimum point',))
        P.step(rf'attempt to substitute: $f\left({ang(x1)}\right)={cf(m)}\left({tx(sp.cos(2*pi/k6))}\right)+{tx(c)}\left({tx(s2/2)}\right){signed(e) if e else ""}={tx(M)}$', 'M1', (f.subs(x, x1*pi), M)).step(rf'the maximum points are ${pt(ang(x1), tx(M))}$ and ${pt(ang(x2), tx(M))}$', 'A1').step(rf'the minimum point is ${pt(fr(chr(92) + "pi", 2), tx(mid))}$', 'A1', (f.subs(x, pi/2), mid))
        P.note('Substitute into the original function. The two maxima have the same height because their sines are equal.')
        P = q.part(r'<p>Show that $f(\pi-x)=f(x)$, and hence describe the symmetry of the graph of $f$.</p>', 3).proof()
        P.step(rf'$f(\pi-x)={cf(m)}\cos\left(2\pi-2x\right)+{tx(c)}\sin\left(\pi-x\right){signed(e) if e else ""}$', 'M1').step(r'uses $\cos\left(2\pi-2x\right)=\cos 2x$ and $\sin\left(\pi-x\right)=\sin x$, so $f(\pi-x)=f(x)$', 'A1').step(r'the graph is symmetrical about the line $x=\frac{\pi}{2}$', 'A1').note('Use the symmetry of sine and cosine on the unit circle. Points at equal distances from π/2 have the same height.')
        ends = m + e
        P = q.part('<p>Find the set of values of $c$ for which the equation $f(x)=c$ has exactly four solutions.</p>', 3)
        lo = mid if mid >= ends or sp.simplify(mid-ends) == 0 else ends
        at = f'{tx(lo)}{LT}c{LT}{tx(M)}'
        P.ans('interval', (lo, M), at).step(f'finds the values at the ends of the domain: $f(0)=f(\\pi)={ends}$', 'A1', (f.subs(x, 0), ends)).step('considers horizontal lines between the minimum and the maximum points, using a sketch', '(M1)').step(f'${at}$', 'A1')
        P.note('Sketch the graph with the symmetry from the part before. The line must be above the ends and the minimum, and below the maxima.')
        I = 2*c + e*pi
        It = tx(2*c) + ('' if e == 0 else ('+' if e > 0 else '-') + cf(abs(e)) + r'\pi')
        P = q.part(rf'<p>Find the exact value of $\displaystyle\int_{S("0")}^{{\pi}}f(x)\,\mathrm{{d}}x$.</p>', 3).ans('value', I, It)
        an = rf'\frac{{{m}}}{{2}}\sin 2x-{tx(c)}\cos x' + ('' if e == 0 else ('+' if e > 0 else '-') + cf(abs(e)) + 'x')
        P.step(rf'$\left[{an}\right]_0^{{\pi}}$', 'M1A1', (sp.diff(R(m, 2)*sp.sin(2*x) - c*sp.cos(x) + e*x, x), f)).step(f'$={It}$', 'A1').note('Integrate each term. The sine terms are zero at both limits, but the cosine terms are not.')
