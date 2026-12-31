import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin

x, z, u, k, n, th = sp.symbols('x z u k n theta')
A_, B_ = sp.symbols('alpha beta')
R = sp.Rational
pi, E, ln, I = sp.pi, sp.E, sp.log, sp.I


@family('alg.poly_roots', 'Roots of polynomial equations',
        {'complex_root': ['AHL1.14', 'AHL2.12'], 'ap_roots': ['AHL2.12', 'SL1.2', 'AHL1.14'],
         'new_equation': ['AHL2.12', 'SL2.7']}, (1,), 'A', {'complex_root': 2, 'ap_roots': 3, 'new_equation': 4})
def poly_roots(q, r, route):
    if route == 'complex_root':
        p, w, c = r.nz(-4, 4), r.int(1, 5), r.nz(-6, 6)
        hook = r.choice(['xint', 'yint', 'sum'])
        need(abs(c) != abs(p))
        P = sp.expand((x - c) * (x**2 - 2*p*x + p*p + w*w))
        a2, a1, a0 = [P.coeff(x, i) for i in (2, 1, 0)]
        need(abs(a1) < 80 and abs(a0) < 150 and a2 != 0 and a1 != 0)
        root = p + r.choice([1, -1]) * w * I
        conj = sp.conjugate(root)
        eq = rf'$z^{S("3")}+az^{S("2")}+bz+c={S("0")}$'
        q.stem = f'<p>The equation {eq}, where $a,\\,b,\\,c\\in\\mathbb{{R}}$, has a root $z={q.g("root", root)}$.</p>'
        curve = rf'$y=x^{S("3")}+ax^{S("2")}+bx+c$'
        q.stem += {'xint': f'<p>The graph of {curve} crosses the $x$-axis at the point $({q.g("xint", c) if hook == "xint" else 0},\\,{S("0")})$.</p>',
                   'yint': f'<p>The graph of {curve} crosses the $y$-axis at the point $({S("0")},\\,{q.g("yint", a0) if hook == "yint" else 0})$.</p>',
                   'sum': f'<p>The sum of the roots of the equation is ${q.g("sum", 2*p + c) if hook == "sum" else 0}$.</p>'}[hook]
        a = q.part('<p>Write down the other non-real root of the equation.</p>', 1).ans('value', conj)
        a.step(f'$z={tx(conj)}$', 'A1').note(tip='When the coefficients are real, non-real roots come in conjugate pairs. State it straight away.')
        a.slip(-root, 'You negated the whole root. The conjugate only changes the sign of the imaginary part.')
        b = q.part('<p>Find the value of $a$, the value of $b$ and the value of $c$.</p>', 5)
        b.ans('tuple', (a2, a1, a0), rf'a={tx(a2)},\;b={tx(a1)},\;c={tx(a0)}', names=('a', 'b', 'c'))
        quad = x**2 - 2*p*x + p*p + w*w
        b.step(f'attempt to form a quadratic factor from the two non-real roots, using their sum ${2*p}$ and product ${p*p+w*w}$', '(M1)',
               (root + conj, 2*p), (sp.expand(root*conj), p*p + w*w))
        b.step(f'${tx(quad).replace("x", "z")}$', 'A1', (sp.expand((x-root)*(x-conj)), quad))
        if hook == 'xint':
            b.step(f'third root is $z={c}$, so the cubic is $\\left(z{signed(-c)}\\right)\\left({tx(quad).replace("x","z")}\\right)$', 'M1', (P, (x-c)*quad))
        elif hook == 'yint':
            b.step(f'product of the roots is $-c={-a0}$, so the third root is $\\frac{{{-a0}}}{{{p*p+w*w}}}={c}$', 'M1', (R(-a0, p*p+w*w), c))
        else:
            b.step(f'third root is ${2*p+c}-{2*p if p > 0 else f'({2*p})'}={c}$', 'M1', (2*p + c - 2*p, c))
        b.step(rf'$a={tx(a2)},\;b={tx(a1)},\;c={tx(a0)}$', 'A1A1', (P, x**3 + a2*x**2 + a1*x + a0))
        b.step('<i>Award <b>A1</b> for any two correct values and <b>A1</b> for the third.</i>')
        b.alt('substituting the root')
        cube, sq = sp.expand(root**3), sp.expand(root**2)
        b.step(f'attempt to substitute $z={tx(root)}$ and expand: $z^2={tx(sq)}$, $z^3={tx(cube)}$', 'M1', (root**2, sq), (root**3, cube))
        ims, res = sp.im(sq), sp.re(sq)
        third = {'xint': f'the $x$-intercept: ${lin([(c**3, ""), (c*c, "a"), (c, "b"), (1, "c")])}=0$', 'yint': f'the $y$-intercept: $c={a0}$',
                 'sum': f'the sum of the roots: $a={a2}$'}[hook]
        b.step(f'equating imaginary parts: ${lin([(ims, "a"), (sp.im(root), "b"), (sp.im(cube), "")])}=0$', 'A1', (ims*a2 + sp.im(root)*a1 + sp.im(cube), 0))
        b.step(f'equating real parts, ${lin([(res, "a"), (p, "b"), (1, "c"), (sp.re(cube), "")])}=0$, and uses {third}', 'M1',
               (res*a2 + p*a1 + a0 + sp.re(cube), 0))
        b.step(rf'$a={tx(a2)},\;b={tx(a1)},\;c={tx(a0)}$', 'A1A1')
        b.slip((-a2, a1, -a0), 'Your signs for a and c are reversed. For a cubic, a is minus the sum of the roots and c is minus the product.')
        b.slip((a2, a1, -a0), 'The sign of c is wrong. For a cubic, the product of the roots equals −c, not c.')
        b.note(tip='Build the real quadratic factor first: z² − (sum)z + (product). It is much quicker and safer than substituting a complex number into a cubic.')

    elif route == 'ap_roots':
        m, D = r.nz(-5, 6), r.choice([2, 3, 5, 6, 7, 8, 12, -1, -4, -9, -16, -2, -3])
        need(m * m != D)
        kk, prod = 3*m*m - D, m*(m*m - D)
        need(abs(prod) <= 130 and kk != 0)
        q.stem = (f'<p>The equation $x^{S("3")}{q.g("b", -3*m, signed(-3*m))}x^{S("2")}+kx{q.g("d", -prod, signed(-prod))}={S("0")}$, where $k\\in\\mathbb{{R}}$, '
                  'has three distinct ' + ('real ' if D > 0 else '') + 'roots that form an arithmetic sequence.</p>')
        a = q.part(f'<p>Show that $x={q.g("m", m)}$ is a root of the equation.</p>', 2).ans('value', sp.Integer(m), shown=True)
        a.step('let the roots be $\\alpha-d,\\ \\alpha,\\ \\alpha+d$ and attempt to use the sum of the roots', 'M1')
        a.step(f'$3\\alpha={3*m}$', 'A1', (3*m, 3*m)).step(f'$\\alpha={m}$, so $x={m}$ is a root', 'AG')
        a.note(tip='Label an arithmetic triple symmetrically as α − d, α, α + d. The d cancels in the sum.')
        b = q.part('<p>Find the value of $k$.</p>', 2).ans('value', sp.Integer(kk))
        b.step(f'substitutes $x={m}$ into the equation: ${lin([(m**3 - 3*m*m*m - prod, ""), (m, "k")])}=0$', 'M1', (m**3 - 3*m**3 - prod + m*kk, 0))
        b.step(f'$k={kk}$', 'A1')
        b.slip(-kk, 'Check your signs when rearranging for k.')
        rt = sp.sqrt(D)
        r1, r2 = m + rt, m - rt
        c = q.part('<p>Hence find the other two roots, giving your answers in exact form.</p>' if D > 0 else
                   f'<p>Hence find the other two roots, giving your answers in the form $p+q{S(chr(92)+"mathrm{i}")}$, where $p,\\,q\\in\\mathbb{{R}}$.</p>', 3)
        t = f'{m}\\pm {tx(rt)}'
        c.ans('set', [r1, r2], t)
        qd = x**2 - 2*m*x + m*m - D
        c.step('attempt to use the product of the roots, or to divide by the known factor', '(M1)')
        c.step(f'${tx(qd)}=0$ &nbsp; <b>or</b> &nbsp; $d^2={D}$', 'A1', (sp.expand((x-m)*qd), sp.expand(x**3-3*m*x**2+kk*x-prod)), (rt**2, D))
        c.step(f'$x={t}$', 'A1', (qd.subs(x, r1), 0))
        c.slip([m + sp.sqrt(-D), m - sp.sqrt(-D)], 'Check the sign of d². It decides whether the roots are real or non-real.')
        c.note(tip='“Hence” means use the root you already have: factor out (x − α) and solve the quadratic that is left.')

    else:
        a2, a1, a0 = r.int(1, 5), r.nz(-7, 7), r.nz(-7, 7)
        need(sp.gcd_list([a2, a1, a0]) == 1 and abs(a0) != a2 and not sp.sqrt(a1*a1 - 4*a2*a0).is_rational and a1*a1 != 4*a2*a0)
        s, p = R(-a1, a2), R(a0, a2)
        ss = s*s - 2*p
        need(ss != 0)
        kind = r.choice(['recip', 'ratio', 'invsq'])
        al, be = r'\alpha', r'\beta'
        new = {'recip': (rf'{al}+\frac{{1}}{{{be}}}', rf'{be}+\frac{{1}}{{{al}}}', s + s/p, p + 2 + 1/p, A_ + 1/B_, B_ + 1/A_),
               'ratio': (rf'\frac{{{al}}}{{{be}}}', rf'\frac{{{be}}}{{{al}}}', ss/p, sp.Integer(1), A_/B_, B_/A_),
               'invsq': (rf'\frac{{1}}{{{al}^2}}', rf'\frac{{1}}{{{be}^2}}', ss/p**2, 1/p**2, 1/A_**2, 1/B_**2)}[kind]
        N, T = new[2], new[3]
        need(T != 0 and N != 0)
        L = sp.ilcm(N.q, T.q)
        need(L <= 60)
        res = L*x**2 - L*N*x + L*T
        need(max(abs(v) for v in sp.Poly(res, x).all_coeffs()) < 150)
        q.stem = f'<p>The equation ${q.g("f", a2*x**2+a1*x+a0)}={S("0")}$ has roots $\\alpha$ and $\\beta$.</p>'
        a = q.part('<p>Without solving the equation, find the value of $\\alpha+\\beta$ and the value of $\\alpha\\beta$.</p>', 2)
        a.ans('tuple', (s, p), rf'\alpha+\beta={tx(s)},\;\alpha\beta={tx(p)}', names=('α+β', 'αβ'))
        a.step(rf'$\alpha+\beta={tx(s)},\;\alpha\beta={tx(p)}$', 'A1A1')
        a.slip((-s, p), 'The sum of the roots is −b/a. You have the sign reversed.')
        b = q.part(f'<p>Find the value of $\\alpha^{S("2")}+\\beta^{S("2")}$.</p>', 2).ans('value', ss)
        b.step(r'attempt to use $\alpha^2+\beta^2=(\alpha+\beta)^2-2\alpha\beta$', '(M1)', (s**2 - 2*p, ss)).step(f'$={tx(ss)}$', 'A1')
        b.slip(s*s, 'You used (α+β)² but did not subtract 2αβ.').slip(s*s + 2*p, 'You added 2αβ. It has to be subtracted.')
        c = q.part(f'<p>Hence find a quadratic equation, with integer coefficients, which has roots ${q.g('r1', new[4], new[0])}$ and ${q.g('r2', new[5], new[1])}$.</p>', 4)
        c.ans('eqn', res, tx(res) + '=0')
        sm = {'recip': r'(\alpha+\beta)+\frac{\alpha+\beta}{\alpha\beta}', 'ratio': r'\frac{\alpha^2+\beta^2}{\alpha\beta}',
              'invsq': r'\frac{\alpha^2+\beta^2}{(\alpha\beta)^2}'}[kind]
        pr = {'recip': r'\alpha\beta+2+\frac{1}{\alpha\beta}', 'ratio': '1', 'invsq': r'\frac{1}{(\alpha\beta)^2}'}[kind]
        c.step('attempt to express the sum or the product of the new roots in terms of $\\alpha+\\beta$ and $\\alpha\\beta$', 'M1')
        c.step(f'sum $={sm}={tx(N)}$', 'A1').step('product $=' + pr + ('' if pr == '1' else f'={tx(T)}') + '$', 'A1')
        c.step(f'${tx(res)}=0$', 'A1', (res/L, x**2 - N*x + T))
        c.step('<i>Accept any non-zero integer multiple. The equation must include “$=0$”.</i>')
        c.slip(L*x**2 + L*N*x + L*T, 'The x-coefficient should be minus the sum of the roots.')
        c.note(tip='For any “new roots” question, find the new sum and new product in terms of α+β and αβ, then write x² − (sum)x + (product) = 0.')


@family('calc.integration', 'Integration techniques',
        {'differentiate_then_hence': ['SL5.6', 'AHL5.15', 'AHL5.16'], 'substitution': ['AHL5.16', 'AHL5.15'],
         'volume': ['AHL5.16', 'AHL5.17']}, (1,), 'A', {'differentiate_then_hence': 3, 'substitution': 4, 'volume': 4})
def integration(q, r, route):
    dx = r'\,\mathrm{d}x'
    if route == 'differentiate_then_hence':
        t = r.choice(['log', 'atan', 'asin', 'sec'])
        if t == 'log':
            m = r.int(2, 5)
            F, f = x**m*ln(x), x**(m-1)*ln(x)
            hi = r.choice([E, sp.Integer(2), sp.Integer(3), E**2])
            lo = sp.Integer(1)
            need(hi in (E, E**2) or hi**m < 100)
            two = [(m*x**(m-1)*ln(x), rf'{tx(m*x**(m-1))}\ln x'), (x**(m-1), tx(x**(m-1)))]
            c1, rest, dom = R(1, m), x**(m-1), f', for $x>{S("0")}$'
        elif t == 'atan':
            a = r.int(1, 6)
            F, f, lo, hi = x*sp.atan(x/a), sp.atan(x/a), sp.Integer(0), sp.Integer(a)
            two = [(f, tx(f)), (a*x/(x**2+a*a), tx(a*x/(x**2+a*a)))]
            c1, rest, dom = 1, a*x/(x**2+a*a), ''
        elif t == 'asin':
            a = r.int(1, 6)
            hi = r.choice([R(a, 2), sp.Integer(a)])
            F, f, lo = x*sp.asin(x/a), sp.asin(x/a), sp.Integer(0)
            two = [(f, tx(f)), (x/sp.sqrt(a*a-x**2), rf'\frac{{x}}{{\sqrt{{{a*a}-x^2}}}}')]
            c1, rest, dom = 1, x/sp.sqrt(a*a-x**2), f', for $-{S(a)}<x<{S(a)}$'
        else:
            a = r.int(1, 4)
            ang = r.choice([4, 3])
            F, f, lo, hi = x*sp.tan(a*x), x*sp.sec(a*x)**2, sp.Integer(0), pi/(ang*a)
            two = [(sp.tan(a*x), tx(sp.tan(a*x))), (a*x*sp.sec(a*x)**2, tx(a*x*sp.sec(a*x)**2))]
            c1, rest, dom = R(1, a), sp.tan(a*x), f', for ${S("0")}\\leq x<{S(tx(pi/(2*a)))}$'
        anti = {'log': lambda v: v**m*ln(v)/m - v**m/sp.Integer(m)**2, 'atan': lambda v: v*sp.atan(v/a) - R(a, 2)*ln(v**2+a*a),
                'asin': lambda v: v*sp.asin(v/a) + sp.sqrt(a*a-v**2), 'sec': lambda v: v*sp.tan(a*v)/a + ln(sp.cos(a*v))/a**2}[t]
        val = sp.simplify(sp.expand_log(sp.expand(anti(hi) - anti(lo)), force=True))
        val = sp.expand(val)
        dF = two[0][0] + two[1][0]
        q.stem = f'<p>Consider $y={q.g("F", F)}${dom}.</p>'
        A = q.part(r'<p>Find $\dfrac{\mathrm{d}y}{\mathrm{d}x}$.</p>', 2).ans('deriv', dF, two[0][1] + '+' + two[1][1])
        A.step('attempt to use the product rule', '(M1)').step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={two[0][1]}+{two[1][1]}$', 'A1', (dF, sp.diff(F, x)))
        A.slip(two[0][0], 'You differentiated only one of the two factors. The product rule needs both terms.')
        A.slip(two[1][0], 'You differentiated only one of the two factors. The product rule needs both terms.')
        B = q.part(rf'<p>Hence find the exact value of $\displaystyle\int_{{{q.g("lo", lo)}}}^{{{q.g("hi", hi)}}}{q.g("f", f)}{dx}$.</p>', 5)
        B.ans('value', val)
        inner = rf'\left[{tx(F)}\right]-\int {two[1][1] if t == "asin" else tx(rest)}{dx}'
        B.step(f'attempt to use part (a) by integrating both sides', 'M1')
        coef = '' if c1 == 1 else tx(1/c1)
        B.step(rf'${coef}\int {tx(f)}{dx}={inner}$', 'A1', (dF - rest, f/c1))
        if t == 'log':
            ga, gt = x**m/m, tx(x**m/m)
        elif t == 'atan':
            ga, gt = R(a, 2)*ln(x**2+a*a), ('' if a == 2 else tx(R(a, 2))) + rf'\ln\left(x^2+{a*a}\right)'
        elif t == 'asin':
            ga, gt = -sp.sqrt(a*a-x**2), rf'-\sqrt{{{a*a}-x^2}}'
        else:
            ga, gt = -ln(sp.cos(a*x))/a, '-' + ('' if a == 1 else tx(R(1, a))) + rf'\ln\left({tx(sp.cos(a*x))}\right)'
        B.step(rf'$\int {tx(rest) if t != "asin" else two[1][1]}{dx}={gt}\;(+c)$', 'A1', (sp.diff(ga, x), rest))
        B.step('substitutes both limits into the integrated expression', 'M1')
        B.step(f'$={tx(val)}$', 'A1', (val, anti(hi) - anti(lo)))
        B.slip(sp.expand(sp.simplify((F.subs(x, hi) - sp.limit(F, x, lo)) * c1)), 'You evaluated the first bracket but left out the second integral.')
        if c1 != 1:
            B.slip(sp.expand(val / c1), f'You did not divide by {1/c1} at the end.')
        B.note(tip='“Hence” after a derivative means: rearrange dy/dx so the integral you want is on its own, then integrate everything else.')

    elif route == 'substitution':
        t = r.choice(['root', 'exp', 'sine', 'cube'])
        ang = {R(1, 6): 1/sp.sqrt(3), R(1, 4): sp.Integer(1), R(1, 3): sp.sqrt(3)}
        if t in ('root', 'exp'):
            a2 = r.choice([1, 3, 4, 9, 12, 27] if t == 'root' else [1, 3])
            a = sp.sqrt(a2)
            lo_a, hi_a = r.choice([(R(1, 6), R(1, 4)), (R(1, 4), R(1, 3)), (R(1, 6), R(1, 3))])
            if t == 'root':
                lo, hi = [sp.simplify((a*ang[v])**2) for v in (lo_a, hi_a)]
                need(lo.is_integer and hi.is_integer and hi <= 40)
                f, us = 1/(sp.sqrt(x)*(x+a2)), sp.sqrt(x)
                ftex = rf'\frac{{1}}{{\sqrt{{x}}\left(x+{a2}\right)}}'
                g, dut = 2/(u**2+a2), r'\frac{\mathrm{d}u}{\mathrm{d}x}=\frac{1}{2\sqrt{x}}'
                val = 2/a*(hi_a-lo_a)*pi
            else:
                lo, hi = [sp.expand_log(sp.log(sp.simplify((a*ang[v])**2)), force=True)/2 for v in (lo_a, hi_a)]
                need(lo >= 0)
                f, us = 1/(sp.exp(x)+a2*sp.exp(-x)), sp.exp(x)
                ftex = tx(f) if a2 == 1 else rf'\frac{{1}}{{\mathrm{{e}}^x+{a2}\mathrm{{e}}^{{-x}}}}'
                g, dut = 1/(u**2+a2), r'\frac{\mathrm{d}u}{\mathrm{d}x}=\mathrm{e}^x'
                val = (hi_a-lo_a)*pi/a
            val = sp.radsimp(val)
            ul, uh = sp.simplify(us.subs(x, lo)), sp.simplify(us.subs(x, hi))
            p = q.part(rf'<p>By using the substitution $u={q.g("u", us)}$, find the exact value of $\displaystyle\int_{{{q.g("lo", lo)}}}^{{{q.g("hi", hi)}}}{q.g("f", f, ftex)}{dx}$.</p>', 6)
            p.step(f'${dut}$', 'A1', (sp.diff(us, x), 1/(2*sp.sqrt(x)) if t == 'root' else sp.exp(x)))
            p.step('attempt to write the whole integrand in terms of $u$', 'M1')
            gx = rf'\frac{{{2 if t == "root" else 1}}}{{u^2+{a2}}}'
            p.step(rf'$\int {gx}\,\mathrm{{d}}u$', 'A1', (f/sp.diff(us, x), g.subs(u, us)))
            p.step(rf'changes the limits: $u={tx(ul)}$ and $u={tx(uh)}$ &nbsp; (or returns to $x$ later)', 'A1', (us.subs(x, lo), ul), (us.subs(x, hi), uh))
            cf = sp.radsimp((2 if t == 'root' else 1)/a)
            anti = cf*sp.atan(u/a)
            at = ('' if cf == 1 else tx(cf)) + r'\arctan ' + ('u' if a2 == 1 else (rf'\frac{{u}}{{{tx(a)}}}'))
            p.step(rf'$\left[{at}\right]_{{{tx(ul)}}}^{{{tx(uh)}}}$', 'A1', (sp.diff(anti, u), g))
            p.ans('value', val).step(f'$={tx(val)}$', 'A1', (val, anti.subs(u, uh) - anti.subs(u, ul)))
            p.slip(sp.radsimp(val*a), 'You left out the factor 1/a in ∫ 1/(u²+a²) du = (1/a) arctan(u/a).')
            if t == 'root':
                p.slip(val/2, 'You lost the factor 2 that comes from dx = 2√x du.')
            p.note(tip='After substituting, check nothing in x is left: integrand, dx and limits. Then look for the arctan form 1/(u² + a²).')
        elif t == 'sine':
            a = r.int(2, 6)
            f3 = r.choice([R(1, 6), R(1, 4), R(1, 3)])
            hi = a*sp.sin(f3*pi)
            f = x**2/sp.sqrt(a*a-x**2)
            val = sp.expand(sp.Integer(a)**2*(f3*pi/2 - sp.sin(2*f3*pi)/4))
            p = q.part(rf'<p>By using the substitution $x={q.g("u", a*sp.sin(th), rf"{a}"+chr(92)+"sin"+chr(92)+"theta")}$, find the exact value of $\displaystyle\int_{{{q.g("lo", 0)}}}^{{{q.g("hi", hi)}}}{q.g("f", f, rf"{chr(92)}frac{{x^2}}{{{chr(92)}sqrt{{{a*a}-x^2}}}}")}{dx}$.</p>', 7)
            p.step(rf'$\frac{{\mathrm{{d}}x}}{{\mathrm{{d}}\theta}}={a}\cos\theta$', 'A1')
            p.step(rf'attempt to write the whole integrand in terms of $\theta$, using $\sqrt{{{a*a}-{a*a}\sin^2\theta}}={a}\cos\theta$', 'M1',
                   (sp.sqrt(a*a - (a*sp.sin(R(1, 2)))**2), a*sp.cos(R(1, 2))))
            p.step(rf'$\int {a*a}\sin^2\theta\,\mathrm{{d}}\theta$', 'A1', (f.subs(x, a*sp.sin(R(1, 3)))*a*sp.cos(R(1, 3)), a*a*sp.sin(R(1, 3))**2))
            p.step(rf'new limits $\theta=0$ and $\theta={tx(f3*pi)}$', 'A1', (a*sp.sin(f3*pi), hi))
            p.step(rf'uses $\sin^2\theta=\frac{{1}}{{2}}\left(1-\cos 2\theta\right)$', 'M1')
            p.step(rf'${tx(R(a*a, 2))}\left[\theta-\frac{{1}}{{2}}\sin 2\theta\right]_0^{{{tx(f3*pi)}}}$', 'A1',
                   (sp.diff(R(a*a, 2)*(th - sp.sin(2*th)/2), th), a*a*sp.sin(th)**2))
            p.ans('value', val).step(f'$={tx(val)}$', 'A1')
            p.slip(sp.expand(sp.Integer(a)**2*f3*pi/2), 'You integrated only the “1” in ½(1 − cos 2θ). The cos 2θ term is missing.')
            p.slip(sp.expand(sp.Integer(a)**2*(f3*pi/2 + sp.sin(2*f3*pi)/4)), 'Sign slip: sin²θ = ½(1 − cos 2θ), not ½(1 + cos 2θ).')
            p.note(tip='Powers of sin θ or cos θ can’t be integrated directly. Switch to the double angle first.')
        else:
            a, b, c = r.choice([(3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (8, 6, 10), (6, 8, 10), (8, 15, 17)])
            f = x**3/sp.sqrt(x**2+a*a)
            val = R(c**3, 3) - a*a*c + R(2*a**3, 3)
            p = q.part(rf'<p>By using the substitution $u={q.g("u", x**2+a*a)}$, find the exact value of $\displaystyle\int_{{{q.g("lo", 0)}}}^{{{q.g("hi", b)}}}{q.g("f", f, rf"{chr(92)}frac{{x^3}}{{{chr(92)}sqrt{{x^2+{a*a}}}}}")}{dx}$.</p>', 6)
            p.step(r'$\frac{\mathrm{d}u}{\mathrm{d}x}=2x$', 'A1')
            p.step(f'attempt to write the whole integrand in terms of $u$, using $x^2=u-{a*a}$', 'M1')
            p.step(rf'$\frac{{1}}{{2}}\int\frac{{u-{a*a}}}{{\sqrt{{u}}}}\,\mathrm{{d}}u$', 'A1', (f/(2*x), ((u-a*a)/sp.sqrt(u)/2).subs(u, x**2+a*a)))
            p.step(f'changes the limits: $u={a*a}$ and $u={c*c}$ &nbsp; (or returns to $x$ later)', 'A1', (b*b+a*a, c*c))
            p.step(rf'$\left[\frac{{1}}{{3}}u^{{\frac{{3}}{{2}}}}-{a*a}u^{{\frac{{1}}{{2}}}}\right]_{{{a*a}}}^{{{c*c}}}$', 'A1',
                   (sp.diff(u**R(3, 2)/3 - a*a*sp.sqrt(u), u), (u-a*a)/sp.sqrt(u)/2))
            p.ans('value', val).step(f'$={tx(val)}$', 'A1')
            p.slip(2*val, 'You lost the factor ½ that comes from x dx = ½ du.')
            p.note(tip='Split x³ as x²·x. The spare x goes with dx, and x² becomes u − a².')
    else:
        t = r.choice(['log', 'sin', 'exp'])
        from ..fig import Axes
        import math
        if t == 'log':
            nn = r.int(2, 5)
            y2, lo, hi = x**(nn-1)*ln(x), sp.Integer(1), E
            ytex = rf'\sqrt{{{tx(x**(nn-1))}\ln x}}'
            part_f, part_F = y2, x**nn*ln(x)/nn - x**nn/sp.Integer(nn)**2
            pF = rf'\frac{{x^{nn}}}{{{nn}}}\ln x-\frac{{x^{nn}}}{{{nn**2}}}'
            fx = lambda v: math.sqrt(v**(nn-1)*math.log(v)) if v >= 1 else float('nan')
            ax = Axes(-.35, 3.2, -.12*fx(2.72), 1.25*fx(2.72), 300, 200).shade(fx, 1, math.e).plot(fx, 1, 3)
            ax.line(math.e, 0, math.e, fx(math.e), False).xtick(1, '1').xtick(math.e, 'e')
            region = rf'the $x$-axis and the line $x={S(chr(92)+"mathrm{e}")}$'
            bits = (rf'uses integration by parts with $u=\ln x$ and $\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}={tx(x**(nn-1))}$', rf'$\frac{{x^{nn}}}{{{nn}}}\ln x-\int\frac{{x^{{{nn-1}}}}}{{{nn}}}\,\mathrm{{d}}x$')
        elif t == 'sin':
            kk = r.choice([1, 2, 3, R(1, 2)])
            y2, lo, hi = x*sp.sin(kk*x)**2, sp.Integer(0), pi/kk
            ytex = rf'\sqrt{{x}}{tx(sp.sin(kk*x))}'
            part_f, part_F = x*sp.cos(2*kk*x), x*sp.sin(2*kk*x)/(2*kk) + sp.cos(2*kk*x)/(4*kk**2)
            pF = (('' if 2*kk == 1 else rf'{tx(1/(2*kk))}') + rf'x{tx(sp.sin(2*kk*x))}+' + ('' if 4*kk**2 == 1 else tx(1/(4*kk**2))) + tx(sp.cos(2*kk*x)))
            fk = float(kk)
            fx = lambda v: math.sqrt(v)*math.sin(fk*v) if v >= 0 else float('nan')
            h = float(hi)
            top = max(fx(h*i/50) for i in range(51))
            ax = Axes(-.12*h, 1.18*h, -.3*top, 1.3*top, 300, 200).shade(fx, 0, h).plot(fx, 0, 1.08*h).xtick(h, {1: 'π', 2: 'π/2', 3: 'π/3'}.get(kk, '2π'), -10)
            region = f'and the $x$-axis for ${S("0")}\\leq x\\leq {q.g("hi", hi)}$'
            bits = (rf'uses integration by parts with $u=x$ and $\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}={tx(sp.cos(2*kk*x))}$',
                    rf'${"" if 2*kk == 1 else tx(1/(2*kk))}x{tx(sp.sin(2*kk*x))}-\int {"" if 2*kk == 1 else tx(1/(2*kk))}{tx(sp.sin(2*kk*x))}\,\mathrm{{d}}x$')
        else:
            kk = r.choice([1, 2, 3])
            y2, lo, hi = x*sp.exp(-2*kk*x), sp.Integer(0), R(1, kk)
            ytex = rf'\sqrt{{x}}\,{tx(sp.exp(-kk*x))}'
            part_f, part_F = y2, -x*sp.exp(-2*kk*x)/(2*kk) - sp.exp(-2*kk*x)/(4*kk**2)
            pF = rf'-\frac{{x}}{{{2*kk}}}{tx(sp.exp(-2*kk*x))}-\frac{{1}}{{{4*kk**2}}}{tx(sp.exp(-2*kk*x))}'
            fx = lambda v: math.sqrt(v)*math.exp(-kk*v) if v >= 0 else float('nan')
            h, top = float(hi), fx(.5/kk)
            ax = Axes(-.15*h, 1.9*h, -.15*top, 1.3*top, 300, 200).shade(fx, 0, h).plot(fx, 0, 1.8*h).line(h, 0, h, fx(h), False).xtick(h, '1' if kk == 1 else f'1/{kk}')
            region = f'the $x$-axis and the line $x={q.g("hi", hi)}$'
            bits = (rf'uses integration by parts with $u=x$ and $\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}={tx(sp.exp(-2*kk*x))}$',
                    rf'$-\frac{{x}}{{{2*kk}}}{tx(sp.exp(-2*kk*x))}+\int\frac{{1}}{{{2*kk}}}{tx(sp.exp(-2*kk*x))}\,\mathrm{{d}}x$')
        V = sp.expand(sp.simplify(pi*((hi**2/4 if t == 'sin' else 0) +
                      (1 if t != 'sin' else -R(1, 2))*(part_F.subs(x, hi) - part_F.subs(x, lo)))))
        A = q.part(rf'<p>Find $\displaystyle\int {q.g("p", part_f)}{dx}$.</p>', 4).ans('antideriv', part_F, pF)
        A.step(bits[0], 'M1').step(bits[1], 'A1A1').step(f'${pF}\\;(+c)$', 'A1', (sp.diff(part_F, x), part_f))
        A.note(tip='In integration by parts, let u be the factor that gets simpler when you differentiate: ln x first, then powers of x.')
        q.stem = ''
        B = q.part(rf'<p>The region $R$ is enclosed by the curve $y={q.g("y", sp.sqrt(y2) if t == "log" else sp.sqrt(x)*(sp.sin(kk*x) if t == "sin" else sp.exp(-kk*x)), ytex)}$' + (',' if region.startswith('the') else '') + rf' {region}. This is shown in the following diagram.</p>{{FIG}}'
                   rf'<p>The region $R$ is rotated through ${S("2"+chr(92)+"pi")}$ radians about the $x$-axis. Find the exact volume of the solid formed.</p>', 4 if t == 'sin' else 3)
        mid = {'log': .62, 'sin': .55, 'exp': .5}[t]
        xm = float(lo) + mid*(float(hi) - float(lo))
        B.figure = ax.label(xm, fx(xm)*.42, 'R').svg()
        B.ans('value', V)
        B.step(rf'attempt to use $V=\pi\int y^2\,\mathrm{{d}}x$: &nbsp; $V=\pi\int_{{{tx(lo)}}}^{{{tx(hi)}}}{tx(y2)}\,\mathrm{{d}}x$', '(M1)')
        if t == 'sin':
            B.step(rf'uses $\sin^2\!\left({tx(kk*x)}\right)=\frac12\left(1-{tx(sp.cos(2*kk*x))}\right)$', 'M1', (sp.sin(kk*x)**2, (1-sp.cos(2*kk*x))/2))
            B.step(rf'$V=\frac{{\pi}}{{2}}\left[\frac{{x^2}}{{2}}-{pF.replace("+", "-")}\right]_0^{{{tx(hi)}}}$', 'A1', (sp.diff(x**2/4 - part_F/2, x), y2))
        else:
            B.step(rf'$V=\pi\left[{pF}\right]_{{{tx(lo)}}}^{{{tx(hi)}}}$', 'A1')
        B.step(f'$={tx(V)}$', 'A1')
        B.slip(sp.expand(V/pi), 'You left out the factor π in the volume formula.')
        B.slip(2*V, 'You used 2π instead of π in V = π∫y² dx.')
        B.note(tip='Square y before integrating and keep π outside. The square root in y is there so that y² is easy to integrate.')


def solve_in(f, lo, hi, incl=(True, True)):
    out = []
    i = sp.ceiling(lo*12/pi)
    while i*pi/12 <= hi:
        v = i*pi/12
        if (v != lo or incl[0]) and (v != hi or incl[1]):
            try:
                w = sp.N(f(v), 20)
                if w.is_finite and abs(w) < 1e-12:
                    out.append(v)
            except (TypeError, ZeroDivisionError):
                pass
        i += 1
    return out


@family('trig.equations', 'Trigonometric identities and equations',
        {'quadratic_form': ['SL3.6', 'SL3.8'], 'identity_then_solve': ['SL3.6', 'AHL3.9', 'SL3.8'],
         'exact_ratios': ['SL3.5', 'SL3.6', 'AHL3.10']}, (1,), 'A', {'quadratic_form': 2, 'identity_then_solve': 4, 'exact_ratios': 3})
def trig(q, r, route):
    if route == 'quadratic_form':
        t = r.choice(['sin', 'cos', 'tan'])
        dom = r.choice([(0, 2*pi), (-pi, pi)]) if t != 'tan' else r.choice([(0, pi), (0, 2*pi), (-pi, pi)])
        c = sp.Symbol('c')
        T = {'sin': sp.sin, 'cos': sp.cos, 'tan': sp.tan}[t]
        Tt = '\\' + t
        if t != 'tan':
            p, m, nn = r.choice([1, -1]), r.int(1, 4), r.nz(-5, 5)
            need(sp.gcd(m, nn) == 1 and abs(nn) >= m and (m, nn) not in ((2, 1), (2, -1)))
            a = m if t == 'cos' else -m
            Q = sp.expand((2*c - p)*(m*c - nn))
            B, C0 = Q.coeff(c, 1), Q.coeff(c, 0)
            need(B != 0)
            C = C0 - a if t == 'sin' else C0 + a
            sg = -1 if a < 0 else 1
            lhs = lin([(sg*a, r'\cos 2x'), (sg*B, Tt+' x'), (sg*C, '')])
            lhsv = sg*(a*sp.cos(2*x) + B*T(x) + C)
            idt = r'\cos 2x=1-2\sin^2 x' if t == 'sin' else r'\cos 2x=2\cos^2 x-1'
            fac = rf'\left(2{Tt} x{signed(-p)}\right)\left({"" if m == 1 else m}{Tt} x{signed(-nn)}\right)=0'
            v1, v2 = R(p, 2), R(nn, m)
            extra = f'${Tt} x={tx(v2)}$ gives no solutions, because $|{Tt} x|\\leq 1$' if abs(v2) > 1 else None
        else:
            t1, t2 = r.choice([(sp.sympify(i), sp.sympify(j)) for i, j in [(1, sp.sqrt(3)), (1, -sp.sqrt(3)), (-1, sp.sqrt(3)), (-1, 1/sp.sqrt(3)*1), (1, 1/sp.sqrt(3)), (1, 0), (-1, 0), (sp.sqrt(3), 0)]])
            kk = 3 if t2 == 1/sp.sqrt(3) else 1
            Q = sp.expand(kk*(c-t1)*(c-t2))
            B, C0, a = Q.coeff(c, 1), Q.coeff(c, 0), kk
            C = sp.expand(C0 - kk)
            need(C != 0 or t2 == 0)
            par = lambda v: rf'\left({tx(v)}\right)' if v.is_Add else tx(v)
            sgB = '-' if sp.N(B) < 0 else '+'
            aB = sp.expand(-B) if sp.N(B) < 0 else B
            lhs = (tx(kk) if kk != 1 else '') + r'\sec^2 x' + sgB + ('' if aB == 1 else par(aB)) + r'\tan x' + ('' if C == 0 else (('+' if sp.N(C) > 0 else '-') + (tx(C) if sp.N(C) > 0 else (tx(sp.expand(-C)) if not sp.expand(-C).is_Add else par(sp.expand(-C))))))
            lhsv = kk*sp.sec(x)**2 + B*sp.tan(x) + C
            idt, v1, v2, extra, sg = r'\sec^2 x=1+\tan^2 x', t1, t2, None, 1
            fac = rf'\tan x={tx(sp.radsimp(t1))}\ \text{{or}}\ \tan x={tx(sp.radsimp(t2))}'
            par0 = lambda v, e: ('' if v == 0 else ('+' if sp.N(v) > 0 else '-') + ((par(sp.Abs(v) if not v.is_Add else (v if sp.N(v) > 0 else sp.expand(-v)))) if not (abs(v) == 1 and e) else '') + e)
        if t != 'tan':
            qt = lin([(2*m, rf'{Tt}^2 x'), (B, Tt+' x'), (C0, '')])
        else:
            qt = ('' if kk == 1 else tx(kk)) + r'\tan^2 x' + par0(B, r'\tan x') + par0(sp.expand(C0), '')
        quad = Q.subs(c, T(x))
        sols = solve_in(lambda v: sp.N(quad.subs(x, v), 30), *dom)
        need(2 <= len(sols) <= 5)
        a_ = q.part(f'<p>Show that the equation ${q.g("lhs", lhsv, lhs)}={S("0")}$ may be written in the form ${q.g("quad", quad, qt)}={S("0")}$.</p>', 2).proof()
        a_.step(f'attempt to use ${idt}$', 'M1')
        a_.step('correct substitution and at least one line of simplification', 'A1', (sg*lhsv, quad)).step(f'${qt}=0$', 'AG')
        a_.note(tip='In a “show that”, write the identity you use and the substituted line before the given result. The final line earns nothing by itself.')
        b = q.part(f'<p>Hence solve ${q.g("lhs", lhsv, lhs)}={S("0")}$ for ${q.g("a", dom[0])}\\leq x\\leq {q.g("b", dom[1])}$.</p>', 5)
        st = ',\\;'.join(tx(s) for s in sols)
        b.ans('set', sols, st)
        b.step('attempt to factorise or use the quadratic formula', 'M1')
        b.step(f'${fac}$', 'A1', (Q.subs(c, v1), 0), (Q.subs(c, v2), 0))
        if extra:
            b.step(extra, 'R1').step(f'$x={st}$', 'A1A1')
        else:
            b.step(f'${Tt} x={tx(sp.radsimp(v1))}$ gives at least one correct value of $x$', 'A1').step(f'$x={st}$', 'A1A1')
        b.step('<i>Award <b>A1A0</b> if a correct solution is missing or an extra solution is given in the interval.</i>')
        if len(sols) > 1:
            b.slip(sols[:1], 'You found one solution only. Use the graph or unit circle to find every solution in the interval.')
            half = [s for s in sols if abs(sp.N(T(s) - v1)) < 1e-9]
            if 0 < len(half) < len(sols):
                b.slip(half, 'You solved only one of the two factors.')
        b.slip([sp.deg(s) for s in sols], 'Your answers are in degrees. The interval is given in radians.')
        b.note(tip='State why an impossible factor gives no solutions: that reason is often worth its own R1 mark.')

    elif route == 'identity_then_solve':
        t = r.choice(['tan', 'cot'])
        num_, den = r.choice([(1, 1), (2, 1), (2, 3), (1, 1)])
        s2 = R(den, 2*num_)
        k1 = '' if den == 1 else str(den)
        form = r.choice(['cosec', 'frac']) if t == 'tan' else 'frac'
        lhs_i, L = {
            ('tan', 'cosec'): ((sp.csc(2*x) - sp.cot(2*x), r'\operatorname{cosec}2x-\cot 2x', sp.tan(x), r'\tan x'),
                               r'\operatorname{cosec}2x-\cot 2x' if den == 1 else rf'{den}\left(\operatorname{{cosec}}2x-\cot 2x\right)'),
            ('tan', 'frac'): (((1-sp.cos(2*x))/sp.sin(2*x), r'\frac{1-\cos 2x}{\sin 2x}', sp.tan(x), r'\tan x'),
                              r'\frac{1-\cos 2x}{\sin 2x}' if den == 1 else rf'\frac{{{den}\left(1-\cos 2x\right)}}{{\sin 2x}}'),
            ('cot', 'frac'): ((sp.sin(2*x)/(1-sp.cos(2*x)), r'\frac{\sin 2x}{1-\cos 2x}', sp.cot(x), r'\cot x'),
                              rf'\frac{{{k1}\sin 2x}}{{1-\cos 2x}}'),
        }[(t, form)]
        Rr = ('' if num_ == 1 else str(num_)) + r'\sin 2x'
        eqv = den*lhs_i[0] - num_*sp.sin(2*x)
        lo, hi = 0, pi
        sols = [v for v in solve_in(lambda v: eqv.subs(x, v), lo, hi, (False, False))]
        root = sp.sqrt(s2)
        a = q.part(f'<p>Show that ${q.g("L", lhs_i[0], lhs_i[1])}={q.g("Rhs", lhs_i[2], lhs_i[3])}$.</p>', 3).proof()
        if 'cosec' in lhs_i[1]:
            a.step(r'$\frac{1}{\sin 2x}-\frac{\cos 2x}{\sin 2x}\;\left(=\frac{1-\cos 2x}{\sin 2x}\right)$', 'M1', (lhs_i[0], (1-sp.cos(2*x))/sp.sin(2*x)))
        else:
            a.step('attempt to use double angle identities in the numerator and the denominator', 'M1')
        if t == 'tan':
            a.step(r'$=\frac{1-\left(1-2\sin^2x\right)}{2\sin x\cos x}$', 'A1', (lhs_i[0], 2*sp.sin(x)**2/(2*sp.sin(x)*sp.cos(x))))
            a.step(r'$=\frac{2\sin^2 x}{2\sin x\cos x}=\frac{\sin x}{\cos x}$', 'A1').step(r'$=\tan x$', 'AG')
        else:
            a.step(r'$=\frac{2\sin x\cos x}{1-\left(1-2\sin^2x\right)}$', 'A1', (lhs_i[0], 2*sp.sin(x)*sp.cos(x)/(2*sp.sin(x)**2)))
            a.step(r'$=\frac{2\sin x\cos x}{2\sin^2 x}=\frac{\cos x}{\sin x}$', 'A1').step(r'$=\cot x$', 'AG')
        a.note(tip='Start from the more complicated side only. Pick the version of cos 2x that cancels the 1.')
        b = q.part(f'<p>Hence solve the equation ${q.g("eqL", den*lhs_i[0], L)}={q.g("eqR", num_*sp.sin(2*x), Rr)}$ for ${S("0")}<x<{S(chr(92)+"pi")}'
                   + (f',\\;x\\neq {S(tx(pi/2))}' if t == 'tan' else '') + '$.</p>', 5)
        st = ',\\;'.join(tx(s) for s in sols)
        b.ans('set', sols, st)
        dd, k2 = '' if den == 1 else str(den), 2*num_
        if t == 'tan':
            b.step(rf'uses part (a): ${dd}\tan x={k2}\sin x\cos x$', 'M1', (den*sp.tan(x) - k2*sp.sin(x)*sp.cos(x), eqv))
            b.step(r'since $\sin x\neq 0$ for $0<x<\pi$, divides by $\sin x$', 'R1')
            b.step(rf'$\cos^2 x={tx(s2)}$', 'A1')
            b.step(rf'$\cos x=\pm {tx(root)}$', '(A1)', (root**2, s2)).step(f'$x={st}$', 'A1')
            b.slip([s for s in sols if s < pi/2], 'You took only the positive square root. cos x can also be negative here.')
        else:
            b.step(rf'uses part (a): ${dd}\cot x={k2}\sin x\cos x$', 'M1', (den*sp.cot(x) - k2*sp.sin(x)*sp.cos(x), eqv))
            b.step(rf'$\cos x\left({den}-{k2}\sin^2x\right)=0$', 'A1', (eqv*sp.sin(x), sp.cos(x)*(den - k2*sp.sin(x)**2)))
            b.step(r'$\cos x=0$ gives $x=\frac{\pi}{2}$', 'A1', (sp.cos(pi/2), 0))
            b.step(rf'$\sin^2x={tx(s2)}$, so $\sin x={tx(root)}$ since $\sin x>0$ for $0<x<\pi$', 'A1', (root**2, s2)).step(f'$x={st}$', 'A1')
            b.slip([s for s in sols if s != pi/2], 'You divided both sides by cos x and lost the solution cos x = 0. Factorise instead of dividing.')
        b.note(tip='Never divide by something that could be zero. Move everything to one side and factorise, or state why the factor can’t be zero.')

    else:
        (p, w, h) = r.choice([(3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (8, 15, 17), (15, 8, 17)])
        (a1, b1, h1) = r.choice([(3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (1, 2, sp.sqrt(5)), (2, 1, sp.sqrt(5)), (1, 3, sp.sqrt(10)), (3, 1, sp.sqrt(10))])
        need({p, w} != {a1, b1})
        given = r.choice(['tan', 'sec'])
        sA, cA, sB, cB = R(p, h), R(-w, h), sp.radsimp(sp.Integer(a1)/h1), sp.radsimp(sp.Integer(b1)/h1)
        val = sp.radsimp(sA*cB + cA*sB)
        need(val != 0)
        gv = f'$\\tan B={q.g("tB", R(a1, b1))}$' if given == 'tan' else f'$\\sec B={q.g("secB", sp.sympify(h1)/b1)}$'
        q.stem = (f'<p>The angles $A$ and $B$ satisfy $\\sin A={q.g("sA", sA)}$ and {gv}, where ${S(tx(pi/2))}<A<{S(chr(92)+"pi")}$ and ${S("0")}<B<{S(tx(pi/2))}$.</p>')
        a = q.part('<p>Find the exact value of $\\cos A$.</p>', 2).ans('value', cA)
        a.step('attempt to use $\\sin^2A+\\cos^2A=1$ or a right-angled triangle', '(M1)', (sA**2 + cA**2, 1)).step(f'$\\cos A={tx(cA)}$', 'A1')
        a.slip(-cA, 'A is obtuse, so cos A must be negative.')
        b = q.part('<p>Find the exact value of $\\sin(A+B)$.</p>', 4).ans('value', val)
        b.step(f'$\\sin B={tx(sB)}$ and $\\cos B={tx(cB)}$', 'A1', (sB**2 + cB**2, 1), (sB/cB, R(a1, b1)))
        b.step('attempt to use $\\sin(A+B)=\\sin A\\cos B+\\cos A\\sin B$', 'M1')
        b.step(rf'$={tx(sA)}\times {tx(cB)}+\left({tx(cA)}\right)\times {tx(sB)}$', 'A1').step(f'$={tx(val)}$', 'A1', (val, sA*cB + cA*sB))
        b.slip(sp.radsimp(sA*cB - cA*sB), 'You used the formula for sin(A − B), or a positive value of cos A.')
        b.slip(sp.radsimp(cA*cB - sA*sB), 'That is cos(A + B). The question asks for sin(A + B).')
        side = '<' if val > 0 else '>'
        c = q.part('<p>Hence determine whether $A+B$ is less than or greater than $\\pi$. Justify your answer.</p>', 2)
        c.proof()
        c.step(rf'$\frac{{\pi}}{{2}}<A+B<\frac{{3\pi}}{{2}}$ and $\sin(A+B){">" if val > 0 else "<"}0$', 'R1', lambda: bool((val > 0) == (sp.acos(cA) + sp.asin(sB) < pi)))
        c.step(f'so $A+B{side}\\pi$', 'A1').step('<i>Do not award <b>R0A1</b>.</i>')
        c.note(tip='Find the possible range of A + B first. The sign of sine only settles the question once you know which two quadrants are possible.')
    q.stem = q.stem or ''


@family('alg.logs_sequences', 'Logarithms and sequences',
        {'log_arithmetic': ['SL1.2', 'SL1.7'], 'convergent_geometric': ['SL1.8', 'SL1.7'], 'change_of_base': ['SL1.7', 'SL2.7']},
        (1,), 'A', {'log_arithmetic': 3, 'convergent_geometric': 3, 'change_of_base': 3})
def logs(q, r, route):
    if route == 'log_arithmetic':
        a, rr, h = r.int(1, 6), r.int(2, 5), r.int(2, 5)
        p, w = a*(rr-1), a*(rr*rr-1)
        N, X = 2*h + 1, a*rr**h
        need(X < 1500 and a*rr > 2)
        base = r.choice([None, None, 2, 10])
        need(base is None or rr != base)
        Lg = r'\ln ' if base is None else (r'\log_{10} ' if base == 10 else r'\log_2 ')
        lb = (lambda v: ln(v)) if base is None else (lambda v: ln(v)/ln(base))
        t = [q.g('t1', lb(x), f'{Lg}x'), q.g('t2', lb(x+p), f'{Lg}(x+{p})'), q.g('t3', lb(x+w), f'{Lg}(x+{w})')]
        q.stem = f'<p>The first three terms of an arithmetic sequence are ${t[0]}$, ${t[1]}$ and ${t[2]}$, where $x>{S("0")}$.</p>'
        A = q.part('<p>Find the value of $x$.</p>', 4).ans('value', sp.Integer(a))
        A.step(f'attempt to use a common difference: ${Lg}(x+{p})-{Lg}x={Lg}(x+{w})-{Lg}(x+{p})$', 'M1', (lb(a+p) - lb(a), lb(a+w) - lb(a+p)))
        A.step(f'attempt to use a law of logarithms, for example $\\frac{{x+{p}}}{{x}}=\\frac{{x+{w}}}{{x+{p}}}$', 'M1', (R(a+p, a), R(a+w, a+p)))
        A.step(f'${lin([(2*p, "x"), (p*p, "")])}={w}x$', 'A1', (2*p*a + p*p, w*a)).step(f'$x={a}$', 'A1')
        A.note(tip='Three terms u, v, w are arithmetic when 2v = u + w. With logs this becomes (middle)² = (first)(last).')
        C = q.part(f'<p>Find the common difference, giving your answer in the form ${S(Lg.strip())} k$, where $k\\in\\mathbb{{Z}}$.</p>', 1)
        C.ans('value', lb(rr), f'{Lg}{rr}' if base is None else f'\\log_{{{base}}}{rr}').step(f'$d={Lg}{a+p}-{Lg}{a}$', '').step(f'$=' + (f'{Lg}{rr}' if base is None else f'\\log_{{{base}}}{rr}') + '$', 'A1', (lb(a+p) - lb(a), lb(rr)))
        C.slip(lb(p), 'ln(m) − ln(n) is ln(m ÷ n), not ln(m − n).')
        Lx = f'{Lg}{X}' if base is None else f'\\log_{{{base}}}{X}'
        D = q.part(f'<p>The sum of the first $n$ terms of the sequence, where $n\\in\\mathbb{{Z}}^+$, is $n\\,{q.g("Sn", lb(X), Lx)}$. Find the value of $n$.</p>', 3).ans('value', sp.Integer(N))
        D.step(rf'attempt to use the sum formula: $\frac{{n}}{{2}}\left(2{Lg}{a}+(n-1){Lg}{rr}\right)=n\,{Lx}$', 'M1', (R(N, 2)*(2*lb(a) + (N-1)*lb(rr)), N*lb(X)))
        D.step(rf'$\frac{{n-1}}{{2}}{Lg}{rr}={Lg}\frac{{{X}}}{{{a}}}={Lg}{X//a}$' if a > 1 else rf'$\frac{{n-1}}{{2}}{Lg}{rr}={Lg}{X}$', 'A1', (R(N-1, 2)*lb(rr), lb(R(X, a))))
        D.step(f'$n={N}$', 'A1')
        D.slip(sp.Integer(N-1), 'Check your use of (n − 1) in the sum formula.').slip(sp.Integer(h+1), 'You found the term equal to the average, not the number of terms.')
        D.note(tip='Cancel n first, then compare powers inside the logarithm.')
    elif route == 'convergent_geometric':
        t = r.choice(['ln', 'exp', 'logb'])
        a = r.int(1, 6)
        if t == 'ln':
            c = r.nz(-3, 3)
            ratio, rt = ln(x) + c, r'\ln x' + signed(c)
            lo, hi = sp.exp(-1-c), sp.exp(1-c)
            inv = lambda v: sp.exp(v-c)
        elif t == 'exp':
            c = r.int(2, 6)
            ratio, rt = sp.exp(x) - c, rf'\mathrm{{e}}^x-{c}'
            lo, hi = ln(c-1), ln(c+1)
            inv = lambda v: ln(v+c)
        else:
            c, bb = r.nz(-3, 3), r.choice([2, 3, 4])
            ratio, rt = ln(x)/ln(bb) + c, rf'\log_{bb}x' + signed(c)
            lo, hi = sp.Integer(bb)**(-1-c), sp.Integer(bb)**(1-c)
            inv = lambda v: sp.Integer(bb)**(v-c)
        rv = R(r.nz(-3, 3), r.int(2, 5))
        need(abs(rv) < 1)
        Sm = a/(1-rv)
        need(Sm.q <= 9)
        if t == 'logb':
            need(rv.q == 2)
        xs = inv(rv)
        b1 = rt if a == 1 else rf'{a}\left({rt}\right)'
        b2 = (str(a) if a > 1 else '') + rf'\left({rt}\right)^2'
        q.stem = f'<p>Consider the infinite geometric series ${q.g("a", a)}+{q.g("u2", a*ratio, b1)}+{S(b2)}+\\ldots$, where $x\\in\\mathbb{{R}}' + (f',\\;x>{S("0")}' if t != 'exp' else '') + '$.</p>'
        q.stem = q.stem.replace(f'+⟦u2¦{b1}⟧', f'+⟦u2¦{b1}⟧') if a > 1 else q.stem.replace(f'+⟦u2¦{b1}⟧', f'+(⟦u2¦{b1}⟧)')
        A = q.part('<p>Find the set of values of $x$ for which the series converges.</p>', 4).ans('interval', (lo, hi), f'{tx(lo)}&lt;x&lt;{tx(hi)}' if lo != 0 else f'0&lt;x&lt;{tx(hi)}')
        A.step(f'common ratio is ${rt}$', '(A1)').step(f'attempt to use $|r|<1$: &nbsp; $-1<{rt}<1$', 'M1')
        A.step(f'${tx(lo)}&lt;x&lt;{tx(hi)}$', 'A1A1', (ratio.subs(x, lo), -1), (ratio.subs(x, hi), 1))
        A.step('<i>Award <b>A1</b> for each correct end point. Award at most <b>A1A0</b> if either inequality is not strict.</i>')
        A.note(tip='Convergence needs −1 < r < 1, and both inequalities matter. Undo the function on all three sections of the inequality at once.')
        B = q.part(f'<p>Given that the sum of the series is ${q.g("S", Sm)}$, find the exact value of $x$.</p>', 3).ans('value', xs)
        B.step(rf'attempt to use $S_\infty=\frac{{u_1}}{{1-r}}$: &nbsp; $\frac{{{a}}}{{1-\left({rt}\right)}}={tx(Sm)}$', 'M1', (a/(1-ratio.subs(x, xs)), Sm))
        B.step(f'${rt}={tx(rv)}$', 'A1', (ratio.subs(x, xs), rv)).step(f'$x={tx(xs)}$', 'A1')
        B.slip(inv(-rv), 'Sign slip when solving 1 − r = u₁/S. Check your value of r.')
        B.note(tip='Find r as a number first, check that |r| < 1, and only then solve for x.')
    else:
        b, w = r.choice([2, 3, 4, 5]), r.int(0, 4)
        s, t = r.int(w+1, w+9), r.int(-6, w-1) if w-1 >= -6 else -1
        uu, vv = (s + t - 2*w), (w*w - s*t)
        need(uu != 0 and vv > 0 and s*uu + vv > 0 and (uu > 0 or vv + uu*s > 0))
        need(t != 0 and abs(t-w) != 0)
        L1 = 'x' if w == 0 else f'\\left(x-{w}\\right)'
        in2 = uu*x + vv
        q.stem = ''
        R2 = q.g('R', ln(in2)/ln(b*b), rf'\log_{{{b*b}}}\left({tx(in2)}\right)')
        A = q.part(rf'<p>Show that ${R2}=\frac{{{S("1")}}}{{{S("2")}}}{q.g("half", ln(in2)/ln(b), rf"{chr(92)}log_{{{b}}}{chr(92)}left({tx(in2)}{chr(92)}right)")}$.</p>', 2).proof()
        A.step(rf'attempt to change base: $\log_{{{b*b}}}\left({tx(in2)}\right)=\frac{{\log_{b}\left({tx(in2)}\right)}}{{\log_{b}{b*b}}}$', 'M1')
        A.step(rf'$\log_{b}{b*b}=2$', 'A1', (ln(b*b)/ln(b), 2)).step(rf'$=\frac{{1}}{{2}}\log_{b}\left({tx(in2)}\right)$', 'AG')
        B = q.part(rf'<p>Hence solve the equation ${q.g("L", ln(x-w)/ln(b), rf"{chr(92)}log_{{{b}}}{L1}")}={R2}$.</p>', 5).ans('value', sp.Integer(s))
        B.step(rf'uses part (a): $2\log_{b}{L1}=\log_{b}\left({tx(in2)}\right)$', 'M1').step(f'${L1}^2={tx(in2)}$', 'A1', ((s-w)**2, uu*s+vv), ((t-w)**2, uu*t+vv))
        B.step(rf'$\left(x{signed(-s)}\right)\left(x{signed(-t)}\right)=0$', 'A1', (sp.expand((x-w)**2 - in2), sp.expand((x-s)*(x-t))))
        B.step(f'$x={t}$ is rejected, because ${"x" if w == 0 else f"x-{w}"}$ must be positive', 'R1', lambda: t - w < 0).step(f'$x={s}$', 'A1')
        B.slip(sp.Integer(t), 'This root makes the logarithm’s argument negative, so it has to be rejected.')
        B.slip([s, t], 'You kept both roots. Check each one in the original logarithms: one makes an argument negative.')
        B.note(tip='After solving a log equation, always test each root in the original equation and write down why you reject one.')
