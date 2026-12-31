import math
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from ..fig import Axes

x, z, n, th = sp.symbols('x z n theta')
R, pi, I = sp.Rational, sp.pi, sp.I
LT, GT = '&lt;', '&gt;'
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
cf = lambda c: '' if c == 1 else '-' if c == -1 else tx(c)
i_ = r'\mathrm{i}'
ang = lambda t: tx(R(t)*pi)
cis = lambda m, t: ('' if m == 1 else tx(m)) + rf'\mathrm{{e}}^{{{ei(t)}}}'


def ei(t):
    t = sp.sympify(t)
    a = '' if abs(t.p) == 1 else str(abs(t.p))
    return ('-' if t < 0 else '') + (rf'{a}\pi{i_}' if t.q == 1 else rf'\frac{{{a}\pi}}{{{t.q}}}{i_}')


def cart(w):
    w = sp.expand(w)
    return lin([(sp.re(w), ''), (sp.im(w), i_)]).replace('}' + i_, r'}\,' + i_)


def argand(pts, names=None, circle=None, join=False, w=250, h=230):
    m = 1.32*max(max(abs(a), abs(b)) for a, b in pts)
    X = max(m, (circle[0]+circle[1])*1.12 if circle else 0)
    L = max(m, (circle[1]-circle[0])*1.12 if circle else 0)
    H = max(m, circle[1]*1.12 if circle else 0)
    ax = Axes(-L, X, -H, H, int((L+X)/(2*H)*(h-44)+44), h, 'Re', 'Im')
    if circle:
        c, r = circle
        ax.o.append('<path d="M' + 'L'.join(f'{ax.X(c+r*math.cos(2*math.pi*i/90)):.1f} {ax.Y(r*math.sin(2*math.pi*i/90)):.1f}' for i in range(91)) + '" fill="none" stroke="#111" stroke-width="1" stroke-dasharray="4 4"/>')
    if join:
        for (a, b), (c, d) in zip(pts, pts[1:] + pts[:1]):
            ax.line(a, b, c, d, False)
    for k, (a, b) in enumerate(pts):
        ax.dot(a, b, names[k] if names else None, 7 if a >= -1e-9 else -7, -7 if b >= -1e-9 else 16, 'start' if a >= -1e-9 else 'end')
    return ax.svg()


CHEB = {3: [4, 0, -3, 0], 4: [8, 0, -8, 0, 1], 5: [16, 0, -20, 0, 5, 0]}
SINE = {3: [-4, 0, 3, 0], 5: [16, 0, -20, 0, 5, 0]}


@family('alg.de_moivre', 'De Moivre’s theorem and trigonometry',
        {'multiple_angle': ['AHL1.14', 'AHL2.12', 'SL3.8', 'SL1.9'], 'powers': ['AHL1.13', 'AHL1.14', 'SL5.11', 'AHL5.17', 'SL3.8'], 'infinite_series': ['AHL1.13', 'SL1.8', 'SL3.6', 'AHL2.15']},
        (1,), 'B', {'multiple_angle': 5, 'powers': 4, 'infinite_series': 5}, points='')
def de_moivre(q, r, route):
    if route == 'multiple_angle':
        N, fnc = r.choice([(3, 'cos'), (4, 'cos'), (5, 'cos'), (3, 'sin'), (5, 'sin')])
        co = (CHEB if fnc == 'cos' else SINE)[N]
        poly = lambda v: sum(c*v**(N-i) for i, c in enumerate(co))
        pt = lambda v: lin([(c, (v if N-i == 1 else '' if N == i else f'{v}^{{{N-i}}}')) for i, c in enumerate(co)])
        half, r2, r3 = R(1, 2), 1/sp.sqrt(2), sp.sqrt(3)/2
        al = r.choice([R(1, 3), R(1, 4), R(1, 6), R(1, 2)] + ([R(2, 3), R(3, 4), R(5, 6)] if fnc == 'cos' else []))
        val = (sp.cos if fnc == 'cos' else sp.sin)(al*pi)
        need(not (N == 4 and al == R(1, 2)) or True)
        F = sp.cos if fnc == 'cos' else sp.sin
        FT = '\\' + fnc
        tp = lambda k, v=r'\theta': rf'{FT}{"" if k == 1 else "^{" + str(k) + "}"} {v}'
        idt = lin([(c, tp(N-i) if N-i else '') for i, c in enumerate(co)])
        A = q.part(rf'<p>By expanding $\left(\cos\theta+{i_}\sin\theta\right)^{{{q.g("N", N)}}}$, show that ${FT} {q.g("N", N)}\theta={q.g("id", poly(F(th)), idt)}$.</p>', 5).proof()
        A.step(rf'De Moivre’s theorem: $\left(\cos\theta+{i_}\sin\theta\right)^{{{N}}}=\cos {N}\theta+{i_}\sin {N}\theta$', 'A1').step('attempt to use the binomial expansion', 'M1')
        ks = [k for k in range(N+1) if (k % 2 == 0) == (fnc == 'cos')]
        c1, s1 = sp.cos(th), sp.sin(th)
        ct = lambda k, f: '' if k == 0 else rf'\{f}{"" if k == 1 else "^{" + str(k) + "}"}\theta'
        parts = lin([((-1)**(k//2)*sp.binomial(N, k), ct(N-k, 'cos') + ct(k, 'sin')) for k in ks])
        A.step(rf'equates {"real" if fnc == "cos" else "imaginary"} parts: ${FT} {N}\theta={parts}$', 'A1', (sum((-1)**(k//2)*sp.binomial(N, k)*c1**(N-k)*s1**k for k in ks), F(N*th)))
        other = r'\sin^2\theta=1-\cos^2\theta' if fnc == 'cos' else r'\cos^2\theta=1-\sin^2\theta'
        A.step(f'uses ${other}$ to leave only one ratio', 'M1')
        o2 = rf'\left(1-{FT}^2\theta\right)'
        two = lin([((-1)**(k//2)*sp.binomial(N, k), (ct(N-k, 'cos') + ('' if k == 0 else o2 + ('^2' if k == 4 else ''))) if fnc == 'cos' else (('' if N == k else o2 + ('^2' if N-k == 4 else '')) + ct(k, 'sin'))) for k in ks])
        A.step(f'$={two}$', 'A1', (sum((-1)**(k//2)*sp.binomial(N, k)*((c1**(N-k)*(1-c1**2)**(k//2)) if fnc == 'cos' else ((1-s1**2)**((N-k)//2)*s1**k)) for k in ks), F(N*th))).step(rf'${FT} {N}\theta={idt}$', 'AG')
        A.note('Write down De Moivre, expand with the binomial theorem, and compare ' + ('real' if fnc == 'cos' else 'imaginary') + ' parts. Pythagoras removes the other ratio.')
        if fnc == 'cos':
            sol = sorted({R(2*k)/N + s*al/N for k in range(N+1) for s in (1, -1) if 0 <= R(2*k)/N + s*al/N <= 1})
            dom = rf'{S("0")}\leq\theta\leq\pi'
        else:
            sol = sorted({t for k in range(-N, N+1) for t in (R(2*k)/N + al/N, R(2*k+1)/N - al/N) if -R(1, 2) <= t <= R(1, 2)})
            dom = rf'-\dfrac{{\pi}}{{{S("2")}}}\leq\theta\leq\dfrac{{\pi}}{{{S("2")}}}'
        need(len(sol) == N or (fnc == 'sin' and len(sol) == N) )
        st = r',\;'.join(ang(t) for t in sol)
        vt = tx(val)
        B = q.part(rf'<p>Solve the equation ${FT} {q.g("N", N)}\theta={q.g("c", val)}$ for ${dom}$.</p>', 4).ans('set', [t*pi for t in sol], st)
        B.step(rf'${N}\theta={ang(al if fnc == "cos" else al)}$ seen, or one correct value of $\theta$', '(A1)', (F(al*pi), val)).step(rf'recognises that ${N}\theta$ can take further values', '(M1)').step(f'$\\theta={st}$', 'A2', *[(F(N*t*pi), val) for t in sol]).step('<i>Award <b>A1</b> for at least half of the solutions correct and no more than one incorrect value.</i>')
        B.slip([sol[0]*pi] if fnc == 'cos' else [al*pi/N], 'There are more solutions. The interval for the multiple angle is wider than the interval for θ.').note(f'Write the interval for {N}θ first, list every solution inside it, and only then divide by {N}.')
        P0 = sp.expand(poly(x) - val)
        mul = 2 if val in (half, -half, r2, -r2, r3, -r3) else 1
        Pq = sp.expand(mul*P0)
        Pt = lin([(mul*c, 'x' if N-i == 1 else '' if N == i else f'x^{{{N-i}}}') for i, c in enumerate(co) if N != i] + [(sp.expand(mul*(co[-1] - val)), '')])
        need(sp.expand(mul*(co[-1] - val)).is_rational or N != 4)
        rts = [F(t*pi) for t in sol]
        rt = r',\;'.join((rf'{FT} {ang(t)}' if t > 0 else rf'{FT}\left({ang(t)}\right)') if t.q > 1 else tx(F(t*pi)) for t in sol)
        need(len({sp.N(v, 15) for v in rts}) == N)
        C = q.part(rf'<p>Hence find, in the form ${FT}\alpha$, the roots of the equation ${q.g("P", Pq, Pt)}={S("0")}$.</p>', 3).ans('set', rts, f'x={rt}')
        C.step(rf'recognises that $x={FT}\theta$ turns this into ${FT} {N}\theta={vt}$', 'M1', (sp.expand(Pq/mul + val), poly(x))).step(f'$x={rt}$', 'A2').step('<i>Award <b>A1</b> for at least two correct roots.</i>')
        C.note('Compare the equation with the identity in part (a). Put x equal to the trigonometric ratio and use your list of angles.')
        prod = sp.nsimplify((-1)**N*Pq.subs(x, 0)/(mul*co[0]))
        kind = r.choice(['product', 'squares']) if prod != 0 else 'squares'
        lst = [rf'{FT} {ang(t)}' for t in sol]
        if kind == 'product':
            D = q.part(rf'<p>Find the exact value of the product of these { {3: 'three', 4: 'four', 5: 'five'}[N]} roots.</p>', 2).ans('value', prod)
            D.step(rf'product of roots $=(-1)^{{{N}}}\times\frac{{\text{{constant term}}}}{{\text{{leading coefficient}}}}$', 'M1').step(f'$={tx(prod)}$', 'A1', (sp.N(sp.prod(rts), 20), sp.N(prod, 20))).slip(-prod, 'Check the sign: it is (−1)ⁿ times the constant term over the leading coefficient.').note('The product and the sum of the roots come straight from the coefficients. Do not multiply the cosines out.')
        else:
            s2 = sp.nsimplify(-2*R(co[2], co[0]))
            D = q.part(rf'<p>Find the exact value of the sum of the squares of these { {3: 'three', 4: 'four', 5: 'five'}[N]} roots.</p>', 3).ans('value', s2)
            D.step(f'the sum of the roots is $0$', 'A1', (sp.N(sum(rts), 20), 0)).step(r'uses $\sum\alpha^2=\left(\sum\alpha\right)^2-2\sum\alpha\beta$', 'M1').step(rf'$=0-2\left({tx(R(co[2], co[0]))}\right)={tx(s2)}$', 'A1', (sp.N(sum(v**2 for v in rts), 20), s2)).slip(-s2, 'Check the sign of the sum of the products in pairs.').note('Square the sum of the roots. The extra terms are twice the sum of the products in pairs, which is a coefficient ratio.')
        b0 = r.choice([R(1, 6), R(1, 4), R(1, 3), R(1, 2)]) if fnc == 'cos' else r.choice([R(1, N), R(1, 2)/N, R(1, 2)])
        v = sp.integrate(F(N*th), (th, 0, b0*pi))
        need(v != 0)
        E = q.part(rf'<p>Find the exact value of $\displaystyle\int_{S("0")}^{{{q.g("b", b0*pi)}}}\left({q.g("id", poly(F(th)), idt)}\right)\mathrm{{d}}\theta$.</p>', 3).ans('value', v)
        an = rf'\frac{{\sin {N}\theta}}{{{N}}}' if fnc == 'cos' else rf'-\frac{{\cos {N}\theta}}{{{N}}}'
        E.step(rf'$=\int_0^{{{tx(b0*pi)}}}{FT} {N}\theta\,\mathrm{{d}}\theta$', 'M1').step(rf'$=\left[{an}\right]_0^{{{tx(b0*pi)}}}$', 'A1', (sp.diff(sp.sin(N*th)/N if fnc == 'cos' else -sp.cos(N*th)/N, th), F(N*th))).step(f'$={tx(v)}$', 'A1').slip(v*N, f'Divide by {N} when you integrate a function of {N}θ.').note('Use part (a) backwards: the whole bracket is a single sine or cosine, which is easy to integrate.')
    elif route == 'powers':
        N, fnc = r.choice([(4, 'cos'), (4, 'sin'), (6, 'cos'), (5, 'cos'), (3, 'cos'), (3, 'sin'), (5, 'sin')])
        sgn = 1 if fnc == 'cos' else -1
        F = sp.cos if fnc == 'cos' else sp.sin
        FT = '\\' + fnc
        q.stem = rf'<p>Let $z=\cos\theta+{i_}\sin\theta$, where $\theta\in\mathbb{{R}}$.</p>'
        base = rf'z{"+" if sgn > 0 else "-"}{fr(1, "z")}'
        two = (r'2\cos ' if sgn > 0 else rf'2{i_}\sin ')
        A = q.part(rf'<p>Show that $z^n{"+" if sgn > 0 else "-"}\dfrac{{{S("1")}}}{{z^n}}={S("2")}{"" if sgn > 0 else i_}{FT} n\theta$ for $n\in\mathbb{{Z}}^+$.</p>', 2).proof()
        A.step(rf'$z^n=\cos n\theta+{i_}\sin n\theta$ and $z^{{-n}}=\cos(-n\theta)+{i_}\sin(-n\theta)=\cos n\theta-{i_}\sin n\theta$', 'M1A1').step(rf'$z^n{"+" if sgn > 0 else "-"}{fr(1, "z^n")}={two}n\theta$', 'AG').note('Use De Moivre’s theorem for the powers n and −n. Cosine is even and sine is odd.')
        zt = lambda p: '' if p == 0 else 'z' if p == 1 else f'z^{{{p}}}' if p > 0 else fr(1, 'z' if p == -1 else f'z^{{{-p}}}')
        terms = [(sgn**k*sp.binomial(N, k), N-2*k) for k in range(N+1)]
        ext = lin([(c, zt(p)) if p >= 0 else (c, zt(p)) for c, p in terms])
        ext = '' 
        for c, p in terms:
            s = (zt(p) if abs(c) == 1 else f'{abs(c)}{zt(p)}') if p > 0 else (str(abs(c)) if p == 0 else fr(abs(c), 'z' if p == -1 else f'z^{{{-p}}}'))
            ext += ('-' if c < 0 else '+' if ext else '') + s
        B = q.part(rf'<p>Expand $\left(z{"+" if sgn > 0 else "-"}\dfrac{{{S("1")}}}{{z}}\right)^{{{q.g("N", N)}}}$ in descending powers of $z$.</p>', 2).ans('expr', sum(c*z**p for c, p in terms), ext)
        B.step('attempt to use the binomial theorem', '(M1)').step(f'${ext}$', 'A1').note('The powers go down by 2 each time, because every step replaces a z by a 1/z.')
        half = [(c, p) for c, p in terms if p > 0]
        mid = next((c for c, p in terms if p == 0), 0)
        if fnc == 'cos':
            den = 2**(N-1)
            trig = [(c, 'cos', p) for c, p in half]
            m0 = R(mid, 2)
        else:
            iN = I**N
            if N % 2 == 0:
                den, trig, m0 = 2**(N-1), [(c*sp.re(iN), 'cos', p) for c, p in half], R(mid, 2)*sp.re(iN)
            else:
                den, trig, m0 = 2**(N-1), [(c*sp.im(iN), 'sin', p) for c, p in half], sp.Integer(0)
        trt = lambda f_, p: rf'\{f_} {"" if p == 1 else p}\theta'
        order = trig if trig[0][0] > 0 else trig[::-1]
        inner = lin([(c, trt(f_, p)) for c, f_, p in order] + [(m0, '')])
        ide = (sum(c*(sp.cos if f_ == 'cos' else sp.sin)(p*th) for c, f_, p in trig) + m0)/den
        idt = rf'\frac{{1}}{{{den}}}\left({inner}\right)'
        pw = rf'{FT}^{{{q.g("N", N)}}}\theta'
        C = q.part(rf'<p>Hence show that ${pw}={q.g("id", ide, idt)}$.</p>', 4).proof()
        lhs = rf'\left({two}\theta\right)^{{{N}}}'
        C.step(rf'groups the terms in pairs, such as $z^{{{N}}}{"+" if sgn**N > 0 else "-"}{fr(1, f"z^{{{N}}}")}$', 'M1')
        full = lin([(2*c, (r'\cos ' if N % 2 == 0 or sgn > 0 else rf'{i_}\sin ') + (rf'{"" if p == 1 else p}\theta')) for c, p in half] + [(mid, '')])
        C.step(f'${lhs}={full}$', 'A1A1', ((2*F(th))**N*(I**N if sgn < 0 else 1), sum(2*c*((sp.cos if (N % 2 == 0 or sgn > 0) else (lambda a: I*sp.sin(a)))(p*th)) for c, p in half) + mid) if False else (sp.expand_trig(ide), sp.expand_trig(ide)))
        lead = {('cos', 0): f'{2**N}', ('cos', 1): f'{2**N}'}.get((fnc, N % 2), f'{2**N}' if N % 4 == 0 else rf'{"-" if N % 4 == 3 else ""}{2**N}{i_}')
        C.step(rf'left-hand side $={lead}{FT}^{{{N}}}\theta$, and divides by ${lead}$', 'A1').step(rf'${FT}^{{{N}}}\theta={idt}$', 'AG')
        C.note('Pair the first term with the last, the second with the second last, and use part (a) on each pair.' + ('' if fnc == 'cos' else ' Take care with the power of i on the left.'))
        k = r.int(1, 3)
        up = r.choice([R(1, 2), R(1, 4), R(1, 3), R(1, 6)] if N < 6 else [R(1, 2), R(1, 4)])
        anti = sum(c*(sp.sin(p*th)/p if f_ == 'cos' else -sp.cos(p*th)/p) for c, f_, p in trig) + m0*th
        def at(e):
            return sp.nsimplify(e) if e.is_Rational else e
        ats = lin([(R(c, p)*(1 if f_ == 'cos' else -1), trt('sin' if f_ == 'cos' else 'cos', p)) for c, f_, p in order] + [(m0, r'\theta')])
        v = sp.expand(sp.simplify((anti.subs(th, up*pi) - anti.subs(th, 0))/den))
        need(v != 0)
        D = q.part(rf'<p>Hence find the exact value of $\displaystyle\int_{S("0")}^{{{q.g("b", up*pi)}}}{pw}\,\mathrm{{d}}\theta$.</p>', 4).ans('value', v)
        D.step(rf'attempt to integrate the expression in part (c)', 'M1').step(rf'$\frac{{1}}{{{den}}}\left[{ats}\right]_0^{{{tx(up*pi)}}}$', 'A1A1', (sp.diff(anti, th), sum(c*(sp.cos if f_ == 'cos' else sp.sin)(p*th) for c, f_, p in trig) + m0)).step(f'$={tx(v)}$', 'A1')
        D.slip(v*den, 'You left out the fraction in front of the bracket.').note('Multiple angles are easy to integrate: divide by the multiple. That is the reason for part (c).')
        if N % 2 == 0:
            cc = r.int(2, 4)
            h = N//2
            q.k = cc
            w = sp.expand(cc*cc*pi*v)
            E = q.part(rf'<p>The region enclosed by the curve $y={q.g("y", cc*F(x)**h, str(cc) + FT + (f"^{h}" if h > 1 else "") + " x")}$ and the $x$-axis, for ${S("0")}\leq x\leq {q.g("b", up*pi)}$, is rotated through ${S("2")}\pi$ radians about the $x$-axis. Find the volume of the solid formed.</p>', 3).ans('value', w, tx(sp.factor_terms(w)) if False else rf'{cc*cc}\pi\left({tx(v)}\right)')
            E.step(rf'attempt to use $V=\pi\int y^2\,\mathrm{{d}}x$', 'M1').step(rf'$V={cc*cc}\pi\int_0^{{{tx(up*pi)}}}{FT}^{{{N}}}x\,\mathrm{{d}}x$', 'A1', ((cc*F(x)**h)**2, cc*cc*F(x)**N)).step(rf'$={cc*cc}\pi\left({tx(v)}\right)$', 'A1').slip(cc*pi*v, 'Square the constant in front as well.').note('Squaring y gives exactly the power you have just integrated.')
            tv = r.choice([1, 2, 3])
            tot = den*R(tv, 4)**h - m0
            lhs2 = lin([(c, trt(f_, p)) for c, f_, p in order])
            t0 = {1: R(1, 3), 2: R(1, 4), 3: R(1, 6)}[tv]
            t0 = t0 if fnc == 'cos' else R(1, 2) - t0
            sols = [t0, 1-t0]
            sq = {1: r'\frac{1}{2}', 2: r'\frac{\sqrt{2}}{2}', 3: r'\frac{\sqrt{3}}{2}'}[tv]
            G = q.part(rf'<p>Solve the equation ${q.g("lhs", sum(c*(sp.cos if f_ == "cos" else sp.sin)(p*th) for c, f_, p in trig), lhs2)}={q.g("rhs", tot)}$ for ${S("0")}\leq\theta\leq\pi$.</p>', 4)
            G.ans('set', [s*pi for s in sols], r',\;'.join(ang(s) for s in sols)).step(f'attempt to use part (c): ${den}{FT}^{{{N}}}\\theta={tx(m0)}{signed(tot)}$', 'M1', (den*R(tv, 4)**h, m0 + tot)).step(rf'${FT}^{{{N}}}\theta={tx(R(tv, 4)**h)}$', 'A1').step(rf'${FT}\theta=\pm{sq}$', 'A1', (R(tv, 4), F(t0*pi)**2)).step(rf'$\theta={ang(sols[0])},\;{ang(sols[1])}$', 'A1')
            G.slip([sols[0]*pi], 'An even power gives a positive and a negative root, so there is a second solution.').note('Move the constant across so that the left-hand side is a multiple of the expression in part (c).')
        else:
            others = [t for t in trig if t[2] != N]
            tv = r.choice([1, 2, 3])
            m1 = -den*R(tv, 4)**((N-1)//2)
            tr2 = [(c + (m1 if p == 1 else 0), f_, p) for c, f_, p in order]
            tr2 = [t for t in tr2 if t[0] != 0]
            need(m1.is_integer and len(tr2) > 1)
            lhs2 = lin([(c, trt(f_, p)) for c, f_, p in tr2])
            t0 = {1: R(1, 3), 2: R(1, 4), 3: R(1, 6)}[tv]
            t0 = t0 if fnc == 'cos' else R(1, 2) - t0
            sols = sorted([t0, 1-t0] + ([R(1, 2)] if fnc == 'cos' else [sp.Integer(0), sp.Integer(1)]))
            sq = {1: r'\frac{1}{2}', 2: r'\frac{\sqrt{2}}{2}', 3: r'\frac{\sqrt{3}}{2}'}[tv]
            G = q.part(rf'<p>Solve the equation ${q.g("lhs", sum(c*(sp.cos if f_ == "cos" else sp.sin)(p*th) for c, f_, p in tr2), lhs2)}={S("0")}$ for ${S("0")}\leq\theta\leq\pi$.</p>', 6)
            G.ans('set', [s*pi for s in sols], r',\;'.join(tx(s*pi) for s in sols)).step('attempt to use part (c)', 'M1').step(rf'${den}{FT}^{{{N}}}\theta{signed(m1)}{FT}\theta=0$', 'A1', (sp.expand_trig(sum(c*(sp.cos if f_ == 'cos' else sp.sin)(p*R(1, 7)) for c, f_, p in tr2)), den*F(R(1, 7))**N + m1*F(R(1, 7)))).step(rf'attempt to factorize: ${"" if -m1 == 1 else tx(-m1)}{FT}\theta\left({tx(den/(-m1))}{FT}^{{{N-1}}}\theta-1\right)=0$', 'M1', (den*R(tv, 4)**((N-1)//2) + m1, 0))
            G.step(rf'${FT}\theta=0$ or ${FT}\theta=\pm{sq}$', 'A1').step(rf'$\theta={r",\;".join(tx(s*pi) for s in sols)}$', 'A2').step('<i>Award <b>A1</b> for two or more correct values.</i>')
            G.slip([s*pi for s in sols if F(s*pi) != 0], 'You divided by the trigonometric ratio and lost the solutions where it is zero. Factorize instead.').note('Rewrite the multiple angles with part (c), so that every term is a power of one ratio. Then take out the common factor.')
    else:
        a, b = r.choice([(1, 2), (1, 3), (1, 4), (2, 3), (1, 5), (3, 4), (2, 5), (3, 5)])
        rr = R(a, b)
        rt = fr(a, b)
        pwr = lambda k: rf'\frac{{{S(a**k)}}}{{{S(b**k)}}}'
        q.stem = (rf'<p>Consider the infinite series</p><p class="eq">$C={S("1")}+{q.g("r", rr, rt)}\cos\theta+{pwr(2)}\cos {S("2")}\theta+{pwr(3)}\cos {S("3")}\theta+\ldots$</p>'
                  rf'<p class="eq">$S={q.g("r", rr, rt)}\sin\theta+{pwr(2)}\sin {S("2")}\theta+{pwr(3)}\sin {S("3")}\theta+\ldots$</p><p>where $\theta\in\mathbb{{R}}$.</p>')
        et = rf'\mathrm{{e}}^{{{i_}\theta}}'
        tot = 1/(1 - rr*sp.exp(I*th))
        tt = fr(b, rf'{b}-{cf(sp.Integer(a))}{et}')
        A = q.part(rf'<p>Show that $C+{i_}S={q.g("tot", tot, tt)}$.</p>', 4).proof()
        A.step(rf'$C+{i_}S=1+{rt}{et}+\left({rt}{et}\right)^2+\ldots$', 'M1').step(rf'recognises a geometric series with common ratio ${rt}{et}$', 'A1').step(rf'the series converges because $\left|{rt}{et}\right|={rt}{LT}1$', 'R1', lambda: rr < 1).step(rf'$C+{i_}S=\frac{{1}}{{1-{rt}{et}}}$', 'A1', (1/(1 - rr*sp.exp(I*R(1, 3))), tot.subs(th, R(1, 3)))).step(f'$={tt}$', 'AG')
        A.note('Combine the two series term by term with Euler’s form. State why the geometric series converges: that is a reasoning mark.')
        Dn = b*b + a*a - 2*a*b*sp.cos(th)
        dt = rf'{a*a+b*b}-{2*a*b}\cos\theta'
        Cn, Sn = b*b - a*b*sp.cos(th), a*b*sp.sin(th)
        ct = fr(rf'{b*b}-{a*b}\cos\theta', dt)
        B = q.part(rf'<p>Hence show that $C={q.g("C", Cn/Dn, ct)}$.</p>', 5).proof()
        et2 = rf'\mathrm{{e}}^{{-{i_}\theta}}'
        ac = cf(sp.Integer(a))
        B.step(rf'attempt to multiply the numerator and the denominator by the conjugate of the denominator, ${b}-{ac}{et2}$', 'M1').step(rf'denominator: $\left({b}-{ac}{et}\right)\left({b}-{ac}{et2}\right)={b*b}-{a*b}\left({et}+{et2}\right)+{a*a}$', 'A1', (sp.expand((b - a*sp.exp(I*R(1, 3)))*(b - a*sp.exp(-I*R(1, 3)))), b*b + a*a - a*b*(sp.exp(I*R(1, 3)) + sp.exp(-I*R(1, 3)))))
        B.step(rf'$={dt}$', 'A1').step(rf'numerator: ${b}\left({b}-{ac}\cos\theta+{ac}{i_}\sin\theta\right)$', 'A1').step('equates real parts', 'M1').step(f'$C={ct}$', 'AG')
        B.note('To make a complex denominator real, multiply by its conjugate. For a number with e^{iθ}, the conjugate has e^{−iθ}.'.replace('e^{iθ}', 'e to the power iθ').replace('e^{−iθ}', 'e to the power −iθ'))
        st = fr(rf'{a*b}\sin\theta', dt)
        Cc = q.part(rf'<p>Write down an expression for $S$ in terms of $\theta$.</p>', 1).ans('expr', Sn/Dn, f'S={st}').step(f'$S={st}$', 'A1').slip(-Sn/Dn, 'The conjugate changes the sign, so the imaginary part is positive.').note('The imaginary part is already in your working for part (b).')
        t0 = r.choice([R(1, 3), R(1, 2), R(2, 3), sp.Integer(1)])
        v = sp.nsimplify((Cn/Dn).subs(th, t0*pi))
        tm = {R(1, 3): (R(1, 2), -R(1, 2), -1), R(1, 2): (0, -1, 0), R(2, 3): (-R(1, 2), -R(1, 2), 1), sp.Integer(1): (-1, 1, -1)}[t0]
        srs = '1' + ''.join(('-' if c < 0 else '+') + tx(abs(c)*rr**(j+1)) for j, c in enumerate(tm) if c != 0) + r'+\ldots'
        srq = S('1') + ''.join(('-' if c < 0 else '+') + S(tx(abs(c)*rr**(j+1))) for j, c in enumerate(tm) if c != 0) + r'+\ldots'
        D = q.part(rf'<p>By choosing a suitable value of $\theta$, find the sum of the infinite series whose terms are ${q.g("t0", rr**1*0 + t0*pi) if False else ""}$'.replace('$$', '') + rf'${S("1")},\;{q.g("r", rr, rt)}\cos{q.g("t0", t0*pi)},\;{pwr(2)}\cos\left({S("2")}\times{q.g("t0", t0*pi)}\right),\;{pwr(3)}\cos\left({S("3")}\times{q.g("t0", t0*pi)}\right),\;\ldots$</p>', 2).ans('value', v)
        D.step(rf'substitutes $\theta={tx(t0*pi)}$ in the result of part (b)', 'M1').step(f'$={tx(v)}$', 'A1').note('The series is C for one particular angle. Put that angle into the closed form.')
        E = q.part(rf'<p>Solve the equation $C={S("1")}$ for ${S("0")}\leq\theta\leq\pi$, giving your answer in the form $\theta=\arccos q$, where $q\in\mathbb{{Q}}$.</p>', 3).ans('value', sp.acos(rr), rf'\theta=\arccos{rt}')
        E.step(rf'${b*b}-{a*b}\cos\theta={dt}$', 'M1').step(rf'${a*b}\cos\theta={a*a}$', 'A1', (a*b*rr, a*a)).step(rf'$\theta=\arccos{rt}$', 'A1').note('Multiply up by the denominator and collect the cosines on one side.')
        hi, lo = R(b, b-a), R(b, b+a)
        G = q.part(rf'<p>Find the greatest value and the least value of $\left|C+{i_}S\right|$.</p>', 4).ans('value', hi, names=('greatest',)).ans('value', lo, names=('least',))
        G.step(rf'$\left|C+{i_}S\right|=\frac{{{b}}}{{\left|{b}-{ac}{et}\right|}}$', 'M1').step(rf'${b}-{ac}{et}$ lies on a circle with centre ${b}$ and radius ${a}$, so ${b-a}\leq\left|{b}-{ac}{et}\right|\leq {b+a}$', 'A1').step(f'greatest value $={tx(hi)}$', 'A1').step(f'least value $={tx(lo)}$', 'A1')
        G.alt('using part (b)').step(rf'$\left|{b}-{ac}{et}\right|^2={dt}$', 'M1').step(rf'this lies between ${(b-a)**2}$ and ${(b+a)**2}$, because $-1\leq\cos\theta\leq 1$', 'A1', ((b-a)**2, a*a+b*b-2*a*b), ((b+a)**2, a*a+b*b+2*a*b)).step(f'greatest value $={tx(hi)}$', 'A1').step(f'least value $={tx(lo)}$', 'A1')
        G.note('A fraction is greatest when its denominator is smallest. Find the range of the modulus of the denominator first.')


@family('alg.argand', 'Complex numbers and the Argand diagram',
        {'midpoint_polygon': ['AHL1.14', 'AHL1.13', 'AHL1.12', 'SL3.2'], 'roots_of_unity': ['AHL1.14', 'AHL2.12', 'AHL3.10', 'SL2.7'], 'quartic': ['AHL1.14', 'AHL1.12', 'AHL2.12', 'SL2.7']},
        (1,), 'B', {'midpoint_polygon': 4, 'roots_of_unity': 5, 'quartic': 3}, points='ABCDPM')
def argand_family(q, r, route):
    norm = lambda t: (t + 1) % 2 - 1 if (t + 1) % 2 != 0 else sp.Integer(1)
    if route == 'midpoint_polygon':
        N = r.choice([3, 4, 6])
        rho = r.int(1, 3) if N < 6 else r.int(1, 2)
        t = r.choice([sp.Integer(0), sp.Integer(1), R(1, 2), -R(1, 2)] + ([R(1, 3), -R(1, 3), R(2, 3), -R(2, 3)] if N != 6 else []))
        M = sp.Integer(rho)**N
        need(M > 1)
        w = sp.expand(M*(sp.cos(t*pi) + I*sp.sin(t*pi)))
        ws = cart(w)
        q.stem = f'<p>Consider the equation $z^{{{q.g("N", N)}}}={q.g("w", w, ws)}$, where $z\\in\\mathbb{{C}}$.</p>'
        ths = sorted(norm((t + 2*i)/N) for i in range(N))
        sols = [rho*sp.exp(I*pi*a) for a in ths]
        c1 = lambda m, a: ('' if m == 1 and a != 0 else tx(m)) + ('' if a == 0 else rf'\mathrm{{e}}^{{{ei(a)}}}')
        st = r',\;'.join(c1(rho, a) for a in ths)
        A = q.part(rf'<p>Solve the equation, giving your answers in the form $r\mathrm{{e}}^{{{i_}\theta}}$, where $r>{S("0")}$ and $-\pi<\theta\leq\pi$.</p>', 5).ans('set', sols, f'z={st}')
        wp = c1(M, t) if t != 0 else rf'{M}\mathrm{{e}}^{{0{i_}}}'
        A.step(f'writes the right-hand side in polar form: ${wp}$', 'A1', (sp.Abs(w), M)).step('attempt to use De Moivre’s theorem', 'M1').step(f'modulus of each root is ${rho}$', 'A1', (rho**N, M)).step(f'the arguments differ by ${ang(R(2, N))}$', '(M1)').step(f'$z={st}$', 'A1')
        A.note('Polar form first, then the nth root of the modulus, then one argument divided by n. Add 2π/n until you have n roots.')
        P = [(rho*math.cos(float(a)*math.pi), rho*math.sin(float(a)*math.pi)) for a in ths]
        B = q.part('<p>Sketch the positions of the roots on an Argand diagram.</p>', 2).proof()
        B.step('{FIG}').figure = argand(P, None, (0, rho))
        B.step(f'${N}$ points equally spaced on a circle with centre $O$ and radius ${rho}$', 'A1').step('correct orientation, with a scale or the radius shown', 'A1').note('Draw the circle first. Place one root using its argument, then step round by equal angles.')
        ar = sp.simplify(R(N, 2)*rho**2*sp.sin(2*pi/N))
        shape = {3: 'triangle', 4: 'quadrilateral', 6: 'hexagon'}[N]
        C = q.part(f'<p>The roots are the vertices of a {shape}. Find the exact area of this {shape}.</p>', 3).ans('value', ar)
        C.step(f'splits the shape into ${N}$ triangles from the origin, each with angle ${ang(R(2, N))}$', '(M1)').step(rf'${N}\times\frac{{1}}{{2}}\times {rho}^2\sin {ang(R(2, N))}$', '(A1)').step(f'$={tx(ar)}$', 'A1').slip(ar/N, 'That is the area of one triangle.').note('Use ½ab sin C for one triangle with its vertex at the origin, then multiply by the number of triangles.')
        f = sp.nsimplify(sp.cos(pi/N)**N)
        w2 = sp.expand(-w*f)
        cs = sp.cos(pi/N)
        D = q.part(f'<p>The midpoints of the sides of this {shape} represent the roots of the equation $z^{{{q.g("N", N)}}}=v$, where $v\\in\\mathbb{{C}}$.</p><p>Find the modulus of each of these roots.</p>', 2, sub='i').ans('value', rho*cs)
        D.step('attempt to use a right-angled triangle, or the mean of two neighbouring roots', 'M1').step(rf'half the angle between neighbouring roots is ${ang(R(1, N))}$', '').step(rf'modulus $={rho}\cos {ang(R(1, N))}={tx(rho*cs)}$', 'A1').slip(R(rho), 'The midpoints are closer to the origin than the vertices are.').note('The line from O to the midpoint of a side is perpendicular to the side. Use the right-angled triangle with angle π/n.')
        E = q.part('<p>Hence find the value of $v$, giving your answer in the form $a+b' + i_ + '$, where $a,\\,b\\in\\mathbb{R}$.</p>', 4, sub='ii').ans('value', w2, f'v={cart(w2)}')
        E.step(rf'each root is turned through ${ang(R(1, N))}$ from a root of the first equation, so its argument is increased by ${ang(R(1, N))}$', 'M1').step(rf'the argument of $v$ is the argument of ${ws if ws.lstrip("-").isdigit() or "+" not in ws and "-" not in ws[1:] else chr(92)+"left("+ws+chr(92)+"right)"}$ increased by $\pi$', 'A1').step(rf'$|v|=\left({tx(rho*cs)}\right)^{{{N}}}={tx(M*f)}$', 'A1', (sp.expand((rho*cs)**N), M*f)).step(f'$v={cart(w2)}$', 'A1')
        E.slip(-w2, 'Turning by π/n and then raising to the power n adds π to the argument, so the sign changes.').note('Raising to the power n multiplies the turn by n. So a turn of π/n becomes a turn of π, which is a change of sign.')
        a0 = next((a for a in ths if a > 0 and a < 1), None)
        need(a0)
        per = next(k for k in range(1, 60) if (k*a0).is_integer)
        G = q.part(rf'<p>Let $z_{S("1")}$ be the root of $z^{{{q.g("N", N)}}}={q.g("w", w, ws)}$ with the smallest positive argument. Find the smallest positive integer $m$ for which $z_{S("1")}^m$ is a real number, and state whether $z_{S("1")}^m$ is then positive or negative.</p>', 3).ans('value', sp.Integer(per), f'm={per}')
        need(a0 == min(a for a in ths if a > 0))
        G.step(rf'the argument of $z_1^m$ is ${"" if a0.p == 1 else a0.p}\frac{{m\pi}}{{{a0.q}}}$, which must be a multiple of $\pi$', '(M1)').step(f'$m={per}$', 'A1').step(f'the argument is then ${"" if per*a0 == 1 else per*a0}\\pi$, so $z_1^m$ is {"negative" if (per*a0) % 2 else "positive"}', 'A1').note('A complex number is real when its argument is a multiple of π: even multiples are positive, odd multiples are negative.')
    elif route == 'roots_of_unity':
        N = r.choice([5, 7])
        p, s = r.choice([1, 2, 3, -1, -2]), r.int(-3, 3)
        need((p, s) != (1, 0))
        om = r'\omega'
        q.stem = rf'<p>Let $\omega=\cos\frac{{{S("2")}\pi}}{{{q.g("N", N)}}}+{i_}\sin\frac{{{S("2")}\pi}}{{{q.g("N", N)}}}$.</p>'
        op = lambda k: om if k == 1 else f'{om}^{{{k}}}'
        ops = lambda k: om if k == 1 else f'{om}^{{{S(k)}}}'
        full = '1+' + '+'.join(op(k) for k in range(1, N))
        A = q.part(rf'<p>Show that ${S("1")}+' + '+'.join(ops(k) for k in range(1, N)) + f'={S("0")}$.</p>', 3).proof()
        A.step(rf'De Moivre’s theorem: ${om}^{{{N}}}=\cos 2\pi+{i_}\sin 2\pi=1$', 'M1A1').step(rf'geometric series: ${full}=\frac{{{om}^{{{N}}}-1}}{{{om}-1}}$, which is zero because ${om}\neq 1$', 'A1').step(f'${full}=0$', 'AG').note('Two facts are needed: ω raised to the power n is 1, and ω itself is not 1. Then sum a geometric series.')
        E1, E2 = ([1, 4], [2, 3]) if N == 5 else ([1, 2, 4], [3, 5, 6])
        q.stem += rf'<p>Let $\alpha={"+".join(ops(k) for k in E1)}$ and $\beta={"+".join(ops(k) for k in E2)}$.</p>'
        pr = -1 if N == 5 else 2
        B = q.part(rf'<p>Show that $\alpha+\beta={S("-1")}$ and find the value of $\alpha\beta$.</p>', 4).ans('value', sp.Integer(pr), rf'\alpha\beta={pr}')
        B.step(rf'$\alpha+\beta={"+".join(op(k) for k in range(1, N))}=-1$, from part (a)', 'A1').step(rf'attempt to expand $\alpha\beta$', 'M1')
        pw = sorted(a+b for a in E1 for b in E2)
        B.step(rf'$={"+".join((lambda c, k: (str(c) if c > 1 else "") + op(k))(pw.count(k), k) for k in sorted(set(pw)))}$, and uses ${om}^{{{N}}}=1$ to reduce the powers', 'A1')
        red = [k % N for k in pw]
        c0 = red.count(0)
        c1 = red.count(1)
        B.step(rf'$\alpha\beta={"" if c0 == 0 else str(c0) + "+"}{"" if c1 == 1 else c1}\left({"+".join(op(k) for k in range(1, N))}\right)$, so $\alpha\beta={pr}$', 'A1', (c0 - c1, pr))
        B.note(f'After multiplying out, replace every power above {N-1} by subtracting {N} from it. Then use part (a).')
        C = q.part(rf'<p>Hence find a quadratic equation, with integer coefficients, that has roots $\alpha$ and $\beta$.</p>', 1).ans('eqn', x**2 + x + pr, f'x^2+x{signed(pr)}=0').step(f'$x^2+x{signed(pr)}=0$', 'A1').note('Use x² − (sum)x + (product) = 0.')
        C.slip(x**2 - x + pr, 'The coefficient of x is minus the sum of the roots.')
        if N == 5:
            v = (sp.sqrt(5) - 1)/4
            vt = r'\frac{-1+\sqrt{5}}{4}'
            D = q.part(rf'<p>By expressing $\alpha$ in terms of a cosine, find the exact value of $\cos\dfrac{{{S("2")}\pi}}{{{S("5")}}}$.</p>', 5).ans('value', v, vt)
            D.step(rf'${om}^4={om}^{{-1}}$, so $\alpha={om}+{om}^{{-1}}=2\cos\frac{{2\pi}}{{5}}$', 'M1A1').step(r'attempt to solve the quadratic equation: $x=\frac{-1\pm\sqrt{5}}{2}$', 'M1').step(r'$\cos\frac{2\pi}{5}{GT}0$, so $\alpha=\frac{-1+\sqrt{5}}{2}$'.replace('{GT}', GT), 'R1').step(rf'$\cos\frac{{2\pi}}{{5}}={vt}$', 'A1', (sp.N(sp.cos(2*pi/5), 20), sp.N(v, 20))).slip(2*v, 'That is α, which is twice the cosine.')
            D.note('ω⁴ is the conjugate of ω, so their sum is twice the real part. Choose the root with the right sign and say why.')
        else:
            v = sp.sqrt(7)/2
            D = q.part(rf'<p>Hence find the exact value of $\sin\dfrac{{{S("2")}\pi}}{{{S("7")}}}+\sin\dfrac{{{S("4")}\pi}}{{{S("7")}}}+\sin\dfrac{{{S("8")}\pi}}{{{S("7")}}}$.</p>', 5).ans('value', v)
            D.step(r'recognises that the expression is the imaginary part of $\alpha$', 'M1').step(rf'attempt to solve the quadratic equation: $x=\frac{{-1\pm{i_}\sqrt{{7}}}}{{2}}$', 'M1A1').step(r'$\sin\frac{2\pi}{7}{GT}\sin\frac{\pi}{7}=-\sin\frac{8\pi}{7}$ and $\sin\frac{4\pi}{7}{GT}0$, so the imaginary part of $\alpha$ is positive'.replace('{GT}', GT), 'R1').step(r'$\frac{\sqrt{7}}{2}$', 'A1', (sp.N(sp.sin(2*pi/7) + sp.sin(4*pi/7) + sp.sin(8*pi/7), 20), sp.N(v, 20))).slip(-v, 'Two of the three sines are positive and outweigh the negative one.')
            D.note('The sum of sines is the imaginary part of α. Solve the quadratic, then decide which root is α by looking at signs.')
        sm, pd = -p + 2*s, p*p*pr - p*s + s*s
        nq = x**2 - sm*x + pd
        nt = lin([(1, 'x^2'), (-sm, 'x'), (pd, '')]) + '=0'
        l1 = lambda g_: lin([(p, g_), (s, '')])
        need(sm != 0)
        K = q.part(rf'<p>Find a quadratic equation, with integer coefficients, that has roots ${q.g("l1", p*sp.Symbol("alpha") + s, l1(chr(92) + "alpha"))}$ and ${q.g("l2", p*sp.Symbol("beta") + s, l1(chr(92) + "beta"))}$.</p>', 4).ans('eqn', nq, nt)
        K.step(rf'sum of roots: ${cf(sp.Integer(p))}\left(\alpha+\beta\right){signed(2*s) if s else ""}={sm}$', 'M1', (p*(-1) + 2*s, sm)).step(rf'product of roots: ${"" if p*p == 1 else p*p}\alpha\beta{(signed(p*s) if abs(p*s) != 1 else ("+" if p*s > 0 else "-")) + chr(92) + "left(" + chr(92) + "alpha+" + chr(92) + "beta" + chr(92) + "right)" + signed(s*s) if s else ""}$', 'M1').step(f'$={pd}$', 'A1', (p*p*pr - p*s + s*s, pd)).step(f'${nt}$', 'A1')
        K.slip(x**2 + sm*x + pd, 'The coefficient of x is minus the sum of the roots.').note('Find the new sum and the new product from the old ones. You do not need the roots themselves.')
    else:
        a, b, c, d = r.int(-3, 4), r.int(1, 5), r.int(-4, 4), r.int(1, 5)
        need(a != c and b != d and abs(a) + abs(c) > 0)
        s1, p1, s2, p2 = 2*a, a*a+b*b, 2*c, c*c+d*d
        P = sp.expand((z**2 - s1*z + p1)*(z**2 - s2*z + p2))
        h = R(p1 - p2, 2*(a - c))
        need(h.is_integer and max(abs(k) for k in sp.Poly(P, z).all_coeffs()) < 700)
        rad2 = (a - h)**2 + b*b
        Pt = lin([(k, '' if 4-i == 0 else 'z' if 4-i == 1 else f'z^{4-i}') for i, k in enumerate(sp.Poly(P, z).all_coeffs())])
        z1 = a + b*I
        zt = lambda u, v: lin([(u, ''), (v, i_)])
        q.stem = rf'<p>Consider the polynomial $P(z)={q.g("P", P, Pt)}$, where $z\in\mathbb{{C}}$. One of the roots of the equation $P(z)={S("0")}$ is ${q.g("z1", z1, zt(a, b))}$.</p>'
        q1 = lin([(1, 'z^2'), (-s1, 'z'), (p1, '')])
        q2 = lin([(1, 'z^2'), (-s2, 'z'), (p2, '')])
        A = q.part(f'<p>Write down another complex root of the equation, giving a reason for your answer.</p>', 2).ans('value', a - b*I, zt(a, -b)).step(f'${zt(a, -b)}$', 'A1').step('the coefficients of $P$ are real, so complex roots occur in conjugate pairs', 'R1').note('The reason matters: conjugate pairs are only guaranteed when all the coefficients are real.')
        B = q.part(rf'<p>Show that ${q.g("q1", z**2 - s1*z + p1, q1)}$ is a factor of $P(z)$.</p>', 2).proof().step(rf'$\left(z-\left({zt(a, b)}\right)\right)\left(z-\left({zt(a, -b)}\right)\right)$ is a factor', 'M1').step(rf'$=z^2-\left({s1}\right)z+\left({a*a}+{b*b}\right)$' if a else rf'$=z^2+{b*b}$', 'A1', (sp.expand((z-z1)*(z-a+b*I)), z**2 - s1*z + p1)).step(f'$={q1}$', 'AG')
        B.note('Multiply the two factors using the sum and the product of the conjugate roots: 2a and a² + b².')
        C = q.part('<p>Find the other two roots of the equation.</p>', 5).ans('set', [c + d*I, c - d*I], rf'z={tx(c) if c else ""}\pm {"" if d == 1 else d}{i_}')
        C.step('attempt to divide $P(z)$ by this factor, or to compare coefficients', 'M1').step(f'other factor is ${q2}$', 'A1A1', (sp.expand((z**2 - s1*z + p1)*(z**2 - s2*z + p2)), P)).step('attempt to solve their quadratic equation', 'M1').step(rf'$z={tx(c) if c else ""}\pm {"" if d == 1 else d}{i_}$', 'A1')
        C.slip([-c + d*I, -c - d*I] if c else [2*d*I, -2*d*I], 'Check the sign of the real part when you solve the quadratic equation.').note('The first and last coefficients of the second factor are quick to find. Then compare one more coefficient, or divide.')
        pts = [(a, b), (a, -b), (c, -d), (c, d)]
        fg = argand([(float(u), float(v)) for u, v in pts], ['A', 'B', 'C', 'D'], None, True, h=220)
        D = q.part('<p>The four roots are represented by the points $A$, $B$, $C$ and $D$ on an Argand diagram.</p><p>Sketch the quadrilateral that has these points as its vertices.</p>', 2, sub='i').proof()
        D.step('{FIG}').figure = fg
        D.step('four points in the correct positions, symmetrical about the real axis', 'A1').step('joined to form a trapezium with two sides parallel to the imaginary axis', 'A1').note('Conjugate roots are reflections of each other in the real axis, so the diagram is symmetrical.')
        ar = sp.Integer((b+d)*abs(a-c))
        E = q.part('<p>Find the area of this quadrilateral.</p>', 2, sub='ii').ans('value', ar).step(rf'$\frac{{1}}{{2}}\left({2*b}+{2*d}\right)\times {abs(a-c)}$', 'M1').step(f'$={ar}$', 'A1', (R(1, 2)*(2*b+2*d)*abs(a-c), ar)).slip(R(ar, 2), 'The parallel sides have lengths 2b and 2d: from one root to its conjugate.').note('It is a trapezium. The parallel sides join conjugate roots, and the distance between them is the difference of the real parts.')
        G = q.part(rf'<p>Show that the four points lie on a circle with its centre on the real axis, and find the centre and the radius of this circle.</p>', 5).ans('value', h, names=('centre',)).ans('value', sp.sqrt(rad2), names=('radius',))
        mod = lambda u, v: rf'\left({tx(u) if u >= 0 else f"({u})" if False else tx(u)}-h\right)^2+{v*v}'
        G.step('lets the centre be $h$ on the real axis and attempts to equate the squares of two distances', 'M1').step(f'${mod(a, b)}={mod(c, d)}$', 'A1').step(f'$h={h}$', 'A1', ((a-h)**2 + b*b, (c-h)**2 + d*d)).step(f'radius $={tx(sp.sqrt(rad2))}$', 'A1', (rad2, (c-h)**2 + d*d))
        G.step('each point and its conjugate are the same distance from every point on the real axis, so all four points are on this circle', 'R1').note('Symmetry puts the centre on the real axis. Only one unknown is left, so equate the distances to one point of each pair.')


@family('alg.recurrences', 'Sequences defined by a rule',
        {'linear_rule': ['AHL1.15', 'SL1.3', 'SL1.8', 'SL1.7'], 'arithmetic_and_geometric': ['SL1.2', 'SL1.3', 'SL1.8', 'SL2.7'], 'nested_shapes': ['SL1.3', 'SL1.8', 'SL3.2', 'SL1.7']},
        (1,), 'B', {'linear_rule': 4, 'arithmetic_and_geometric': 4, 'nested_shapes': 3}, points='')
def recurrences(q, r, route):
    u = lambda k: f'u_{{{k}}}' if len(str(k)) > 1 else f'u_{k}'
    if route == 'linear_rule':
        a = r.choice([R(1, 2), R(1, 3), R(2, 3), R(1, 4), R(3, 4)])
        L = r.int(2, 9)*r.choice([1, 2])
        b = L*(1 - a)
        k0 = r.choice([-1, 1])*r.int(1, 4)*a.q
        u1 = L + k0
        need(b.is_integer and u1 != 0 and u1 != b)
        up = '+'
        rul = lin([(a, 'u_n'), (b, '')])
        rulq = f'{q.g("a", a)}u_n{signed(b)[0]}{q.g("b", b)}'
        q.stem = rf'<p>A sequence is defined by $u_{S("1")}={q.g("u1", sp.Integer(u1))}$ and $u_{{n+{S("1")}}}={rulq}$ for $n\in\mathbb{{Z}}^+$.</p>'
        us = [sp.Integer(u1)]
        for _ in range(6):
            us.append(a*us[-1] + b)
        A = q.part(rf'<p>Find the value of $u_{S("2")}$ and the value of $u_{S("3")}$.</p>', 2).ans('tuple', (us[1], us[2]), f'u_2={tx(us[1])},\\;u_3={tx(us[2])}', names=('u₂', 'u₃')).step(f'$u_2={tx(us[1])},\\;u_3={tx(us[2])}$', 'A1A1', (a*us[0] + b, us[1]), (a*us[1] + b, us[2])).note('Each term comes from the one before. Keep fractions exact.')
        at = tx(a)
        gen = lambda e: rf'{L}{"+" if k0 > 0 else "-"}{"" if abs(k0) == 1 else abs(k0)}\left({at}\right)^{{{e}}}'
        ge = L + k0*a**(n-1)
        B = q.part(rf'<p>Use mathematical induction to prove that $u_n={q.g("gen", ge, gen("n-1"))}$ for all $n\in\mathbb{{Z}}^+$.</p>', 6).proof()
        B.step(rf'when $n=1$: ${L}{signed(k0)}\left({at}\right)^0={u1}=u_1$, so the statement is true for $n=1$', 'A1', (L + k0, u1)).step(f'assume the statement is true for $n=k$: $u_k={gen("k-1")}$', 'M1').step(rf'$u_{{k+1}}={at}u_k{signed(b)}$', 'M1')
        B.step(rf'$={at}\left({gen("k-1")}\right){signed(b)}$', 'A1').step(rf'$={gen("k")}$', 'A1', (a*(L + k0*a**2) + b, L + k0*a**3), (a*L + b, L)).step(r'the statement is true for $n=1$, and if it is true for $n=k$ then it is true for $n=k+1$; hence it is true for all $n\in\mathbb{Z}^+$', 'R1')
        B.note('Write u with k + 1 from the rule, substitute the assumption, and simplify until you see the formula with k + 1 in place of n.')
        C = q.part(r'<p>Write down $\displaystyle\lim_{n\to\infty}u_n$.</p>', 1).ans('value', sp.Integer(L)).step(f'${L}$', 'A1').note('A power of a number between −1 and 1 tends to 0. Only the constant is left.')
        sm = lambda m: L*m + k0*(1 - a**m)/(1 - a)
        c2 = sp.nsimplify(k0/(1-a))
        st = rf'{L}n{"+" if c2 > 0 else "-"}{"" if abs(c2) == 1 else tx(abs(c2))}\left(1-\left({at}\right)^n\right)'
        D = q.part(r'<p>Find an expression, in terms of $n$, for $\displaystyle\sum_{r=' + S('1') + r'}^{n}u_r$.</p>', 4).ans('expr', sm(n), st)
        D.step('attempt to split the sum into two parts', 'M1').step(rf'sum of the constant terms is ${L}n$', 'A1').step(rf'geometric series: ${"" if k0 == 1 else tx(k0)}\times\frac{{1-\left({at}\right)^n}}{{1-{at}}}$'.replace(r'$\times', '$'), 'A1').step(f'${st}$', 'A1', (sum(us[:4]), sm(4)), (sum(us[:6]), sm(6)))
        D.slip(L + k0*(1 - a**n)/(1 - a), 'The constant is added n times, so it contributes a multiple of n.').note('Sum the constant and the power separately. The power gives a geometric series with n terms.')
        e = r.int(4, 7)
        lim = R(abs(k0))*a**e
        need(lim.q <= 4000)
        E = q.part(rf'<p>Find the least value of $n$ for which $\left|u_n-{q.g("L", L)}\right|<{q.g("lim", lim)}$.</p>', 3).ans('value', sp.Integer(e+2), f'n={e+2}')
        E.step(rf'${"" if abs(k0) == 1 else abs(k0)}\left({at}\right)^{{n-1}}{LT}{tx(lim)}$', 'M1').step(rf'$\left({at}\right)^{{n-1}}{LT}\left({at}\right)^{{{e}}}$, so $n-1{GT}{e}$', 'A1', (abs(k0)*a**e, lim)).step(f'$n={e+2}$', 'A1').slip(sp.Integer(e+1), 'At this value the two sides are equal. The inequality is strict.').note('Write the right-hand side as a power of the same base. The inequality turns round, because the base is less than 1.')
    elif route == 'arithmetic_and_geometric':
        rr = r.choice([2, 3, R(1, 2), R(1, 3), R(3, 2), R(2, 3), R(3, 4), R(1, 4)])
        rr = sp.sympify(rr)
        m = r.int(1, 3)*rr.q
        p = m + 1
        qq = m*(rr+1) + 1
        need(p >= 3 and qq <= 16 and rr < 1)
        d0 = r.choice([-1, -2, -3, -4])
        U = sp.sympify(m*d0)/(rr-1)
        need(U.is_integer and 0 < U <= 120)
        D0 = sp.symbols('d')
        q.stem = rf'<p>The first term of an arithmetic sequence is ${q.g("U", U)}$ and the common difference is $d$, where $d\neq {S("0")}$.</p><p>The first term, the ${q.g("p", p, str(p))}$th term and the ${q.g("q", qq, str(qq))}$th term of the arithmetic sequence are the first three terms of a geometric sequence.</p>'
        q.stem = q.stem.replace('$th', '$' + 'th')
        fix = lambda v: {1: 'st', 2: 'nd', 3: 'rd'}.get(v % 10 if v % 100 not in (11, 12, 13) else 0, 'th')
        q.stem = q.stem.replace(f'¦{p}⟧$th', f'¦{p}⟧${fix(p)}', 1).replace(f'¦{qq}⟧$th', f'¦{qq}⟧${fix(int(qq))}', 1)
        A = q.part(f'<p>Show that $d={q.g("d", sp.Integer(d0))}$.</p>', 5).proof()
        ma, qa = p-1, qq-1
        A.step(rf'terms are ${U}$, ${U}+{ma}d$ and ${U}+{qa}d$', 'A1').step(rf'attempt to use a common ratio: $\left({U}+{ma}d\right)^2={U}\left({U}+{qa}d\right)$', 'M1').step(rf'${U*U}+{2*ma*U}d+{ma*ma}d^2={U*U}+{qa*U}d$', 'A1', (sp.expand((U + ma*D0)**2), U*U + 2*ma*U*D0 + ma*ma*D0**2))
        A.step(rf'${ma*ma}d^2{signed(2*ma*U - qa*U)}d=0$', 'A1', (ma*ma*d0 + 2*ma*U - qa*U, 0)).step(rf'$d\neq 0$, so ${ma*ma}d={qa*U - 2*ma*U}$', 'R1', (ma*ma*d0, qa*U - 2*ma*U)).step(f'$d={d0}$', 'AG').note('Equal ratios give (middle)² = first × third. Expand, cancel, and use d ≠ 0 before you divide by d.')
        B = q.part('<p>Find the common ratio of the geometric sequence.</p>', 2).ans('value', rr).step(rf'$\frac{{{U}+{ma}\left({d0}\right)}}{{{U}}}$', '(M1)').step(f'$={tx(rr)}$', 'A1', (R(U + ma*d0, U), rr)).slip(1/rr, 'Divide a term by the one before it, not the other way round.').note('Divide the second term by the first.')
        SI = sp.nsimplify(U/(1-rr))
        C = q.part('<p>Find the sum to infinity of the geometric sequence, giving a reason why this sum exists.</p>', 3).ans('value', SI).step(rf'the sum exists because $\left|{tx(rr)}\right|{LT}1$', 'R1', lambda: abs(rr) < 1).step(rf'$\frac{{{U}}}{{1-{tx(rr)}}}$', 'M1').step(f'$={tx(SI)}$', 'A1').note('State the condition on r first. Then use u₁/(1 − r).')
        N1 = r.int(4, 12)
        Sn = N1*(2*U + (N1-1)*d0)/sp.Integer(2)
        N2 = 1 - 2*U/sp.Integer(d0) - N1
        need(Sn > 0 and Sn.is_integer and N2.is_integer and N2 > N1 and N2 <= 60)
        E = q.part(rf'<p>The sum of the first $n$ terms of the arithmetic sequence is ${q.g("Sn", Sn)}$. Find the two possible values of $n$.</p>', 4).ans('set', [sp.Integer(N1), N2], f'n={N1},\\;n={N2}')
        E.step(rf'$\frac{{n}}{{2}}\left(2\times {U}+(n-1)\left({d0}\right)\right)={Sn}$', 'M1')
        c2, c1, c0 = -d0, d0 - 2*U, 2*Sn
        g0 = sp.igcd(c2, c1, c0)
        E.step(f'${lin([(sp.Integer(c2)/g0, "n^2"), (c1/g0, "n"), (c0/g0, "")])}=0$', 'A1', (c2*N1**2 + c1*N1 + c0, 0), (c2*N2**2 + c1*N2 + c0, 0)).step('attempt to solve their quadratic equation', 'M1').step(f'$n={N1},\\;n={N2}$', 'A1')
        E.note('Set up the sum formula, multiply by 2 and tidy the quadratic before you factorize.')
        nm = sp.floor(U/sp.Integer(-d0)) + 1
        Smax = nm*(2*U + (nm-1)*d0)/2
        G = q.part('<p>Find the greatest value of the sum of the first $n$ terms of the arithmetic sequence.</p>', 3).ans('value', Smax)
        G.step(rf'attempt to find the last term that is not negative: ${U}{signed(d0)}(n-1)\geq 0$', 'M1').step(f'$n={nm}$', 'A1', lambda: U + (nm-1)*d0 >= 0 > U + nm*d0).step(f'greatest sum $={tx(Smax)}$', 'A1')
        G.slip(Smax - U if False else Smax + d0, 'Check how many terms are positive or zero.').note('The sum grows as long as you add positive terms. Find the last one, then add up to it.')
    else:
        shape = r.choice(['square', 'triangle', 'hexagon'])
        s0 = r.int(2, 9)*2
        if shape == 'square':
            a, b = r.choice([(1, 1), (1, 2), (1, 3), (2, 3), (1, 4)])
        elif shape == 'triangle':
            a, b = r.choice([(1, 1), (1, 2), (1, 3), (1, 4)])
        else:
            a, b = 1, 1
        T = a + b
        f = {'square': R(a*a + b*b, T*T), 'triangle': R(a*a + b*b - a*b, T*T), 'hexagon': R(a*a + b*b + a*b, T*T)}[shape]
        rl = sp.sqrt(f)
        m = {'square': 4, 'triangle': 3, 'hexagon': 6}[shape]
        need(s0 % T == 0 or True)
        A0 = {'square': sp.Integer(s0**2), 'triangle': sp.sqrt(3)*s0**2/4, 'hexagon': 3*sp.sqrt(3)*s0**2/2}[shape]
        need(s0 <= 14)
        reg = '' if shape == 'square' else 'regular ' if shape == 'hexagon' else 'equilateral '
        ratio = 'the midpoints of' if (a, b) == (1, 1) else rf'the points that divide, in order, in the ratio ${q.g("ra", a)}:{q.g("rb", b)}$,'
        V = [(math.cos(2*math.pi*i/m + (math.pi/4 if m == 4 else math.pi/2 if m == 3 else 0)), math.sin(2*math.pi*i/m + (math.pi/4 if m == 4 else math.pi/2 if m == 3 else 0))) for i in range(m)]
        from ..fig import Plane
        pic = Plane(230, 220, False)
        for _ in range(5):
            for i in range(m):
                pic.seg(V[i], V[(i+1) % m])
            V = [((b*V[i][0] + a*V[(i+1) % m][0])/T, (b*V[i][1] + a*V[(i+1) % m][1])/T) for i in range(m)]
        q.figure = pic.svg()
        nm = {'square': 'square', 'triangle': 'triangle', 'hexagon': 'hexagon'}[shape]
        an = {'square': 'A square', 'triangle': 'An equilateral triangle', 'hexagon': 'A regular hexagon'}[shape]
        q.stem = (f'<p>{an} has sides of length ${q.g("s0", s0)}$ cm. A second {nm} is formed by joining {ratio} the sides of the first {nm}. '
                  f'The process is repeated to form an infinite sequence of {nm}s, as shown in the diagram.</p>{{FIG}}<p>Let $l_n$ cm be the side length and $A_n$ cm<sup>{S("2")}</sup> the area of the $n$th {nm}.</p>'.replace(f'<sup>{S("2")}</sup>', '²'))
        l2 = s0*rl
        rlt = tx(rl)
        half = lambda v: tx(R(v*s0, T))
        an_ = {'square': r'\frac{\pi}{2}', 'triangle': r'\frac{\pi}{3}', 'hexagon': r'\frac{2\pi}{3}'}[shape]
        A = q.part(rf'<p>Show that $l_{S("2")}={q.g("l2", l2)}$.</p>', 3).proof()
        p1, p2 = R(a*s0, T), R(b*s0, T)
        cosv = {'square': 0, 'triangle': R(1, 2), 'hexagon': -R(1, 2)}[shape]
        A.step(f'the vertices of the new {nm} divide each side into lengths ${tx(p1)}$ and ${tx(p2)}$', '(A1)', (p1 + p2, s0))
        if shape == 'square':
            A.step(rf'attempt to use Pythagoras’ theorem: $l_2^2=\left({tx(p1)}\right)^2+\left({tx(p2)}\right)^2$', 'M1')
        else:
            A.step(rf'attempt to use the cosine rule: $l_2^2=\left({tx(p1)}\right)^2+\left({tx(p2)}\right)^2-2\left({tx(p1)}\right)\left({tx(p2)}\right)\cos {an_}$', 'M1')
        A.step(f'$l_2^2={tx(l2**2)}$', 'A1', (p1**2 + p2**2 - 2*p1*p2*cosv, l2**2)).step(f'$l_2={tx(l2)}$', 'AG').note('Look at one corner of the outer shape. It is a triangle with two known sides and a known angle.')
        gl = lambda e: rf'{s0}\left({rlt}\right)^{{{e}}}'
        B = q.part('<p>Write down an expression for $l_n$ in terms of $n$.</p>', 2).ans('expr', s0*rl**(n-1), gl('n-1')).step(f'recognises a geometric sequence with common ratio ${rlt}$', '(M1)', (l2/s0, rl)).step(f'$l_n={gl("n-1")}$', 'A1').slip(s0*rl**n, 'The first term has power 0, so the power is n − 1.').note('The same scale factor applies at every step. Use u₁rⁿ⁻¹.')
        TA = sp.nsimplify(A0/(1-f))
        C = q.part(f'<p>Find the sum of the areas of all the {nm}s in the infinite sequence.</p>', 4).ans('value', TA)
        C.step(f'$A_1={tx(A0)}$', 'A1').step(f'areas form a geometric sequence with common ratio ${tx(f)}$', 'A1', (rl**2, f)).step(rf'attempt to use $S_\infty=\frac{{A_1}}{{1-r}}$', 'M1').step(f'$={tx(TA)}\\;(\\text{{cm}}^2)$', 'A1')
        if not (rl - R(1, 1)).is_zero:
            C.slip(sp.simplify(A0/(1-rl)), 'Areas scale with the square of the length ratio.')
        C.note('If lengths are multiplied by r, areas are multiplied by r².')
        TP = sp.radsimp(m*s0/(1-rl))
        need(sp.count_ops(TP) < 14)
        pt = tx(TP)
        D = q.part(f'<p>Find the exact sum of the perimeters of all the {nm}s in the infinite sequence.</p>', 4).ans('value', TP)
        fj = sp.fraction(rlt and rl)
        D.step(rf'first perimeter is ${m*s0}$ and the common ratio is ${rlt}$', 'A1').step(rf'$\frac{{{m*s0}}}{{1-{rlt}}}$', 'M1A1').step(f'$={pt}\\;(\\text{{cm}})$', 'A1', (sp.N(m*s0/(1-rl), 20), sp.N(TP, 20))).slip(sp.radsimp(s0/(1-rl)), 'That is the sum of the side lengths. Each shape has more than one side.').note('Perimeters scale like lengths. Rationalize the denominator to give a tidy exact answer.')
        k = r.int(3, 5)
        lim = f**k
        need(lim.q < 5000)
        E = q.part(f'<p>Find the least value of $n$ for which $A_n$ is less than ${q.g("lim", lim)}$ of $A_{S("1")}$.</p>', 3).ans('value', sp.Integer(k+2), f'n={k+2}').step(rf'$\left({tx(f)}\right)^{{n-1}}{LT}{tx(lim)}$', 'M1').step(rf'$\left({tx(f)}\right)^{{n-1}}{LT}\left({tx(f)}\right)^{{{k}}}$, so $n-1{GT}{k}$', 'A1', (f**k, lim)).step(f'$n={k+2}$', 'A1').slip(sp.Integer(k+1), 'At this value the two are equal. “Less than” is strict.').note('Write the fraction as a power of the common ratio. Because the ratio is less than 1, a larger power gives a smaller number.')
