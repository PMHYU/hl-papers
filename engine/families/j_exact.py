import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from ..fig import Plane
from .g_analysis import T
from .e_geometry import V, co, col
from .i_calculator import vec

R, pi, E = sp.Rational, sp.pi, sp.E
x, y, n, k, a_, p_, q_ = sp.symbols('x y n k a p q')
LT, GT = '&lt;', '&gt;'
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
br = lambda s: rf'\left({s}\right)'
L1 = lambda m, c, v='x': lin([(m, v), (c, '')])
cf = lambda c: '' if c == 1 else '-' if c == -1 else tx(c)
square = lambda v: math.isqrt(v)**2 == v if v >= 0 else False


def whole(P, *syms):
    P = sp.Poly(sp.expand(P), *syms)
    c = P.coeffs()
    P = P*sp.ilcm(*[i.q for i in c])
    P = sp.Poly(P.as_expr()/sp.igcd(*P.coeffs()), *syms)
    return P if P.LC() > 0 else -P


@family('alg.identities', 'Deductive proof with algebra', {'squares': ['SL1.6'], 'fractions': ['SL1.6', 'SL2.10', 'SL2.9'], 'lower_bound': ['SL1.6', 'AHL2.15']}, (1,), 'A', {'squares': 2, 'fractions': 3, 'lower_bound': 4}, points='')
def identities(q, r, route):
    if route == 'squares':
        a, b, c = r.int(2, 7), r.int(-7, 9), r.int(-7, 9)
        need(b > c and b != -c and math.gcd(a, math.gcd(b, c)) == 1)
        m1, m0 = 2*a*(b-c), b*b - c*c
        m = math.gcd(m1, m0)
        need(m >= 4)
        A2 = lambda c: br(L1(a, c, 'n')) + '^2' if c else f'({a}n)^2'
        left = A2(b) + '-' + A2(c)
        ex = lambda c: lin([(a*a, 'n^2'), (2*a*c, 'n'), (c*c, '')])
        right = L1(m1, m0, 'n')
        q.stem = ''
        P = q.part(T('<p>Show that $§=§$.</p>', q.g('left', (a*n+b)**2 - (a*n+c)**2, left), q.g('right', m1*n + m0, right)), 2).proof()
        P.step('attempt to expand both squares', 'M1').step(rf'${br(ex(b)) if b else ex(b)}-{br(ex(c)) if c else ex(c)}$', 'A1', (sp.expand((a*n+b)**2 - (a*n+c)**2), m1*n + m0)).step(f'$={right}$', 'AG').note('Expand each square in its own bracket, so that the minus sign changes every sign in the second one.')
        P = q.part(T(r'<p>Hence prove that $§$ is a multiple of $§$ for all $n\in\mathbb{Z}$.</p>', q.g('left', (a*n+b)**2 - (a*n+c)**2, left), q.g('m', m)), 2).proof()
        P.step(f'${right}={m}{br(L1(m1//m, m0//m, "n"))}$', 'A1').step(f'${L1(m1//m, m0//m, "n")}$ is an integer because $n$ is an integer, so the expression is a multiple of ${m}$', 'R1').note('Take the number out as a factor. Then say that the bracket is an integer, because that is the reason.')
        N = r.nz(-12, 15)
        v = m1*N + m0
        need(v > 0)
        P = q.part(T('<p>Find the value of $n$ for which $§=§$.</p>', q.g('left', (a*n+b)**2 - (a*n+c)**2, left), q.g('v', v)), 2).ans('value', sp.Integer(N), f'n={N}').step(f'${right}={v}$', '(M1)').step(f'$n={N}$', 'A1').note('Use the simple form from part (a). There is no need to expand again.')
    elif route == 'fractions':
        a, b = r.nz(-6, 6), r.nz(-6, 6)
        p, s = r.int(1, 9), r.nz(-9, 9)
        need(a != b and p + s != 0)
        n1, n0 = p + s, p*b + s*a
        need(n0 != 0)
        qd = lambda t: [t, t*(a+b) - n1, t*a*b - n0]
        good = [t for t in (-3, -2, -1, 1, 2, 3) if (d := qd(t)[1]**2 - 4*t*qd(t)[2]) > 0 and square(d)]
        need(good)
        t = r.choice(good)
        Q = qd(t)
        D = Q[1]**2 - 4*Q[0]*Q[2]
        rt = [R(-Q[1] + e*math.isqrt(D), 2*Q[0]) for e in (1, -1)]
        need(all(v not in (-a, -b, 0) and v.q <= 3 for v in rt) and min(rt) < 0 < max(rt) and max(rt) != 1)
        g0 = math.gcd(*Q)*(1 if t > 0 else -1)
        Q = [c//g0 for c in Q]
        quad = lambda v: lin([(Q[0], v + '^2' if v == 'x' else v), (Q[1], v), (Q[2], '')])
        fa, fb = L1(1, a), L1(1, b)
        E_ = p/(x+a) + s/(x+b)
        two = lambda u, w: fr(p, u) + ('+' if s > 0 else '-') + fr(abs(s), w)
        q.stem = ''
        P = q.part(T('<p>Show that $§=§$.</p>', q.g('left', E_, two(fa, fb)), q.g('right', (n1*x+n0)/((x+a)*(x+b)), fr(L1(n1, n0), br(fa)+br(fb)))), 2).proof()
        P.step('attempt to write the fractions with a common denominator', 'M1').step(rf'${fr(cf(p) + br(fb) + ("+" if s > 0 else "-") + cf(abs(s)) + br(fa), br(fa)+br(fb))}$', 'A1').step(f'$={fr(L1(n1, n0), br(fa)+br(fb))}$', 'AG').note('Show the numerator before you simplify it. The answer is printed, so the marks are for the working.')
        P = q.part(T('<p>Hence solve the equation $§=§$.</p>', q.g('left', E_, two(fa, fb)), q.g('t', t)), 4).ans('set', rt, rf'x={tx(rt[0])},\;x={tx(rt[1])}')
        P.step(f'${L1(n1, n0)}={cf(t)}{br(fa)}{br(fb)}$', 'M1').step(f'${quad("x")}=0$', 'A1', *[(Q[0]*v*v + Q[1]*v + Q[2], 0) for v in rt]).step('attempt to solve their quadratic equation', 'M1').step(rf'$x={tx(rt[0])},\;x={tx(rt[1])}$', 'A1').note('Multiply by the common denominator and collect everything on one side.')
        big = max(rt)
        P = q.part(T(r'<p>Hence solve the equation $§=§$, where $u\in\mathbb{R}$.</p>', q.g('eu', p/(sp.exp(sp.Symbol('u'))+a) + s/(sp.exp(sp.Symbol('u'))+b), two(L1(1, a, r'\mathrm{e}^u'), L1(1, b, r'\mathrm{e}^u'))), q.g('t', t)), 2).ans('value', sp.log(big), rf'u=\ln {tx(big)}' if big.q == 1 else rf'u=\ln{br(tx(big))}')
        P.step(rf'recognises that $\mathrm{{e}}^u={tx(big)}$ &nbsp; (since $\mathrm{{e}}^u{GT}0$)', 'M1').step(rf'${P.answers[0].tex}$', 'A1').note('This is the same equation with x replaced by eᵘ. A power of e is never negative, so one solution is lost.')
    else:
        a, b = r.int(1, 12), r.int(2, 27)
        need(a != b and math.gcd(a, b) == 1)
        ax = 'x' if a == 1 else f'{a}x'
        pl, mi = rf'{ax}+\frac{{{b}}}{{x}}', rf'{ax}-\frac{{{b}}}{{x}}'
        G = 2*sp.sqrt(a*b)
        q.stem = ''
        P = q.part(T('<p>Show that $§=§$, for $x\\neq0$.</p>', q.g('left', (a*x+b/x)**2 - (a*x-b/x)**2, br(pl) + '^2-' + br(mi) + '^2'), q.g('c', 4*a*b)), 2).proof()
        sq = lambda e: br(rf'{lin([(a*a, "x^2")])}{e}{2*a*b}+\frac{{{b*b}}}{{x^2}}')
        P.step('attempt to expand both squares', 'M1').step(f'${sq("+")}-{sq("-")}$', 'A1').step(f'$={4*a*b}$', 'AG').note('The middle term of each square has no x, because x and 1/x cancel.')
        P = q.part(T(r'<p>Hence prove that $§\geq§$ for all $x&gt;0$.</p>', q.g('f', a*x + b/x, pl), q.g('G', G)), 3).proof()
        P.step(rf'${br(mi)}^2\geq0$ for all $x{GT}0$', 'R1').step(rf'${br(pl)}^2\geq{4*a*b}$', 'A1').step(rf'${pl}{GT}0$ when $x{GT}0$, so the positive square root can be taken', 'R1').step(rf'${pl}\geq{tx(G)}$', 'AG').note('A square is never negative. Before you take a square root in an inequality, say why the expression is positive.')
        v = sp.sqrt(R(b, a))
        P = q.part(T(r'<p>Find the exact value of $x$, where $x&gt;0$, for which $§=§$.</p>', q.g('f', a*x + b/x, pl), q.g('G', G)), 2).ans('value', v, f'x={tx(v)}').step(f'${mi}=0$', '(M1)').step(f'$x={tx(v)}$', 'A1').slip(R(b, a), 'This is x². Take the square root.').note('The two sides are equal only when the square that you dropped is 0.')


@family('alg.exponents', 'Exponents, logarithms and geometric sequences', {'quadratic_form': ['SL1.7', 'SL2.7', 'SL1.5'], 'letters': ['SL1.7', 'SL1.5'], 'geometric_unknown': ['SL1.3', 'SL1.8', 'SL2.7']}, (1,), 'A', {'quadratic_form': 3, 'letters': 3, 'geometric_unknown': 3}, points='')
def exponents(q, r, route):
    if route == 'quadratic_form':
        b, j = r.choice([2, 3, 4, 5, 6, 7]), r.int(-1, 3)
        u1 = sp.Integer(b)**j
        m = r.int(2, 15)
        need(j != 0 and u1 <= 64 and math.gcd(m, b) == 1 and not (b == 4 and m in (2, 8)))
        A, B, C = sp.Integer(b), b*u1 + m, m*u1
        if j == -1:
            A, B, C = b*A, b*B, b*C
        need(C <= 400 and B <= 200)
        lead = rf'{b}^{{2x+{1 if j > 0 else 2}}}'
        eq = A*sp.Integer(b)**(2*x) - B*sp.Integer(b)**x + C
        q.stem = T('<p>Consider the equation $§=0$.</p>', q.g('eq', eq, rf'{lead}-{B}\left({b}^x\right)+{C}'))
        quad = lin([(A, 'y^2'), (-B, 'y'), (C, '')])
        P = q.part(T('<p>Given that $y=§^x$, show that the equation can be written as $§=0$.</p>', q.g('b', b), q.g('quad', A*y**2 - B*y + C, quad)), 2).proof()
        P.step('attempt to use a law of exponents', 'M1').step(rf'${lead}={A}\times\left({b}^x\right)^2$', 'A1').step(f'${quad}=0$', 'AG').note('Split the first power: add the exponents for a product, multiply them for a power of a power.')
        y2 = R(m, b)
        sec = rf'-1+\log_{{{b}}} {m}'
        P = q.part(T(r'<p>Hence solve the original equation. Give each solution as an integer or in the form $p+\log_{§} q$, where $p,\,q\in\mathbb{Z}$.</p>', q.g('b', b)), 5).ans('set', [sp.Integer(j), sp.log(m)/sp.log(b) - 1], rf'x={j},\;x={sec}')
        P.step('attempt to solve the quadratic equation in $y$', 'M1').step(rf'$y={tx(u1)},\;y={tx(y2)}$', 'A1A1', (A*u1**2 - B*u1 + C, 0), (A*y2**2 - B*y2 + C, 0)).step(rf'${b}^x={tx(u1)}$ gives $x={j}$', 'A1').step(rf'${b}^x={tx(y2)}$ gives $x=\log_{{{b}}}{m}-\log_{{{b}}}{b}$, so $x={j},\;x={sec}$', 'A1').note('Factorise in y first. Then change each value back to x: one is a power of the base, and the other needs a logarithm.')
    elif route == 'letters':
        P1, Q1 = r.choice([(2, 3), (2, 5), (3, 5), (2, 7), (3, 7), (5, 7), (3, 11), (2, 11)])
        i, j = r.int(1, 4), r.int(1, 3)
        N = P1**i*Q1**j
        need(i + j > 2 and N <= 400)
        q.stem = T(r'<p>It is given that $\log_a §=p$ and $\log_a §=q$, where $a&gt;1$.</p>', q.g('P', P1), q.g('Q', Q1))
        e1 = i*p_ + j*q_
        t1 = lin([(i, 'p'), (j, 'q')])
        P = q.part(T(r'<p>Express $\log_a §$ in terms of $p$ and $q$.</p>', q.g('N', N)), 2).ans('expr', e1, t1)
        ff = rf'{P1 if i == 1 else f"{P1}^{i}"}\times {Q1 if j == 1 else f"{Q1}^{j}"}'
        P.step(rf'${N}={ff}$', '(M1)').step(f'${t1}$', 'A1').slip(p_**i*q_**j, 'The logarithm of a product is a sum, and powers come to the front.').note('Write the number as a product of prime powers. Then use the laws of logarithms.')
        s, w = r.int(1, 3), r.int(1, 4)
        rt = r.choice([2, 3])
        top, bot = (P1, Q1) if r.random() < .5 else (Q1, P1)
        lt, lb = (p_, q_) if top == P1 else (q_, p_)
        e2 = R(1, rt) * lt + R(s, rt) - w*lb
        at = 'a' if s == 1 else f'a^{s}'
        body = fr((rf'\sqrt{{{top}{at}}}' if rt == 2 else rf'\sqrt[3]{{{top}{at}}}'), bot**w)
        sy = (top*a_**s)**R(1, rt)/bot**w
        need(bot**w <= 343)
        t2 = lin([(R(1, rt), str(lt)), (R(s, rt), ''), (-w, str(lb))])
        P = q.part(T(r'<p>Express $\log_a§$ in terms of $p$ and $q$.</p>', q.g('M', sy, br(body))), 3).ans('expr', e2, t2)
        P.step(rf'$\frac{{1}}{{{rt}}}\left(\log_a {top}+\log_a {at}\right)-\log_a {bot**w}$', 'M1').step(rf'$\log_a {at}={s}$', '(A1)').step(f'${t2}$', 'A1').note('A root is a fractional power, and it applies to everything under it. Remember that log to base a of a is 1.')
        h, base, ot, lbase, lot = r.choice([(r.int(1, 4), P1, Q1, p_, q_), (r.int(1, 4), Q1, P1, q_, p_)])
        ah = 'a' if h == 1 else f'a^{h}'
        e3 = (h + lot)/lbase
        t3 = fr(lin([(h, ''), (1, str(lot))]), str(lbase))
        P = q.part(T(r'<p>Express $\log_{§}\left(§\right)$ in terms of $p$ and $q$.</p>', q.g('B', base), q.g('K', ot*a_**h, f'{ot}{ah}')), 3).ans('expr', e3, t3)
        P.step(rf'$\frac{{\log_a \left({ot}{ah}\right)}}{{\log_a {base}}}$', 'M1').step(rf'$\log_a \left({ot}{ah}\right)={lin([(h, ""), (1, str(lot))])}$', '(A1)').step(f'${t3}$', 'A1').slip(h + lot - lbase, 'A change of base is a division of two logarithms, not a subtraction.').note('Change to base a: the logarithm of the number divided by the logarithm of the old base.')
    else:
        k0 = r.int(1, 12)
        u, w = r.choice([(1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2), (3, 4), (4, 3), (5, 4), (1, 4)])
        c = r.int(1, 5)
        t = [c*w*w, c*u*w, c*u*u]
        al = [r.int(1, 3) for _ in range(3)]
        be = [t[i] - al[i]*k0 for i in range(3)]
        need(max(map(abs, be)) <= 15 and be.count(0) <= 1 and max(t) <= 60)
        P2 = sp.expand((al[1]*k+be[1])**2 - (al[0]*k+be[0])*(al[2]*k+be[2]))
        need(sp.degree(P2, k) == 2)
        W = whole(P2, k)
        co_ = [int(i) for i in W.all_coeffs()]
        need(co_[1] != 0 and max(map(abs, co_)) <= 150)
        other = R(-co_[1], co_[0]) - k0
        need(other != k0 and not all(al[i]*other + be[i] > 0 for i in range(3)))
        term = lambda i: L1(al[i], be[i], 'k')
        q.stem = T('<p>The first three terms of a geometric sequence are $§$, $§$ and $§$, where $k\\in\\mathbb{R}$. All three terms are positive.</p>', *[q.g(f't{i+1}', al[i]*k + be[i], term(i)) for i in range(3)])
        quad = lin([(co_[0], 'k^2'), (co_[1], 'k'), (co_[2], '')])
        P = q.part(T('<p>Show that $§=0$.</p>', q.g('quad', W.as_expr(), quad)), 3).proof()
        bt = lambda i: br(term(i)) if al[i] != 0 and be[i] else term(i)
        ex = [sp.Poly(sp.expand((al[1]*k+be[1])**2), k).all_coeffs(), sp.Poly(sp.expand((al[0]*k+be[0])*(al[2]*k+be[2])), k).all_coeffs()]
        ql = lambda c: lin(list(zip(c, ('k^2', 'k', ''))))
        P.step(f'attempt to use a common ratio: ${fr(term(1), term(0))}={fr(term(2), term(1))}$', 'M1').step(f'${br(term(1))}^2={bt(0)}{bt(2) if bt(2).startswith(chr(92)) else br(term(2))}$', 'A1').step(f'${ql(ex[0])}={ql(ex[1])}$', 'A1').step(f'${quad}=0$', 'AG').note('In a geometric sequence, each term divided by the one before it gives the same number. Multiply out and show the expansion.')
        P = q.part('<p>Hence find the value of $k$.</p>', 2).ans('value', sp.Integer(k0), f'k={k0}').step(rf'$k={k0}$ or $k={tx(other)}$', '(M1)', (W.as_expr().subs(k, k0), 0), (W.as_expr().subs(k, other), 0)).step(f'$k={k0}$ &nbsp; (the other value gives a term that is not positive)', 'A1').slip(other, 'With this value at least one of the terms is not positive.').note('Solve the quadratic, then put both values into the three terms. The question says that all of them are positive.')
        rr = R(u, w)
        if rr < 1:
            s = R(t[0])/(1 - rr)
            P = q.part('<p>Find the sum to infinity of the sequence.</p>', 3).ans('value', s).step(f'first term ${t[0]}$ and common ratio ${tx(rr)}$', 'A1').step(rf'$S_\infty={fr(t[0], f"1-{tx(rr)}")}$', '(M1)').step(f'$={tx(s)}$', 'A1').note('Put k into the first two terms to find the first term and the ratio. The sum exists because the ratio is between −1 and 1.')
        else:
            N = r.int(4, 6)
            s = t[0]*(rr**N - 1)/(rr - 1)
            need(s.q == 1 and s < 4000)
            P = q.part(T('<p>Find the sum of the first $§$ terms of the sequence.</p>', q.g('N', N)), 3).ans('value', s, tx(s)).step(f'first term ${t[0]}$ and common ratio ${tx(rr)}$', 'A1').step(rf'$S_{{{N}}}={fr(f"{t[0]}{br(br(tx(rr)) + f"^{N}-1" if rr.q > 1 else f"{rr}^{N}-1")}", f"{tx(rr)}-1")}$', '(M1)').step(f'$={tx(s)}$', 'A1').note('Put k into the first two terms to find the first term and the ratio. With so few terms you can also list and add them.')


@family('calc.second_derivative', 'First and second derivatives and going back', {'inflexion': ['SL5.7', 'SL5.8', 'SL5.3'], 'powers': ['SL5.3', 'SL5.10', 'SL1.7'], 'recover': ['SL5.10', 'SL5.7', 'SL5.8']}, (1,), 'A', {'inflexion': 2, 'powers': 2, 'recover': 3}, points='P')
def second_derivative(q, r, route):
    if route == 'inflexion':
        p, s = sorted([r.int(-6, 6), r.int(-6, 6)])
        a = r.choice([1, 1, 2, -1])
        c, d = r.int(-9, 9), r.int(-9, 9)
        need(s > p and p + s != 0)
        f = sp.expand(a*(x**4 - 2*(p+s)*x**3 + 6*p*s*x**2) + c*x + d)
        f1, f2 = sp.diff(f, x), sp.expand(sp.diff(f, x, 2))
        need(max(abs(i) for i in sp.Poly(f, x).coeffs()) < 200)
        q.stem = T('<p>The function $f$ is defined by $f(x)=§$, for $x\\in\\mathbb{R}$.</p>', q.g('f', f))
        P = q.part("<p>Find $f''(x)$.</p>", 3).ans('expr', f2).step('attempt to differentiate', '(M1)').step(f"$f'(x)={tx(f1)}$", 'A1').step(f"$f''(x)={tx(f2)}$", 'A1').slip(f1, 'This is the first derivative. Differentiate once more.').note('Differentiate twice. Bring each power down and reduce it by 1.')
        P = q.part('<p>Hence find the $x$-coordinates of the points of inflexion on the graph of $f$.</p>', 3).ans('set', [sp.Integer(p), sp.Integer(s)], rf'x={p},\;x={s}')
        P.step("attempt to solve $f''(x)=0$", 'M1').step(rf"$x={p},\;x={s}$", 'A1', (f2.subs(x, p), 0), (f2.subs(x, s), 0)).step("$f''$ is a quadratic with two different zeros, so it changes sign at each one", 'R1').note('Solve f″(x) = 0. Then say that f″ changes sign, because without a change of sign there is no point of inflexion.')
        if a > 0:
            P = q.part('<p>Write down the interval on which the graph of $f$ is concave-down.</p>', 1).ans('interval', (p, s), f'{p}{LT}x{LT}{s}').step(f'${p}{LT}x{LT}{s}$', 'A1').note('Concave-down means that f″(x) is negative.')
        else:
            P = q.part('<p>Write down the interval on which the graph of $f$ is concave-up.</p>', 1).ans('interval', (p, s), f'{p}{LT}x{LT}{s}').step(f'${p}{LT}x{LT}{s}$', 'A1').note('Concave-up means that f″(x) is positive.')
    elif route == 'powers':
        i, j = r.choice([(1, 0), (2, 0), (2, 1), (3, 1), (3, 0)])
        a, b = r.nz(-6, 9), r.nz(-9, 9)
        d, dt = r.choice([(R(1, 2), r'\sqrt{x}'), (R(3, 2), r'x\sqrt{x}')])
        need(a > 0 and a + b != 0)
        e1, e2 = i - d, j - d
        X = lambda e: 'x' if e == 1 else f'x^{{{tx(e)}}}'
        two = lambda c1, e1, c2, e2: lin([(c1, X(e1)), (c2, X(e2))])
        nt = lin([(a, 'x' if i == 1 else f'x^{i}'), (b, 'x' if j == 1 else '')])
        f = (a*x**i + b*x**j)/(sp.sqrt(x) if d == R(1, 2) else x*sp.sqrt(x))
        q.stem = T('<p>Let $f(x)=§$, for $x&gt;0$.</p>', q.g('f', f, fr(nt, dt)))
        P = q.part('<p>Express $f(x)$ in the form $ax^p+bx^q$, where $a,\\,b,\\,p,\\,q\\in\\mathbb{Q}$.</p>', 2).ans('expr', a*x**e1 + b*x**e2, two(a, e1, b, e2)).step(f'attempt to divide each term by $x^{{{tx(d)}}}$', '(M1)').step(f'${two(a, e1, b, e2)}$', 'A1').note('Write the root as a power, then subtract the exponents for each term.')
        g1 = a*e1*x**(e1-1) + b*e2*x**(e2-1)
        P = q.part("<p>Hence find $f'(x)$.</p>", 2).ans('expr', g1, two(a*e1, e1-1, b*e2, e2-1)).step(f'${two(a*e1, e1-1, b*e2, e2-1)}$', 'A1A1').step('<i>Award <b>A1</b> for each correct term.</i>').note('Multiply by the exponent, then reduce the exponent by 1. Be careful with negative exponents: −1/2 becomes −3/2.')
        X0 = r.choice([1, 4, 4, 9])
        v = g1.subs(x, X0)
        need(v.is_Rational and v.q <= 60)
        P = q.part(T('<p>Find the gradient of the graph of $f$ at the point where $x=§$.</p>', q.g('X', X0)), 2).ans('value', v).step(f"attempt to find $f'({X0})$", '(M1)').step(f'${tx(v)}$', 'A1').slip((a*x**e1 + b*x**e2).subs(x, X0), 'This is the value of f, not its gradient.').note('Find the root first, then the power: x to the power 3/2 is the square root of x, cubed.')
        F = a*x**(e1+1)/(e1+1) + b*x**(e2+1)/(e2+1)
        Ft = two(a/(e1+1), e1+1, b/(e2+1), e2+1)
        P = q.part(r'<p>Find $\displaystyle\int f(x)\,\mathrm{d}x$.</p>', 2).ans('antideriv', F, Ft + '+c').step(f'${Ft}+c$', 'A1A1').step('<i>Award at most <b>A1A0</b> if the constant is missing.</i>').note('Add 1 to each exponent and divide by the new exponent. Dividing by a fraction is multiplying by its reciprocal.')
    else:
        kind = r.choice(['poly', 'exp', 'cos'])
        qy = r.nz(-9, 9)
        if kind == 'poly':
            a, b, p = 6*r.nz(-3, 3), 2*r.nz(-7, 7), r.nz(-3, 3)
            f2 = a*x + b
            t2, i1 = L1(a, b), lin([(a//2, 'x^2'), (b, 'x')])
        else:
            w, p = r.choice([1, 2, 3]), 0
            A, B = r.nz(-3, 3)*w*w, 2*r.int(-5, 5)
            wx = 'x' if w == 1 else f'{w}x'
            g = sp.exp(w*x) if kind == 'exp' else sp.cos(w*x)
            f2 = A*g + B
            gt = rf'\mathrm{{e}}^{{{wx}}}' if kind == 'exp' else rf'\cos {wx}'
            it = gt if kind == 'exp' else rf'\sin {wx}'
            t2 = lin([(A, gt), (B, '')])
            i1 = lin([(R(A, w), it), (B, 'x')])
        s = f2.subs(x, p)
        need(s != 0)
        G1 = sp.integrate(f2, x)
        c = -G1.subs(x, p)
        f1 = G1 + c
        G0 = sp.integrate(f1, x)
        d = qy - G0.subs(x, p)
        f = sp.expand(G0 + d)
        if kind == 'poly':
            tf0 = lin([(R(a, 6), 'x^3'), (R(b, 2), 'x^2'), (c, 'x')])
        else:
            tf0 = lin([(R(A, w*w), gt) if kind == 'exp' else (-R(A, w*w), gt), (R(B, 2), 'x^2'), (c, 'x')])
        cs = '' if c == 0 else signed(c)
        q.stem = T("<p>A function $f$ has second derivative $f''(x)=§$, for $x\\in\\mathbb{R}$. The graph of $f$ has a stationary point at $P§$.</p>", q.g('f2', f2, t2), q.g('P', (p, qy), co((p, qy))))
        P = q.part('<p>Determine whether $P$ is a local maximum point or a local minimum point.</p>', 2).proof()
        word = 'minimum' if s > 0 else 'maximum'
        P.step(f"$f''({p})={tx(s)}$", 'M1').step(f"$f''({p}){GT if s > 0 else LT}0$, so $P$ is a local {word} point", 'R1').note('Use the second derivative test: positive means a local minimum, negative means a local maximum.')
        P = q.part('<p>Find $f(x)$.</p>', 6).ans('expr', f, tf0 + (signed(d) if d else ''))
        P.step("attempt to integrate $f''(x)$", 'M1').step(f"$f'(x)={i1}+c$", 'A1').step(f"attempt to use $f'({p})=0$", 'M1').step(f"$c={c}$, so $f'(x)={i1}{cs}$", 'A1', (f1.subs(x, p), 0)).step(f'$f(x)={tf0}+d$', 'A1').step(f'$d={d}$, so $f(x)={tf0 + (signed(d) if d else "")}$', 'A1', (f.subs(x, p), qy), (sp.diff(f, x, 2), f2)).note('Integrate once and find the first constant from the gradient, which is 0 at P. Then integrate again and use the coordinates of P.')


@family('stat.chance_exact', 'Exact probability', {'counters': ['SL4.5', 'SL4.6', 'SL2.7'], 'two_dice': ['SL4.5', 'SL4.6', 'SL4.11'], 'unknown_share': ['SL4.11', 'SL4.6']}, (1,), 'A', {'counters': 3, 'two_dice': 2, 'unknown_share': 3}, points='')
def chance_exact(q, r, route):
    if route == 'counters':
        w, m = r.int(2, 9), r.int(3, 14)
        c1, c2 = r.sample(['red', 'blue', 'green', 'white', 'black', 'yellow'], 2)
        box, thing, take = r.choice([('bag', 'counters', 'taken'), ('box', 'pens', 'taken'), ('jar', 'sweets', 'taken'), ('bag', 'marbles', 'taken'), ('drawer', 'socks', 'taken')])
        p = R(m*(m-1), (m+w)*(m+w-1))
        Q = whole(n*(n-1)*p.q - p.p*(n+w)*(n+w-1), n)
        c = [int(i) for i in Q.all_coeffs()]
        need(max(map(abs, c)) <= 140 and p.q <= 60)
        other = R(-c[1], c[0]) - m
        q.stem = T('<p>A § contains $§$ § § and $n$ § §. Two of the § are taken from the § at random, without replacement. The probability that both are § is $§$.</p>', box, q.g('w', w), c1, thing, c2, thing, thing, box, c2, q.g('p', p))
        quad = lin([(c[0], 'n^2'), (c[1], 'n'), (c[2], '')])
        P = q.part(T('<p>Show that $§=0$.</p>', q.g('quad', Q.as_expr(), quad)), 3).proof()
        P.step(rf'$\frac{{n}}{{n+{w}}}\times\frac{{n-1}}{{n+{w-1}}}={tx(p)}$', 'M1A1').step(f'${p.q}{br("n^2-n")}={"" if p.p == 1 else p.p}{br(lin([(1, "n^2"), (2*w-1, "n"), (w*(w-1), "")]))}$', 'A1').step(f'${quad}=0$', 'AG').note(f'After the first one is taken, there is one fewer in total and one fewer of that colour. Multiply the two probabilities, then cross-multiply.')
        P = q.part('<p>Hence find the value of $n$.</p>', 2).ans('value', sp.Integer(m), f'n={m}').step('attempt to factorise or to use the quadratic formula', '(M1)').step(rf'$n={m}$ &nbsp; (reject $n={tx(other)}$)', 'A1', (Q.as_expr().subs(n, m), 0), (Q.as_expr().subs(n, other), 0)).note('n is a number of objects, so it must be a positive integer.')
        v = R(m-1, m-1+2*w)
        tot = (m+w)*(m+w-1)
        P = q.part(T('<p>Given that at least one of the two § is §, find the probability that both are §.</p>', thing, c2, c2), 3).ans('value', v)
        no = R(w*(w-1), tot)
        P.step(rf'P(at least one {c2}) $=1-\frac{{{w}}}{{{m+w}}}\times\frac{{{w-1}}}{{{m+w-1}}}={tx(1-no)}$', '(A1)', (1-no, 1 - R(w, m+w)*R(w-1, m+w-1))).step(rf'attempt to use the conditional probability formula: ${fr(tx(p), tx(1-no))}$', 'M1').step(f'$={tx(v)}$', 'A1').slip(p, 'This is the probability without the condition. Divide by the probability of at least one.').note('“Given that” means divide by the probability of the condition. Find “at least one” from 1 minus “none”.')
    elif route == 'two_dice':
        s = r.choice([4, 5, 6, 6, 8])
        kit = f'fair {dict([(4, "four"), (6, "six"), (8, "eight")]).get(s)}-sided dice, each with faces' if s != 5 else 'fair spinners, each with equal sectors'
        kind = r.choice(['sum', 'product', 'difference', 'larger'])
        fn = {'sum': lambda a, b: a+b, 'product': lambda a, b: a*b, 'difference': lambda a, b: abs(a-b), 'larger': max}[kind]
        what = {'sum': 'the sum of the two numbers', 'product': 'the product of the two numbers', 'difference': 'the positive difference between the two numbers, or zero if they are equal',
                'larger': 'the larger of the two numbers, or either number if they are equal'}[kind]
        al = [(i, j) for i in range(1, s+1) for j in range(1, s+1)]
        sc = [fn(*c) for c in al]
        v1, v2 = r.choice(sorted(set(sc))), r.choice(sorted(set(sc)))
        d = r.int(1, s)
        T_ = s*s
        A = [c for c in al if fn(*c) == v1]
        B = [c for c in al if fn(*c) >= v2]
        D = [c for c in B if c[0] == c[1]]
        F1 = [c for c in al if c[0] == d]
        AF = [c for c in A if c[0] == d]
        need(2 <= len(A) <= 14 and 5 <= len(B) <= T_*.7 and D and len(D) < len(B) and v1 > 0 and AF and v2 > 1)
        q.stem = T('<p>Two § numbered from $§$ to $§$, are § once. One is red and the other is blue. The score is §.</p>', kit, q.g('one', 1), q.g('s', s), 'rolled' if s != 5 else 'spun', what)
        P = q.part(T('<p>Find the probability that the score is $§$.</p>', q.g('v1', v1)), 2).ans('value', R(len(A), T_))
        fin = lambda P, u, w: P.step(rf'${fr(u, w)}' + (f'={tx(R(u, w))}' if R(u, w).q != w else '') + '$', 'A1')
        P.step(f'${len(A)}$ of the ${T_}$ equally likely outcomes give a score of ${v1}$', '(M1)')
        fin(P, len(A), T_).note('Draw a table with one number across and the other down. Every cell is equally likely, so count cells.')
        P = q.part(T('<p>Find the probability that the score is at least $§$.</p>', q.g('v2', v2)), 2).ans('value', R(len(B), T_)).step(f'${len(B)}$ of the ${T_}$ outcomes give a score of at least ${v2}$', '(M1)')
        fin(P, len(B), T_).note('“At least” includes the number itself. Count the cells in your table.')
        P = q.part(T('<p>Given that the score is at least $§$, find the probability that the two numbers are equal.</p>', q.g('v2', v2)), 2).ans('value', R(len(D), len(B))).step(f'${len(D)}$ of these ${len(B)}$ outcomes {"has" if len(D) == 1 else "have"} two equal numbers', '(M1)')
        fin(P, len(D), len(B)).slip(R(len(D), T_), 'The condition reduces the number of possible outcomes. Divide by the number with a score at least that large.').note('The condition makes the list of outcomes shorter. Count only inside that list.')
        ind = len(AF)*T_ == len(A)*len(F1)
        P = q.part(T('<p>Determine whether the events “the red § shows $§$” and “the score is $§$” are independent.</p>', 'die' if s != 5 else 'spinner', q.g('d', d), q.g('v1', v1)), 2).proof()
        P.step(rf'P(both events) $=\frac{{{len(AF)}}}{{{T_}}}$ and $\frac{{1}}{{{s}}}\times\frac{{{len(A)}}}{{{T_}}}={tx(R(len(A), T_*s))}$', 'M1').step(f'these are {"equal" if ind else "not equal"}, so the events are {"" if ind else "not "}independent', 'R1').alt('Using conditional probability').step(rf'P(score is ${v1}$, given that the red one shows ${d}$) $=\frac{{{len(AF)}}}{{{s}}}$ and P(score is ${v1}$) $={tx(R(len(A), T_))}$', 'M1').step(f'these are {"equal" if ind else "not equal"}, so the events are {"" if ind else "not "}independent', 'R1').note('Compare P(A and B) with P(A) × P(B). Write both numbers before you conclude.')
    else:
        who, m1, m2, bad, badn, days, one = r.choice([
            ('Each day, Mia travels to school either by bus or by bicycle', 'by bus', 'by bicycle', 'she is late', 'late', 'days', 'on exactly one of these days'),
            ('Each evening, Omar cooks either pasta or rice', 'pasta', 'rice', 'he burns the food', 'burnt', 'evenings', 'on exactly one of these evenings'),
            ('Each morning, Lena runs either in the park or by the river', 'in the park', 'by the river', 'she meets a friend', 'meets', 'mornings', 'on exactly one of these mornings'),
            ('Each weekend, a football team plays either at home or away', 'at home', 'away', 'the team wins', 'wins', 'weekends', 'on exactly one of these weekends')])
        verb = {'by bus': ('travels by bus', 'travels by bicycle', 'Mia'), 'pasta': ('cooks pasta', 'cooks rice', 'Omar'), 'in the park': ('runs in the park', 'runs by the river', 'Lena'), 'at home': ('plays at home', 'plays away', 'the team')}[m1]
        d = r.choice([5, 10, 10, 8, 4])
        a, b = R(r.int(1, d-1), d), R(r.int(1, d-1), d)
        p = R(r.int(1, 9), r.choice([10, 5, 4, 3, 8]))
        need(a != b and 0 < p < 1 and p != R(1, 2) and a + b != 1)
        if m1 == 'at home':
            need(a > b and R(1, 4) <= p <= R(3, 4))
        if m1 in ('by bus', 'pasta'):
            need(max(a, b) <= R(1, 2))
        c = p*a + (1-p)*b
        need(c.q <= 50 and c not in (a, b))
        it = bad.replace('the team', 'it')
        q.stem = T('<p>§. When § §, the probability that § is $§$. When § §, the probability that § is $§$. The probability that § on a randomly chosen § is $§$.</p>', who, verb[2] if verb[2] != 'the team' else 'it', verb[0], it, q.g('a', a), 'she' if verb[2] in ('Mia', 'Lena') else 'he' if verb[2] == 'Omar' else 'it', verb[1], it, q.g('b', b), it, days[:-1], q.g('c', c))
        sub = verb[2]
        event = 'the team wins' if sub == 'the team' else sub + ' ' + bad.split(' ', 1)[1]
        P = q.part(T('<p>Find the probability that § § on a randomly chosen §.</p>', sub, verb[0], days[:-1]), 3).ans('value', p)
        P.step(f'let the probability be $p$: ${cf(a)}p+{tx(b)}(1-p)={tx(c)}$', 'M1A1', (a*p + b*(1-p), c)).step(f'$p={tx(p)}$', 'A1').note('Draw a tree diagram with p and 1 − p on the first branches. Add the two paths that end in the event.')
        v = p*a/c
        P = q.part(T('<p>Given that §, find the probability that § §.</p>', event, {'Mia': 'she', 'Lena': 'she', 'Omar': 'he'}.get(sub, 'it'), verb[0]), 2).ans('value', v)
        P.step(rf'${fr(tx(p) + chr(92) + "times " + tx(a), tx(c))}$', '(M1)').step(f'$={tx(v)}$', 'A1').slip(p*a, 'This is the probability of both. Divide by the probability of the condition.').note('Take the one path that you want and divide it by the total probability of the event.')
        e = 2*c*(1-c)
        P = q.part(T('<p>Two § are chosen at random. Assuming that the § are independent, find the probability that § §.</p>', days, days, event, one), 2).ans('value', e)
        P.step(rf'$2\times{tx(c)}\times{tx(1-c)}$', '(M1)').step(f'$={tx(e)}$', 'A1').slip(e/2, 'It can happen on the first or on the second. Multiply by 2.').note('Exactly one of two can happen in two orders, so there are two equal products to add.')


@family('trig.triangles_exact', 'Triangles and sectors in exact form', {'cosine_rule': ['SL3.2', 'SL3.5', 'SL3.6'], 'sector': ['SL3.4', 'SL3.2', 'SL3.5'], 'elevation': ['SL3.3', 'SL3.5']}, (1,), 'A', {'cosine_rule': 3, 'sector': 3, 'elevation': 3}, points='ABCOTF')
def triangles_exact(q, r, route):
    if route == 'cosine_rule':
        b, c = r.int(2, 9), r.int(2, 9)
        need(b != c)
        if r.random() < .4:
            A = r.choice([60, 120, 60, 120, 45, 135, 30, 150])
            cA, sA = sp.cos(A*pi/180), sp.sin(A*pi/180)
            if A not in (60, 120):
                b = b*sp.sqrt(2 if A in (45, 135) else 3)
            say = T(r'$\hat{A}=§^\circ$', q.g('A', A))
            ct = rf'\cos{A}^\circ'
        else:
            h = r.choice([3, 4, 5, 6, 7, 8, 9])
            cA = R(r.nz(1-h, h-1), h)
            need(cA.q == h)
            sA = sp.sqrt(1 - cA**2)
            say = T(r'$\cos\hat{A}=§$', q.g('cA', cA))
            ct = br(tx(cA))
            A = None
        b = sp.sympify(b)
        a2 = sp.expand(b**2 + c**2 - 2*b*c*cA)
        need(a2.is_Integer and a2 > 1 and a2 not in (b**2, c**2))
        a = sp.sqrt(a2)
        q.stem = T(r'<p>In triangle $ABC$, $AB=§$ cm, $AC=§$ cm and §.</p>', q.g('c', c), q.g('b', b), say)
        b2 = rf'\left({tx(b)}\right)^2' if not b.is_Integer else f'{b}^2'
        P = q.part('<p>Find the exact length of $[BC]$.</p>', 3).ans('value', a)
        P.step('attempt to use the cosine rule', 'M1').step(rf'$BC^2={b2}+{c}^2-2\times {tx(b)}\times {c}\times {ct}$', 'A1', (a2, b**2 + c**2 - 2*b*c*cA)).step(f'$BC={tx(a)}$ (cm)', 'A1').slip(sp.sqrt(b**2 + c**2 + 2*b*c*cA), 'Check the sign. The cosine of an obtuse angle is negative, so the last term changes sign.').note('You know two sides and the angle between them, so use the cosine rule. Take the square root at the end.')
        ar = sp.sqrtdenest(sp.simplify(b*c*sA/2))
        if A is None:
            P = q.part('<p>Find the exact area of triangle $ABC$.</p>', 3).ans('value', ar)
            P.step(rf'$\sin\hat{{A}}=\sqrt{{1-\left({tx(cA)}\right)^2}}={tx(sA)}$', 'A1').step(rf'attempt to use $\frac{{1}}{{2}}bc\sin\hat{{A}}$', 'M1').step(rf'${tx(ar)}\;(\text{{cm}}^2)$', 'A1').slip(b*c*cA/2, 'The area formula uses the sine of the angle, not the cosine.').note('Find sin A from cos A with the Pythagorean identity. It is positive because A is an angle of a triangle.')
        else:
            P = q.part('<p>Find the exact area of triangle $ABC$.</p>', 2).ans('value', ar)
            P.step(rf'$\frac{{1}}{{2}}\times {tx(b)}\times {c}\times\sin{A}^\circ$', '(M1)').step(rf'$={tx(ar)}\;(\text{{cm}}^2)$', 'A1').note('Half the product of two sides and the sine of the angle between them. Use the exact value of the sine.')
        sB = sp.radsimp(sp.simplify(b*sA/a))
        need(len(tx(sB)) < 40)
        P = q.part(r'<p>Find the exact value of $\sin\hat{B}$.</p>', 3).ans('value', sB)
        P.step('attempt to use the sine rule', 'M1').step(rf'$\frac{{\sin\hat{{B}}}}{{{tx(b)}}}=\frac{{{tx(sA)}}}{{{tx(a)}}}$', 'A1', (sB/b, sA/a)).step(rf'$\sin\hat{{B}}={tx(sB)}$', 'A1').alt('Using the area').step(rf'attempt to use $\frac{{1}}{{2}}\times AB\times BC\times\sin\hat{{B}}$', 'M1').step(rf'$\frac{{1}}{{2}}\times {c}\times {tx(a)}\times\sin\hat{{B}}={tx(ar)}$', 'A1', (c*a*sB/2, ar)).step(rf'$\sin\hat{{B}}={tx(sB)}$', 'A1').note('Side b is opposite angle B. Match each side with the angle opposite to it.')
    elif route == 'sector':
        th = r.choice([R(1, 6), R(1, 4), R(1, 3), R(1, 2), R(2, 3), R(3, 4), R(5, 6)])
        rr = r.int(2, 18)
        t = th*pi
        ar, arc = rr**2*t/2, rr*t
        mode = r.choice(['area', 'arc'])
        given = ar if mode == 'area' else arc
        need((given/pi).q <= 4)
        pic = Plane(260, 210)
        f0 = float(th)*math.pi
        a0, a1 = math.pi/2 - f0/2, math.pi/2 + f0/2
        A_, B_ = (math.cos(a1), math.sin(a1)), (math.cos(a0), math.sin(a0))
        pic.region((0, 0), 1, a0, a1).seg((0, 0), A_).seg((0, 0), B_).seg(A_, B_).arc((0, 0), 1, a0, a1).angle((0, 0), A_, B_, '', 18)
        pic.text((0, 0), 'O', 0, 15).text(A_, 'A', -11, -3).text(B_, 'B', 11, -3)
        q.figure = pic.svg()
        q.stem = T(r'<p>The diagram shows a sector $OAB$ of a circle with centre $O$. Angle $A\hat{O}B=§$ radians. §</p>', q.g('t', t), T(r'The area of the sector is $§$ cm$^2$.', q.g('ar', ar)) if mode == 'area' else T(r'The length of the arc $AB$ is $§$ cm.', q.g('arc', arc))) + '{FIG}'
        P = q.part('<p>Find the radius of the circle.</p>', 2).ans('value', sp.Integer(rr))
        if mode == 'area':
            P.step(rf'$\frac{{1}}{{2}}\times r^2\times {tx(t)}={tx(ar)}$', '(M1)').step(f'$r={rr}$ (cm)', 'A1').slip(sp.Integer(rr)**2, 'This is r². Take the square root.')
        else:
            P.step(rf'$r\times {tx(t)}={tx(arc)}$', '(M1)').step(f'$r={rr}$ (cm)', 'A1')
        P.note('Write the formula from the booklet with the numbers you know, then solve for r. The factor π cancels.')
        if mode == 'area':
            pe = 2*rr + arc
            P = q.part('<p>Find the perimeter of the sector $OAB$.</p>', 2).ans('value', pe).step(rf'arc length $={tx(arc)}$', '(A1)', (rr*t, arc)).step(f'${tx(pe)}$ (cm)', 'A1').slip(arc, 'Add the two radii as well.').note('The perimeter of a sector is the arc and two radii.')
        else:
            P = q.part('<p>Find the area of the sector $OAB$.</p>', 2).ans('value', ar).step(rf'$\frac{{1}}{{2}}\times {rr}^2\times {tx(t)}$', '(M1)').step(rf'$={tx(ar)}\;(\text{{cm}}^2)$', 'A1').slip(2*ar, 'You left out the factor one half.').note('With the angle in radians, the area is half of r squared times the angle.')
        tri = R(rr**2, 2)*sp.sin(t)
        seg = ar - tri
        P = q.part('<p>The region between the arc $AB$ and the chord $[AB]$ is shaded. Find the exact area of the shaded region.</p>', 3).ans('value', seg, tx(ar) + '-' + tx(tri))
        P.step(rf'area of triangle $OAB=\frac{{1}}{{2}}\times {rr}^2\times\sin {br(tx(t))}$', '(M1)').step(f'$={tx(tri)}$', '(A1)').step(rf'${P.answers[0].tex}\;(\text{{cm}}^2)$', 'A1').slip(tri, 'This is the area of the triangle. Subtract it from the sector.').note('Shaded region = sector minus triangle. Both use the same radius and angle.')
    else:
        a, b = r.choice([(30, 45), (45, 60), (30, 60)])
        same = r.random() < .5
        d = r.int(4, 60)
        cot = lambda v: 1/sp.tan(v*pi/180)
        den = cot(a) - cot(b) if same else cot(a) + cot(b)
        h = sp.expand(sp.radsimp(d/den))
        need(all(sp.sympify(c).q <= 2 for c in sp.Poly(h, sp.sqrt(3)).coeffs()) if h.has(sp.sqrt(3)) else h.q <= 2)
        obj, top = r.choice([('tower', 'the top of a tower'), ('mast', 'the top of a mast'), ('lighthouse', 'the top of a lighthouse'), ('flagpole', 'the top of a flagpole'), ('cliff', 'the top of a cliff'), ('statue', 'the top of a statue')])
        if obj == 'flagpole' or obj == 'statue':
            need(d <= 24)
        if obj == 'cliff':
            need(same)
        pic = Plane(330, 200)
        hh = 1.0
        ca, cb = float(cot(a)), float(cot(b))
        F_, Tt = (0, 0), (0, hh)
        A_, B_ = (-ca, 0), (-cb if same else cb, 0)
        pic.seg(F_, Tt).seg(A_, B_ if not same else F_).seg(A_, Tt).seg(B_, Tt)
        pic.angle(A_, F_, Tt, f'{a}°', 24, 1.8).angle(B_, F_, Tt, f'{b}°', 18, 2.0 if same else 2.0)
        pic.text(F_, 'F', 0, 14).text(Tt, 'T', 0, -13).text(A_, 'A', -4, 14).text(B_, 'B', 4, 14)
        q.figure = pic.svg()
        q.stem = T(r'<p>The point $T$ is § and $F$ is the point on horizontal ground vertically below $T$. The points $A$ and $B$ are on the ground, §, and $AB=§$ m. The angle of elevation of $T$ from $A$ is $§^\circ$ and the angle of elevation of $T$ from $B$ is $§^\circ$.</p>',
                   top, 'on a straight line through $F$ and on the same side of $F$' if same else 'on a straight line through $F$ and on opposite sides of $F$', q.g('d', d), q.g('a', a), q.g('b', b)) + '{FIG}'
        ta = {30: r'\sqrt{3}\,h', 45: 'h', 60: r'\frac{h}{\sqrt{3}}'}
        P = q.part(T('<p>Express $AF$ and $BF$ in terms of $h$, where $h=FT$, in metres.</p>'), 2).ans('expr', cot(a)*sp.Symbol('h'), 'AF=' + ta[a]).ans('expr', cot(b)*sp.Symbol('h'), 'BF=' + ta[b])
        P.step(f'$AF={ta[a]}$', 'A1').step(f'$BF={ta[b]}$', 'A1').slip(sp.tan(a*pi/180)*sp.Symbol('h'), 'The tangent is opposite over adjacent, so the distance on the ground is h divided by the tangent.').note('In each right-angled triangle, tan(angle) = h ÷ distance. Use the exact values of tan 30°, tan 45° and tan 60°.')
        P = q.part('<p>Hence find the exact value of $h$. Give your answer with a rational denominator.</p>', 4).ans('value', h, f'h={tx(h)}')
        lh = rf'{ta[a]}{"-" if same else "+"}{ta[b]}'
        P.step(rf'attempt to use $AF{"-" if same else "+"}BF={d}$', 'M1').step(f'${lh}={d}$', 'A1').step('attempt to make $h$ the subject and to rationalise the denominator', 'M1').step(f'$h={tx(h)}$', 'A1', (h*den, d)).note('Take h out as a factor and divide. Multiply above and below by the conjugate, or by √3, to clear the root from the denominator.')
        BT = sp.expand(sp.radsimp(h/sp.sin(b*pi/180)))
        P = q.part('<p>Hence find the exact distance from $B$ to $T$.</p>', 2).ans('value', BT).step(rf'$BT=\frac{{h}}{{\sin {b}^\circ}}$', '(M1)').step(f'$={tx(BT)}$ (m)', 'A1').note('BT is the longest side of the right-angled triangle, so use the sine.')


@family('vec.products_exact', 'Scalar and vector products', {'perpendicular': ['AHL3.13', 'AHL3.12', 'SL2.7'], 'magnitudes': ['AHL3.13', 'AHL3.12'], 'area_constant': ['AHL3.16', 'AHL3.12', 'SL2.7']}, (1,), 'A', {'perpendicular': 2, 'magnitudes': 4, 'area_constant': 4}, points='ABC')
def products_exact(q, r, route):
    bo = lambda s: rf'\boldsymbol{{{s}}}'
    if route == 'perpendicular':
        m, u = r.nz(-6, 6), r.nz(-6, 6)
        need(m != u and m + u != 0)
        p, c = -(m+u), m*u
        ds = [d for d in range(-9, 10) if d and c % d == 0 and abs(c//d) <= 9]
        need(ds)
        s = r.choice(ds)
        t = c//s
        pos = r.sample(range(3), 3)
        A, B = [0]*3, [0]*3
        for i, (g1, g2) in zip(pos, [(k, k), (sp.Integer(p), k), (sp.Integer(s), sp.Integer(t))]):
            A[i], B[i] = g1, g2
        q.stem = T('<p>The vectors $\\boldsymbol{a}$ and $\\boldsymbol{b}$ are given by $\\boldsymbol{a}=§$ and $\\boldsymbol{b}=§$, where $k\\in\\mathbb{R}$.</p>', q.g('a', tuple(A), col(A)), q.g('b', tuple(B), col(B)))
        lo, hi = sorted([m, u])
        P = q.part('<p>Find the values of $k$ for which $\\boldsymbol{a}$ and $\\boldsymbol{b}$ are perpendicular.</p>', 4).ans('set', [sp.Integer(lo), sp.Integer(hi)], rf'k={lo},\;k={hi}')
        quad = lin([(1, 'k^2'), (p, 'k'), (c, '')])
        P.step(r'attempt to use $\boldsymbol{a}\cdot\boldsymbol{b}=0$', 'M1').step(f'${quad}=0$', 'A1', (sum(i*j for i, j in zip(A, B)), k**2 + p*k + c)).step('attempt to solve their quadratic equation', 'M1').step(rf'$k={lo},\;k={hi}$', 'A1').note('Perpendicular vectors have scalar product 0. Multiply matching components and add.')
        k1 = r.int(-3, 3, (m, u))
        a1, b1 = [sp.Matrix(v).subs(k, k1) for v in (A, B)]
        na, nb, dt = a1.dot(a1), b1.dot(b1), a1.dot(b1)
        cs = dt/sp.sqrt(na*nb)
        need(na and nb and abs(cs) != 1 and na <= 120 and nb <= 120)
        cs = sp.radsimp(cs)
        P = q.part(T('<p>In the case $k=§$, find the exact value of the cosine of the angle between $\\boldsymbol{a}$ and $\\boldsymbol{b}$.</p>', q.g('k1', k1)), 3).ans('value', cs)
        P.step(rf'$\boldsymbol{{a}}\cdot\boldsymbol{{b}}={dt}$', 'A1', (sum(i*j for i, j in zip(a1, b1)), dt)).step(rf'$\left|\boldsymbol{{a}}\right|={tx(sp.sqrt(na))}$ and $\left|\boldsymbol{{b}}\right|={tx(sp.sqrt(nb))}$', '(A1)').step(rf'$\cos\theta={tx(cs)}$', 'A1').slip(sp.Integer(dt), 'This is the scalar product. Divide it by the product of the two lengths.').note('cos θ is the scalar product divided by the product of the lengths. Keep the sign.')
    elif route == 'magnitudes':
        p, s = r.int(2, 9), r.int(2, 9)
        th, sh = r.choice([(R(1, 3), r'\frac{\pi}{3}'), (R(2, 3), r'\frac{2\pi}{3}')])
        dt = p*s*sp.cos(th*pi)
        m, w = r.choice([(1, 1), (2, 1), (1, 2), (3, 1), (1, 3), (2, 3), (3, 2)])
        w = w*r.choice([1, -1])
        need(p != s)
        q.stem = T(r'<p>The vectors $\boldsymbol{a}$ and $\boldsymbol{b}$ are such that $\left|\boldsymbol{a}\right|=§$ and $\left|\boldsymbol{b}\right|=§$. The angle between $\boldsymbol{a}$ and $\boldsymbol{b}$ is $§$.</p>', q.g('p', p), q.g('s', s), q.g('th', th*pi, sh))
        P = q.part(r'<p>Find the value of $\boldsymbol{a}\cdot\boldsymbol{b}$.</p>', 2).ans('value', dt).step(rf'${p}\times {s}\times\cos\left({sh}\right)$', '(M1)').step(f'$={tx(dt)}$', 'A1').slip(-dt, 'Check the sign of the cosine.').note('The scalar product is the product of the lengths and the cosine of the angle between the vectors.')
        L2 = sp.Integer(m*m*p*p + w*w*s*s) + 2*m*w*dt
        ex = lin([(m, bo('a')), (w, bo('b'))])
        P = q.part(T(r'<p>Hence find the exact value of $\left|§\right|$.</p>', (q.g('m', m) if m != 1 else '') + bo('a') + ('+' if w > 0 else '-') + (q.g('w', abs(w)) if abs(w) != 1 else '') + bo('b')), 4).ans('value', sp.sqrt(L2))
        P.step(rf'attempt to expand $\left({ex}\right)\cdot\left({ex}\right)$', 'M1').step(rf'${lin([(m*m, rf"\left|{bo("a")}\right|^2"), (2*m*w, bo("a") + chr(92) + "cdot" + bo("b")), (w*w, rf"\left|{bo("b")}\right|^2")])}$', 'A1').step(rf'${m*m*p*p}{signed(2*m*w*dt)}+{w*w*s*s}$', 'A1', (L2, m*m*p*p + 2*m*w*dt + w*w*s*s)).step(f'${tx(sp.sqrt(L2))}$', 'A1').slip(sp.sqrt(m*m*p*p + w*w*s*s), 'You left out the scalar product term in the middle.').slip(L2, 'This is the square of the length. Take the square root.').note('The square of a length is the scalar product of the vector with itself. Expand it like a bracket.')
        lm = -dt/s**2
        P = q.part(T(r'<p>Find the value of $\lambda$ for which $\boldsymbol{a}+\lambda\boldsymbol{b}$ is perpendicular to $\boldsymbol{b}$.</p>'), 3).ans('value', lm, rf'\lambda={tx(lm)}')
        P.step(r'attempt to use $\left(\boldsymbol{a}+\lambda\boldsymbol{b}\right)\cdot\boldsymbol{b}=0$', 'M1').step(rf'${tx(dt)}+{s*s}\lambda=0$', 'A1', (dt + s*s*lm, 0)).step(rf'$\lambda={tx(lm)}$', 'A1').note('Expand the bracket. The scalar product of b with itself is the square of its length.')
    else:
        A_ = vec(r, 4)
        u, v = [r.int(-3, 3) for _ in range(3)], [r.int(-3, 3) for _ in range(3)]
        i, k0 = r.int(0, 2), r.int(-5, 7)
        u, v = V(*u), V(*v)
        B = A_ + u
        v[i] = k - A_[i]
        W = u.cross(v).applyfunc(sp.expand)
        N = sp.expand(W.dot(W))
        P2 = sp.Poly(N, k)
        need(P2.degree() == 2 and list(u).count(0) <= 1 and list(v).count(0) == 0)
        N0 = N.subs(k, k0)
        need(0 < N0 <= 400)
        c = P2.all_coeffs()
        o = -c[1]/c[0] - k0
        need(o != k0 and o.q == 1 and abs(o) <= 12 and c[1] != 0)
        area = sp.sqrt(N0)/2
        C = A_ + v
        C = C.applyfunc(sp.expand)
        q.stem = f'<p>The points $A{q.g("A", tuple(A_), co(A_))}$, $B{q.g("B", tuple(B), co(B))}$ and $C{q.g("C", tuple(C), co(C))}$ are given, where $k\\in\\mathbb{{R}}$.</p>'
        P = q.part(T(r'<p>Show that $\overrightarrow{AB}\times\overrightarrow{AC}=§$.</p>', q.g('W', tuple(W), col(W))), 3).proof()
        P.step(rf'$\overrightarrow{{AB}}={col(u)}$ and $\overrightarrow{{AC}}={col(v)}$', 'A1').step('attempt to find the vector product, with at least one component worked out', 'M1')
        nt = lambda e: tx(e) if sp.sympify(e).is_nonnegative or sp.sympify(e) == k else br(tx(e))
        cm = lambda i, j: rf'{tx(u[i])}\times {nt(v[j])}-{nt(u[j])}\times {nt(v[i])}'
        P.step(r'$\begin{pmatrix}' + r'\\'.join(cm(*z) for z in ((1, 2), (2, 0), (0, 1))) + r'\end{pmatrix}$', 'A1').step(rf'$={col(W)}$', 'AG').note('Subtract the position vectors first. Then write out each component of the vector product, because the answer is printed.')
        lo, hi = sorted([sp.Integer(k0), o])
        Q = whole(N - N0, k)
        cc = Q.all_coeffs()
        P = q.part(T(r'<p>The area of triangle $ABC$ is $§$. Find the possible values of $k$.</p>', q.g('area', area)), 4).ans('set', [lo, hi], rf'k={lo},\;k={hi}')
        P.step(rf'attempt to use area $=\frac{{1}}{{2}}\left|\overrightarrow{{AB}}\times\overrightarrow{{AC}}\right|$', 'M1').step(f'${lin(list(zip(c, ("k^2", "k", ""))))}={N0}$', 'A1').step(f'${lin(list(zip(cc, ("k^2", "k", ""))))}=0$', 'A1', (cc[0]*lo**2 + cc[1]*lo + cc[2], 0)).step(rf'$k={lo},\;k={hi}$', 'A1').note('The area is half the length of the vector product. Square both sides before you solve, and keep both values.')
