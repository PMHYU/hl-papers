import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, thousands
from ..tex import tx, signed, lin

x, k, n, r_, a_, b_ = sp.symbols('x k n r a b')
R, pi, I, C = sp.Rational, sp.pi, sp.I, sp.binomial
CIS = lambda m, t: ('' if m == 1 else tx(m)) + (r'\mathrm{e}^{' + (tx(t).replace(r'\pi', r'\pi\mathrm{i}') if t != 0 else '0') + '}')
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'


@family('alg.binomial', 'Binomial theorem', {'unknown_coefficient': ['SL1.9'], 'product': ['SL1.9'], 'extended': ['AHL1.10', 'AHL5.19']},
        (1,), 'A', {'unknown_coefficient': 2, 'product': 3, 'extended': 4})
def binomial(q, r, route):
    if route == 'unknown_coefficient':
        N, a, j = r.int(5, 9), r.int(1, 4), r.int(1, 3)
        d = r.choice([1, 2])
        i = j + d
        K = R(r.int(1, 9), r.choice([1, 1, 2, 3]))
        need(i < N and K not in (a, 1))
        m = C(N, i)*K**d / (C(N, j)*a**d)
        need(m != 1 and m.q <= 3 and m.p <= 60 and C(N, j)*a**(N-j) <= 3000)
        how = f'is ${q.g("m", m)}$ times'
        q.stem = (f'<p>In the expansion of $\\left({q.g("a", a)}+kx\\right)^{{{q.g("n", N)}}}$, where $k>{S("0")}$, the coefficient of ${q.g("xi", x**i)}$ {how} '
                  f'the coefficient of ${q.g("xj", x**j)}$.</p>')
        A = q.part('<p>Find the value of $k$.</p>', 5).ans('value', K, f'k={tx(K)}')
        t = lambda e: rf'\binom{{{N}}}{{{e}}}' + (f'\\times {a}^{{{N-e}}}' if a > 1 else '') + ('k' if e == 1 else f'k^{{{e}}}')
        A.step('attempt to use the binomial theorem to find one of the two coefficients', '(M1)')
        A.step(f'${t(i)}$ and ${t(j)}$', 'A1').step(f'${tx(C(N, i)*a**(N-i))}k^{{{i}}}={tx(m)}\\times {tx(C(N, j)*a**(N-j))}k{'' if j == 1 else f'^{{{j}}}'}$', 'M1', (C(N, i)*a**(N-i)*K**i, m*C(N, j)*a**(N-j)*K**j))
        lead = C(N, i)*a**(N-i)
        A.step(f'${tx(lead)}k{"^2" if d == 2 else ""}={tx(lead*K**d)}$', 'A1').step(f'$k={tx(K)}$', 'A1')
        A.slip(R(C(N, i)*K**d, C(N, j)) if d == 1 and a > 1 else -K, 'Check the power of the constant term in each coefficient.' if d == 1 and a > 1 else 'The question says k is positive.')
        A.note('Write each term in full, C(n, r) aⁿ⁻ʳ (kx)ʳ, and put the power on k as well as on x. The coefficient includes everything except the power of x.')
    elif route == 'product':
        N, b, c = r.choice([4, 6, 8]), r.nz(-3, 3), r.nz(-5, 5)
        p = r.choice([2, -2, 4])
        h = N//2
        s = h + p//2
        need(0 <= s <= N and abs(b)**s <= 90)
        t1, t2 = C(N, s)*b**s, C(N, h)*b**h
        tot = t1 + c*t2
        need(tot != 0 and abs(tot) < 4000)
        first = f'x^{{{p}}}' if p > 0 else fr('1', f'x^{{{-p}}}')
        P, Q_ = q.g('P', x**p + c, f'{first}{signed(c)}'), q.g('Q', x + b/x, f'x{"+" if b > 0 else "-"}{fr(abs(b), "x")}')
        A = q.part(f'<p>Find the constant term in the expansion of $\\left({P}\\right)\\left({Q_}\\right)^{{{q.g("n", N)}}}$.</p>', 6)
        A.ans('value', sp.Integer(tot))
        gen = rf'\binom{{{N}}}{{r}}x^{{{N}-r}}\left({fr(b, "x")}\right)^r'
        A.step(f'attempt to find a general term: ${gen}$', 'M1')
        A.step(f'power of $x$ is ${N}-2r$', '(A1)').step(f'recognises that both $x^{{{-p}}}$ and $x^0$ are needed from the second bracket', '(M1)')
        br = f'({b})' if b < 0 else str(b)
        A.step(rf'$x^{{{-p}}}$: $r={s}$, coefficient ${tx(C(N, s))}\times {br}^{{{s}}}={t1}$', 'A1')
        A.step(rf'$x^0$: $r={h}$, coefficient ${tx(C(N, h))}\times {br}^{{{h}}}={t2}$', 'A1')
        A.step(f'constant term $={t1}{"+" if c > 0 else "-"}{abs(c)}\\times {t2 if t2 > 0 else f"({t2})"}={tot}$', 'A1')
        A.slip(sp.Integer(c*t2), 'You only used the constant in the first bracket. The power of x in the first bracket also gives a constant term.')
        A.slip(sp.Integer(t1), 'You only used the power of x in the first bracket. The number in the first bracket also gives a constant term.')
        A.note('Ask which power of x in the second bracket each term of the first bracket needs. Find those coefficients separately, then add.')
    else:
        kind = r.choice(['sqrt', 'cbrt', 'recip'])
        e, s, T = {'sqrt': (R(1, 2), 10, 100), 'cbrt': (R(1, 3), 10, 1000), 'recip': (-R(1, 2), 10, 100)}[kind]
        a = r.nz(-9, 9)*(3 if kind == 'cbrt' else 1)
        j = r.choice([1, 1, 2]) if kind != 'cbrt' else 1
        need(abs(a*j) < 20 and a % 2 == 0 or kind == 'cbrt')
        need(abs(a) > 1)
        c1, c2 = e*a, e*(e-1)/2*a*a
        P = 1 + c1*x + c2*x**2
        X = R(j, T)
        val = (s if kind != 'recip' else R(1, s))*P.subs(x, X)
        M = T + a*j
        dec = lambda v: f'{sp.N(v, 25):.12f}'.rstrip('0')
        base = f'1{signed(a)}x'
        f = q.g('f', (1 + a*x)**e, {'sqrt': rf'\sqrt{{{base}}}', 'cbrt': rf'\sqrt[3]{{{base}}}', 'recip': rf'\frac{{1}}{{\sqrt{{{base}}}}}'}[kind])
        A = q.part(f'<p>Find the expansion of ${f}$ in ascending powers of $x$, up to and including the term in $x^{S("2")}$.</p>', 3).ans('expr', P, f'1{signed(c1)}x{signed(c2)}x^2')
        A.step(f'attempt to use the binomial expansion with $n={tx(e)}$', 'M1').step(rf'$1+\left({tx(e)}\right)\left({a}x\right)+\frac{{\left({tx(e)}\right)\left({tx(e-1)}\right)}}{{2}}\left({a}x\right)^2$', '(A1)')
        A.step(f'$=1{signed(c1)}x{signed(c2)}x^2$', 'A1', (P, 1 + c1*x + c2*x**2))
        A.slip(1 + c1*x + c2/a*x**2, 'You did not square the coefficient of x in the third term. The whole of ax is squared.')
        A.note('Replace x by the whole term, with its sign and in brackets, so the coefficient is squared as well.')
        B = q.part('<p>Write down the values of $x$ for which the expansion is valid.</p>', 1)
        L = R(1, abs(a))
        B.ans('interval', (-L, L), rf'-{tx(L)}&lt;x&lt;{tx(L)}').step(rf'$-{tx(L)}&lt;x&lt;{tx(L)}$', 'A1')
        B.note('The expansion of (1 + u)ⁿ needs |u| < 1. Put u equal to the term that replaced x, then solve for x.')
        tgt = q.g('goal', sp.Integer(M)**e, {'sqrt': rf'\sqrt{{{M}}}', 'cbrt': rf'\sqrt[3]{{{M}}}', 'recip': rf'\frac{{1}}{{\sqrt{{{M}}}}}'}[kind])
        D = q.part(f'<p>By substituting $x={q.g("X", X, fr(j, T))}$, find an approximation for ${tgt}$. Give your answer as an exact decimal.</p>', 3)
        need(len(dec(val)) < 12)
        D.ans('value', val, dec(val))
        inner = {'sqrt': rf'\sqrt{{\frac{{{M}}}{{{T}}}}}=\frac{{\sqrt{{{M}}}}}{{10}}', 'cbrt': rf'\sqrt[3]{{\frac{{{M}}}{{{T}}}}}=\frac{{\sqrt[3]{{{M}}}}}{{10}}', 'recip': rf'\frac{{1}}{{\sqrt{{\frac{{{M}}}{{{T}}}}}}}=\frac{{10}}{{\sqrt{{{M}}}}}'}[kind]
        D.step(f'left-hand side is ${inner}$', 'M1').step(f'right-hand side is ${dec(P.subs(x, X))}$', '(A1)', (P.subs(x, X), P.subs(x, X))).step(f'approximation is ${dec(val)}$', 'A1')
        D.slip(P.subs(x, X), 'You have the value of the series. It still has to be multiplied or divided by 10 to give the number asked for.')
        D.note('Substitute on both sides. Simplify the left-hand side until the number you want appears, then rearrange.')
        q.kind = kind


@family('alg.counting', 'Counting principles', {'row': ['AHL1.10'], 'committee': ['AHL1.10', 'SL4.5'], 'digits': ['AHL1.10']}, (2,), 'A', {'row': 3, 'committee': 2, 'digits': 3})
def counting(q, r, route):
    F = math.factorial
    if route == 'row':
        m, w = r.int(3, 6), r.int(2, 4)
        big, small, verb = r.choice([('adults', 'children', 'stand in a line for a photograph'), ('novels', 'dictionaries', 'are arranged in a row on a shelf'), ('cars', 'vans', 'are parked in a row of spaces, one vehicle in each space'),
                                     ('swimmers', 'runners', 'sit in a row of chairs'), ('red flags', 'blue flags', 'are hung in a line'), ('violinists', 'cellists', 'stand in a row')])
        need(m >= w - 1 and m != w)
        N = m + w
        same = r.choice(['all', 'none', 'ends'])
        diff = '' if big in ('adults', 'swimmers', 'violinists') else ' All of them are different.'
        q.stem = f'<p>${q.g("m", m)}$ {big} and ${q.g("w", w)}$ {small} {verb}.{diff}</p>'
        A = q.part('<p>Find the number of possible arrangements.</p>', 1).ans('value', sp.Integer(F(N)), thousands(str(F(N)))).step(f'${N}!={thousands(str(F(N)))}$', 'A1')
        A.note('Different objects in a row: n! arrangements.')
        t = F(m+1)*F(w)
        B = q.part(f'<p>Find the number of arrangements in which all the {small} are next to each other.</p>', 2).ans('value', sp.Integer(t), thousands(str(t)))
        B.step(f'treats the {small} as one block', '(M1)').step(rf'${m+1}!\times {w}!={thousands(str(t))}$', 'A1')
        B.slip(sp.Integer(F(m+1)), f'You did not arrange the {small} inside their block. Multiply by {w}!.')
        B.note('Glue the group into one block, arrange the blocks, then arrange the objects inside the block.')
        if same == 'none':
            v = F(m)*F(m+1)//F(m+1-w)
            c = q.part(f'<p>Find the number of arrangements in which no two {small} are next to each other.</p>', 3).ans('value', sp.Integer(v), thousands(str(v)))
            c.step(f'arranges the {big} first, leaving ${m+1}$ gaps for the {small}', 'M1').step(rf'${m}!\times {{}}^{{{m+1}}}\mathrm{{P}}_{{{w}}}$', '(A1)').step(f'$={thousands(str(v))}$', 'A1')
            if w > 2:
                c.slip(sp.Integer(F(N) - t), 'You subtracted only the cases where all of them are together. Some of them being together is not allowed either.')
            c.note('For “no two together”, place the other objects first and drop the restricted ones into different gaps.')
        elif same == 'all':
            v = 2*F(m)*F(w)
            c = q.part(f'<p>Find the number of arrangements in which all the {small} are next to each other and all the {big} are next to each other.</p>', 3).ans('value', sp.Integer(v), thousands(str(v)))
            c.step('treats each group as a block', '(M1)').step(rf'$2\times {m}!\times {w}!$', '(A1)').step(f'$={thousands(str(v))}$', 'A1').slip(sp.Integer(v//2), 'The two blocks can be in either order, so multiply by 2.')
            c.note('Two blocks can themselves be arranged in 2 ways.')
        else:
            v = m*(m-1)*F(N-2)
            c = q.part(f'<p>Find the number of arrangements in which there is {'an' if big[0] in 'aeiou' else 'a'} {big[:-1]} at each end.</p>', 3).ans('value', sp.Integer(v), thousands(str(v)))
            c.step('fills the two end positions first', '(M1)').step(rf'${m}\times {m-1}\times {N-2}!$', '(A1)').step(f'$={thousands(str(v))}$', 'A1').slip(sp.Integer(v//2), 'The two ends are different positions, so the order of the pair matters.')
            c.note('Fill the restricted positions first, then arrange everything that is left.')
        q.kind = same
    elif route == 'committee':
        m, w, c = r.int(5, 9), r.int(6, 12), r.int(4, 6)
        one, two = r.choice([('teachers', 'students'), ('engineers', 'designers'), ('seniors', 'juniors'), ('biologists', 'chemists'), ('managers', 'assistants')])
        j = r.int(1, 2)
        lo = r.choice(['least', 'more'])
        tot = math.comb(m+w, c)
        ex = math.comb(m, j)*math.comb(w, c-j)
        rng = range(j+1, c+1) if lo == 'least' else [i for i in range(c+1) if i > c-i]
        v = sum(math.comb(m, i)*math.comb(w, c-i) for i in rng)
        q.stem = f'<p>A team of ${q.g("c", c)}$ people is chosen from ${q.g("m", m)}$ {one} and ${q.g("w", w)}$ {two}.</p>'
        A = q.part('<p>Find the number of different teams that can be chosen.</p>', 1).ans('value', sp.Integer(tot), thousands(str(tot))).step(rf'$\binom{{{m+w}}}{{{c}}}={thousands(str(tot))}$', 'A1')
        A.note('The order inside a team does not matter, so use combinations.', 'Toolbox → Probability → Combinatorics → binomial(n, k).')
        B = q.part(f'<p>Find the number of teams that contain exactly ${q.g("j", j)}$ of the {one}.</p>', 2).ans('value', sp.Integer(ex), thousands(str(ex)))
        B.step(rf'$\binom{{{m}}}{{{j}}}\times\binom{{{w}}}{{{c-j}}}$', '(M1)').step(f'$={thousands(str(ex))}$', 'A1').slip(sp.Integer(math.comb(m, j)+math.comb(w, c-j)), 'You added the two numbers of choices. Choosing one group and the other means multiplying.')
        B.note('Choose from each group separately and multiply.')
        txt = f'at least ${q.g("l", j+1)}$ of the {one}' if lo == 'least' else f'more {one} than {two}'
        D = q.part(f'<p>Find the number of teams that contain {txt}.</p>', 3).ans('value', sp.Integer(v), thousands(str(v)))
        need(len(rng) > 1)
        D.step('attempt to add the separate cases, or to subtract the unwanted cases from the total', '(M1)').step('$' + '+'.join(rf'\binom{{{m}}}{{{i}}}\binom{{{w}}}{{{c-i}}}' for i in rng) + '$', '(A1)').step(f'$={thousands(str(v))}$', 'A1')
        if lo == 'least':
            D.slip(sp.Integer(math.comb(m, j+1)*math.comb(m+w-j-1, c-j-1)), 'Choosing the minimum first and then anyone else counts many teams more than once. Add the separate cases instead.')
        D.note('List the cases (how many from each group), count each one and add. Do not choose the minimum first and then “anyone”: that double counts.')
        q.kind = lo
    else:
        top, d = r.int(6, 9), r.choice([4, 5])
        A_ = math.perm(top, d)
        ev = top//2
        E = ev*math.perm(top-1, d-1)
        lead = r.int(3, top-1)
        odd = [i for i in range(1, top+1) if i % 2]
        ways = [(f, sum(1 for o in odd if o != f)) for f in range(lead, top+1)]
        V = sum(w for _, w in ways)*math.perm(top-2, d-2)
        q.stem = f'<p>Numbers with ${q.g("d", d)}$ digits are formed from the digits ${q.g("lo", 1)}$ to ${q.g("top", top)}$. No digit is used more than once in any number.</p>'
        A = q.part('<p>Find how many different numbers can be formed.</p>', 1).ans('value', sp.Integer(A_), thousands(str(A_))).step(rf'${{}}^{{{top}}}\mathrm{{P}}_{{{d}}}={thousands(str(A_))}$', 'A1')
        A.note('Order matters in a number, so use permutations.', 'Toolbox → Probability → Combinatorics → permute(n, r).')
        B = q.part('<p>Find how many of these numbers are even.</p>', 2).ans('value', sp.Integer(E), thousands(str(E)))
        B.step('fills the last digit first', '(M1)').step(rf'${ev}\times {{}}^{{{top-1}}}\mathrm{{P}}_{{{d-1}}}={thousands(str(E))}$', 'A1')
        if top % 2:
            B.slip(sp.Integer(A_//2) if A_ % 2 == 0 else sp.Integer(A_), 'Even and odd last digits are not equally common here, so halving the total does not work.')
        B.note('Start with the position that has a restriction. For even numbers that is the last digit.')
        lim = lead*10**(d-1)
        D = q.part(f'<p>Find how many of these numbers are odd and greater than ${q.g("lim", lim, thousands(str(lim)))}$.</p>', 4).ans('value', sp.Integer(V), thousands(str(V)))
        fo, fe = [f for f, _ in ways if f % 2], [f for f, _ in ways if f % 2 == 0]
        need(fo and fe)
        D.step('considers separately an odd first digit and an even first digit', 'M1')
        rest = rf'{{}}^{{{top-2}}}\mathrm{{P}}_{{{d-2}}}'
        D.step(rf'odd first digit: ${len(fo)}\times {len(odd)-1}\times {rest}={thousands(str(len(fo)*(len(odd)-1)*math.perm(top-2, d-2)))}$', 'A1')
        D.step(rf'even first digit: ${len(fe)}\times {len(odd)}\times {rest}={thousands(str(len(fe)*len(odd)*math.perm(top-2, d-2)))}$', 'A1').step(f'total $={thousands(str(V))}$', 'A1')
        D.slip(sp.Integer((len(fo)+len(fe))*len(odd)*math.perm(top-2, d-2)), 'When the first digit is odd, one odd digit has already been used, so there are fewer choices for the last digit.')
        D.note('When two positions share the same digits, split into cases according to which kind of digit goes in the first one.')


@family('alg.partial_fractions', 'Partial fractions', {'expansion': ['AHL1.11', 'AHL1.10'], 'integral': ['AHL1.11', 'SL5.10', 'SL5.11'], 'telescoping': ['AHL1.11', 'SL1.2']},
        (1,), 'A', {'expansion': 4, 'integral': 3, 'telescoping': 5})
def partial(q, r, route):
    if route == 'expansion':
        a, b, A0, B0 = r.nz(-4, 4), r.nz(-4, 4), r.nz(-5, 5), r.nz(-5, 5)
        need(a != b and abs(a) != abs(b))
        u, v = 1 + a*x, 1 + b*x
        num = sp.expand(A0*v + B0*u)
        need(sp.Poly(num, x).degree() == 1 and num.subs(x, 0) != 0 and sp.gcd_list(sp.Poly(num, x).all_coeffs()) == 1)
        asc = lambda e: lin([(e.subs(x, 0), ''), (e.coeff(x, 1), 'x')])
        q.stem = f'<p>Let $f(x)=\\frac{{{q.g("num", num)}}}{{\\left({q.g("u", u, asc(u))}\\right)\\left({q.g("v", v, asc(v))}\\right)}}$.</p>'
        f = A0/u + B0/v
        P = q.part('<p>Express $f(x)$ in partial fractions.</p>', 3)
        form = lambda c, w: ('-' if c < 0 else '+') + fr(abs(c), asc(w))
        ft = (form(A0, u) + form(B0, v)).lstrip('+')
        P.ans('expr', f, ft).step(f'${tx(num)}=A\\left({asc(v)}\\right)+B\\left({asc(u)}\\right)$', '(M1)').step(f'$A={A0}$, $B={B0}$', 'A1', (num, A0*v + B0*u)).step(f'$f(x)={ft}$', 'A1')
        P.slip(B0/u + A0/v, 'The two numerators are the wrong way round.')
        P.note('Multiply through by the denominator, then substitute the value of x that makes each bracket zero.')
        c = [A0*(-a)**i + B0*(-b)**i for i in range(3)]
        need(all(c))
        E = c[0] + c[1]*x + c[2]*x**2
        et = f'{c[0]}{signed(c[1])}x{signed(c[2])}x^2'.replace('+1x', '+x').replace('-1x', '-x')
        Q = q.part(f'<p>Hence find the expansion of $f(x)$ in ascending powers of $x$, up to and including the term in $x^{S("2")}$.</p>', 4).ans('expr', E, et)
        s = lambda t: f'1{signed(-t)}x+{t*t}x^2'.replace('+1x', '+x').replace('-1x', '-x')
        Q.step(rf'attempt to expand $\left({asc(u)}\right)^{{-1}}$ or $\left({asc(v)}\right)^{{-1}}$', 'M1').step(f'$\\left({asc(u)}\\right)^{{-1}}={s(a)}+\\ldots$', 'A1').step(f'$\\left({asc(v)}\\right)^{{-1}}={s(b)}+\\ldots$', 'A1').step(f'$f(x)={et}+\\ldots$', 'A1')
        Q.slip(A0*(1+a*x+a*a*x**2)+B0*(1+b*x+b*b*x**2), 'Check the signs: (1 + u)⁻¹ = 1 − u + u² − …')
        Q.note('Write each fraction as a number times (1 + u)⁻¹, expand both, multiply by the numerators, and collect like powers.')
        L = R(1, max(abs(a), abs(b)))
        T = q.part('<p>State the values of $x$ for which this expansion is valid.</p>', 1).ans('interval', (-L, L), rf'-{tx(L)}&lt;x&lt;{tx(L)}').step(rf'$-{tx(L)}&lt;x&lt;{tx(L)}$', 'A1')
        L2 = R(1, min(abs(a), abs(b)))
        T.slip((-L2, L2), 'Both expansions have to be valid, so take the smaller of the two intervals.').note('Both expansions must be valid at the same time, so take the smaller interval.')
    elif route == 'integral':
        a, b, A0, B0 = r.int(-6, 6), r.int(-6, 6), r.nz(-4, 4), r.nz(-4, 4)
        lo = r.int(0, 6)
        hi = lo + r.int(1, 4)
        need(a != b and min(lo+a, lo+b) > 0 and A0 + B0 != 0)
        num = sp.expand(A0*(x+b) + B0*(x+a))
        need(num.subs(x, 0) != 0 or True)
        val = R(hi+a, lo+a)**A0 * R(hi+b, lo+b)**B0
        need(val != 1 and val.p < 1500 and val.q < 1500)
        den = sp.expand((x+a)*(x+b))
        P = q.part(f'<p>Express $\\frac{{{q.g("num", num)}}}{{{q.g("den", den)}}}$ in partial fractions.</p>', 4)
        f = A0/(x+a) + B0/(x+b)
        form = lambda c, w: ('-' if c < 0 else '+') + fr(abs(c), tx(w))
        ft = (form(A0, x+a) + form(B0, x+b)).lstrip('+')
        P.ans('expr', f, ft).step(f'${tx(den)}={tx((x+a))if a==0 else "("+tx(x+a)+")"}{tx(x+b) if b==0 else "("+tx(x+b)+")"}$', 'A1', (den, (x+a)*(x+b)))
        P.step(f'${tx(num)}=A\\left({tx(x+b)}\\right)+B\\left({tx(x+a)}\\right)$', 'M1').step(f'$A={A0}$, $B={B0}$', 'A1', (num, A0*(x+b)+B0*(x+a))).step(f'${ft}$', 'A1')
        P.slip(B0/(x+a) + A0/(x+b), 'The two numerators are the wrong way round.').note('Factorise the denominator first. Then multiply through and substitute the value of x that makes each bracket zero.')
        Q = q.part(rf'<p>Hence find $\displaystyle\int_{{{q.g("lo", lo)}}}^{{{q.g("hi", hi)}}}\frac{{{q.g("num", num)}}}{{{q.g("den", den)}}}\,\mathrm{{d}}x$, giving your answer in the form $\ln k$, where $k\in\mathbb{{Q}}$.</p>', 4)
        Q.ans('value', sp.log(val), rf'\ln {tx(val)}' if val.q == 1 else rf'\ln\left({tx(val)}\right)')
        lg = lambda c, w: ('' if abs(c) == 1 else str(abs(c))) + rf'\ln\left|{tx(w)}\right|'
        anti = ('-' if A0 < 0 else '') + lg(A0, x+a) + ('-' if B0 < 0 else '+') + lg(B0, x+b)
        Q.step(rf'$\left[{anti}\right]_{{{lo}}}^{{{hi}}}$', 'M1A1').step('attempt to substitute both limits and use a law of logarithms', 'M1').step('$=' + Q.answers[0].tex + '$', 'A1', (sp.log(val), A0*sp.log(R(hi+a, lo+a)) + B0*sp.log(R(hi+b, lo+b))))
        Q.slip(-sp.log(val), 'You subtracted in the wrong order. It is upper limit minus lower limit.')
        Q.note('Each fraction integrates to a logarithm. Substitute the limits, then use c ln a = ln aᶜ and ln a − ln b = ln(a/b) to combine.')
    else:
        a, b, m = r.int(1, 5), r.int(-3, 5), r.int(1, 6)
        need(a + b > 0 and (a, b) not in ((1, 0),) and sp.gcd(a, b) == 1)
        u, v = a*r_ + b, a*r_ + a + b
        c = m*a
        q.stem = f'<p>Let $u_r=\\frac{{{q.g("c", c)}}}{{{"r" if (a, b) == (1, 0) else chr(92)+"left("+q.g("u", u)+chr(92)+"right)"}\\left({q.g("v", v)}\\right)}}$, where $r\\in\\mathbb{{Z}}^+$.</p>'
        P = q.part('<p>Express $u_r$ in partial fractions.</p>', 3)
        ft = f'{fr(m, tx(u))}-{fr(m, tx(v))}'
        P.ans('expr', m/u - m/v, ft).step(f'${c}=A\\left({tx(v)}\\right)+B\\left({tx(u)}\\right)$', '(M1)').step(f'$A={m}$, $B=-{m}$', 'A1', (c, sp.expand(m*v - m*u))).step(f'$u_r={ft}$', 'A1')
        P.slip(m/v - m/u, 'Your two fractions have the wrong signs.').note('Multiply through by the denominator and compare: the terms in r must cancel, so A and B are opposite.')
        Q = q.part(f'<p>Hence find $\\displaystyle\\sum_{{r={S("1")}}}^{{n}}u_r$ in terms of $n$.</p>', 4)
        f1, last = a + b, a*n + a + b
        st = f'{tx(R(m, f1))}-{fr(m, tx(last))}'
        Q.ans('expr', R(m, f1) - m/last, st).step('attempt to write out several terms of the sum', 'M1')
        tt = lambda i: rf'\left(\frac{{{m}}}{{{a*i+b}}}-\frac{{{m}}}{{{a*i+a+b}}}\right)'
        Q.step(rf'${tt(1)}+{tt(2)}+\ldots+\left({fr(m, tx(a*n+b))}-{fr(m, tx(last))}\right)$', 'A1').step('recognises that all terms except the first and the last cancel', 'R1').step(f'${st}$', 'A1')
        Q.slip(R(m, f1) - m/(a*n+b), 'The last term that survives comes from r = n, so it has the larger denominator.')
        Q.note('Write out the first two terms and the last one without simplifying. The cancelling pattern then shows what is left.')
        T = q.part(f'<p>Hence write down the value of $\\displaystyle\\sum_{{r={S("1")}}}^{{\\infty}}u_r$.</p>', 1).ans('value', R(m, f1)).step(f'${tx(R(m, f1))}$', 'A1').note('Let n tend to infinity in your answer: the fraction with n in the denominator tends to 0.')


@family('alg.complex_forms', 'Complex numbers in polar form', {'mod_arg': ['AHL1.12', 'AHL1.13'], 'power': ['AHL1.13', 'AHL1.14'], 'roots': ['AHL1.14', 'AHL1.13']},
        (1,), 'A', {'mod_arg': 3, 'power': 3, 'roots': 4})
def complex_forms(q, r, route):
    ANG = [R(1, 6), R(1, 4), R(1, 3), R(2, 3), R(3, 4), R(5, 6), -R(1, 6), -R(1, 4), -R(1, 3), -R(2, 3), -R(3, 4), -R(5, 6)]
    def pick():
        th = r.choice(ANG)
        k_ = r.int(1, 4)
        m = k_*(sp.sqrt(2) if th.q == 4 else 2)
        z = sp.expand(m*(sp.cos(th*pi) + I*sp.sin(th*pi)))
        re, im = sp.re(z), sp.im(z)
        return th, m, z, lin([(re, ''), (im, r'\mathrm{i}')]).replace(r'}\mathrm{i}', r'}\,\mathrm{i}')
    norm = lambda t: (t + 1) % 2 - 1 if (t + 1) % 2 != 0 else sp.Integer(1)
    if route == 'mod_arg':
        t1, m1, z1, s1 = pick()
        t2, m2, z2, s2 = pick()
        need(t1.q != t2.q and (t1.q == 4 or t2.q == 4))
        q.stem = f'<p>Let $z={q.g("z", z1, s1)}$ and $w={q.g("w", z2, s2)}$.</p>'
        A = q.part('<p>Express $z$ and $w$ in the form $r\\mathrm{e}^{\\mathrm{i}\\theta}$, where $r>' + S('0') + '$ and $-\\pi<\\theta\\leq\\pi$.</p>', 4)
        a1, a2 = CIS(m1, t1*pi), CIS(m2, t2*pi)
        A.ans('value', z1, 'z=' + a1).ans('value', z2, 'w=' + a2)
        A.step('attempt to find a modulus or an argument', '(M1)').step(f'$|z|={tx(m1)}$ and $|w|={tx(m2)}$', 'A1', (sp.Abs(z1), m1), (sp.Abs(z2), m2)).step(f'$z={a1}$', 'A1').step(f'$w={a2}$', 'A1')
        A.note('Sketch each number on an Argand diagram first. The quadrant decides the argument, not the calculator-style inverse tangent alone.')
        t = norm(t1 - t2)
        B = q.part('<p>Hence find $\\dfrac{z}{w}$ in the form $r\\mathrm{e}^{\\mathrm{i}\\theta}$, where $r>' + S('0') + '$ and $-\\pi<\\theta\\leq\\pi$.</p>', 2)
        mm = sp.radsimp(m1/m2)
        need(t != 0)
        B.ans('value', mm*sp.exp(I*pi*t), CIS(mm, t*pi)).step('divides the moduli and subtracts the arguments', '(M1)').step(f'${CIS(mm, t*pi)}$', 'A1', (sp.re(z1/z2), mm*sp.cos(t*pi)))
        B.slip(mm*sp.exp(I*pi*(t1+t2)), 'You added the arguments. Dividing means subtracting them.').note('Divide the moduli, subtract the arguments, then add or subtract 2π if the angle is outside the range asked for.')
        N = sp.Integer(2*t.q)/sp.gcd(t.p, 2*t.q)
        what = r.choice(['positive', 'real'])
        K = N if what == 'positive' else sp.Integer(t.q)
        D = q.part('<p>Find the smallest positive integer $n$ for which $\\left(\\dfrac{z}{w}\\right)^n$ is ' + ('a positive real number' if what == 'positive' else 'a real number') + '.</p>', 2).ans('value', K)
        D.step('the argument $n\\theta$ must be a multiple of $' + ('2\\pi' if what == 'positive' else '\\pi') + '$', '(M1)').step(f'$n={K}$', 'A1')
        if N != t.q:
            D.slip(N if what == 'real' else sp.Integer(t.q), 'Positive real numbers have argument 0. Negative real numbers have argument π, so check which ones the question allows.')
        D.note('Real means the argument is a multiple of π. Positive real means a multiple of 2π.')
        q.what = what
    elif route == 'power':
        t, m, z, s = pick()
        N = r.int(4, 9)
        need(m**2 <= 8 and m**(2*N) <= 2**24)
        w = sp.expand(m**N*(sp.cos(N*t*pi) + I*sp.sin(N*t*pi)))
        ws = lin([(sp.re(w), ''), (sp.im(w), r'\mathrm{i}')]).replace(r'}\mathrm{i}', r'}\,\mathrm{i}')
        A = q.part(f'<p>Express ${q.g("z", z, s)}$ in the form $r\\mathrm{{e}}^{{\\mathrm{{i}}\\theta}}$, where $r>{S("0")}$ and $-\\pi<\\theta\\leq\\pi$.</p>', 2).ans('value', z, CIS(m, t*pi))
        A.step(f'$r={tx(m)}$', 'A1', (sp.Abs(z), m)).step(f'${CIS(m, t*pi)}$', 'A1').note('Find the modulus with Pythagoras, then use a sketch to choose the quadrant of the argument.')
        B = q.part(f'<p>Hence find $\\left({q.g("z", z, s)}\\right)^{{{q.g("n", N)}}}$ in the form $a+b\\mathrm{{i}}$, where $a,\\,b\\in\\mathbb{{R}}$.</p>', 4).ans('value', w, ws)
        B.step('attempt to use De Moivre’s theorem', 'M1').step(f'modulus is ${tx(m**N)}$', 'A1', (m**N, sp.Abs(w))).step(f'argument is ${tx(N*t*pi)}$, which is equivalent to ${tx(norm(N*t)*pi)}$', 'A1', (sp.cos(N*t*pi), sp.cos(norm(N*t)*pi))).step(f'${ws}$', 'A1')
        B.slip(sp.expand(m*N*(sp.cos(N*t*pi) + I*sp.sin(N*t*pi))), 'You multiplied the modulus by n. It has to be raised to the power n.').slip(sp.conjugate(w) if sp.im(w) != 0 else -w, 'Check the final angle on the unit circle.')
        B.note('Raise the modulus to the power and multiply the argument. Reduce the angle by multiples of 2π before finding the sine and cosine.')
        nn = min((i for i in range(1, 40) if (2*i*t).is_integer and (2*i*t) % 2 == 1), default=None)
        need(nn)
        D = q.part(f'<p>Find the smallest positive integer $k$ for which $\\left({q.g("z", z, s)}\\right)^k$ is purely imaginary.</p>', 2).ans('value', sp.Integer(nn))
        D.step('the argument must be an odd multiple of $\\frac{\\pi}{2}$', '(M1)').step(f'$k={nn}$', 'A1').note('Purely imaginary numbers lie on the vertical axis, so the argument is π/2 plus a multiple of π.')
    else:
        N = r.choice([3, 4])
        rho, t = r.int(1, 3), r.choice([R(1, 2), -R(1, 2), sp.Integer(1), R(1, 3), R(2, 3), R(1, 4), R(3, 4), -R(1, 3), R(1, 6), R(5, 6)])
        M = sp.Integer(rho)**N
        w = sp.expand(M*(sp.cos(t*pi) + I*sp.sin(t*pi)))
        ws = lin([(sp.re(w), ''), (sp.im(w), r'\mathrm{i}')]).replace(r'}\mathrm{i}', r'}\,\mathrm{i}')
        th = [norm((t + 2*i)/N) for i in range(N)]
        th.sort()
        sols = [rho*sp.exp(I*pi*a) for a in th]
        stx = r',\;'.join(CIS(rho, a*pi) for a in th)
        A = q.part(f'<p>Solve the equation $z^{{{q.g("n", N)}}}={q.g("w", w, ws)}$, giving your answers in the form $r\\mathrm{{e}}^{{\\mathrm{{i}}\\theta}}$, where $r>{S("0")}$ and $-\\pi<\\theta\\leq\\pi$.</p>', 5).ans('set', sols, stx)
        A.step(f'${ws}={CIS(M, t*pi)}$', 'A1', (sp.re(w), M*sp.cos(t*pi)), (sp.im(w), M*sp.sin(t*pi))).step('attempt to use De Moivre’s theorem to find a root', 'M1').step(f'modulus of each root is ${rho}$', 'A1', (rho**N, M))
        A.step(f'arguments differ by $\\frac{{2\\pi}}{{{N}}}$', '(M1)').step(f'$z={stx}$', 'A1')
        A.slip([rho*sp.exp(I*pi*(t/N + R(i, N))) for i in range(N)], 'The arguments of the roots differ by 2π/n, not π/n.')
        A.note('Write the right-hand side in polar form, take the nth root of the modulus, divide the argument by n, then keep adding 2π/n until you have n roots.')
        ar = R(N, 2)*rho**2*sp.sin(2*pi/N)
        shape = {3: 'triangle', 4: 'square'}[N]
        kind = r.choice(['area', 'side'])
        if kind == 'area':
            B = q.part(f'<p>The solutions are represented by the vertices of a {shape} on an Argand diagram. Find the area of this {shape}.</p>', 3).ans('value', ar)
            B.step(f'uses triangles with two sides of length ${rho}$ and angle $\\frac{{2\\pi}}{{{N}}}$', '(M1)').step(rf'${N}\times\frac{{1}}{{2}}\times {rho}^2\sin\left(\frac{{2\pi}}{{{N}}}\right)$', '(A1)').step(f'$={tx(ar)}$', 'A1')
            B.slip(ar/N, 'That is the area of one of the triangles. There are n of them.')
        else:
            sd = sp.sqrt(rho**2*(2 - 2*sp.cos(2*pi/N)))
            B = q.part(f'<p>The solutions are represented by the vertices of a {shape} on an Argand diagram. Find the perimeter of this {shape}.</p>', 3).ans('value', sp.simplify(N*sd))
            B.step(f'uses a triangle with two sides of length ${rho}$ and angle $\\frac{{2\\pi}}{{{N}}}$', '(M1)').step(f'side length is ${tx(sp.simplify(sd))}$', '(A1)').step(f'perimeter $={tx(sp.simplify(N*sd))}$', 'A1').slip(sp.simplify(sd), 'That is the length of one side. The question asks for the perimeter.')
        B.note('The nth roots are equally spaced on a circle centred at the origin, so they make a regular polygon. Split it into triangles from the centre.')
        q.kind = kind


@family('alg.systems', 'Systems of linear equations', {'infinite_solutions': ['AHL1.16'], 'curve_fit': ['AHL1.16', 'SL5.3', 'SL2.4'], 'word_problem': ['AHL1.16']}, (1,), 'A', {'infinite_solutions': 4, 'curve_fit': 2, 'word_problem': 2})
def systems(q, r, route):
    X, Y, Z = sp.symbols('x y z')
    eq = lambda row, rhs=None: lin(list(zip(row, 'xyz'))) + ('' if rhs is None else f'={tx(rhs)}')
    if route == 'infinite_solutions':
        r1, r2 = [r.nz(1, 2)] + [r.nz(-4, 4) for _ in 'yz'], [r.nz(-3, 3) for _ in 'xyz']
        p, s = r.nz(-3, 3), r.choice([1, 1, -1, 2])
        sol = [r.int(-4, 4) for _ in 'xyz']
        d = [r1[1]*r2[2]-r1[2]*r2[1], r1[2]*r2[0]-r1[0]*r2[2], r1[0]*r2[1]-r1[1]*r2[0]]
        need(all(d) and sp.gcd_list(d) == 1 and max(map(abs, d)) < 12)
        r3 = [p*u + s*v for u, v in zip(r1, r2)]
        b1, b2 = [sum(u*v for u, v in zip(row, sol)) for row in (r1, r2)]
        A0, B0 = r3[2], p*b1 + s*b2
        need(all(r3) and max(map(abs, r3)) < 14 and abs(B0) < 40 and b1 and b2 and B0 and A0 not in (1, -1))
        q.stem = (f'<p>Consider the system of equations</p><p class="eq">${q.g("e1", r1[0]*X+r1[1]*Y+r1[2]*Z, eq(r1))}={q.g("b1", b1)}$</p>'
                  f'<p class="eq">${q.g("e2", r2[0]*X+r2[1]*Y+r2[2]*Z, eq(r2))}={q.g("b2", b2)}$</p><p class="eq">${q.g("e3", r3[0]*X+r3[1]*Y, eq(r3[:2]))}+az=b$</p><p>where $a,\\,b\\in\\mathbb{{R}}$.</p>')
        A = q.part('<p>Find the value of $a$ for which the system does not have a unique solution.</p>', 4).ans('value', sp.Integer(A0), f'a={A0}')
        A.step('attempt to eliminate one variable, or to write the third equation in terms of the other two', 'M1')
        A.step(f'compares the coefficients of $x$ and $y$: ${lin([(r1[0], "p"), (r2[0], "q")])}={r3[0]}$ and ${lin([(r1[1], "p"), (r2[1], "q")])}={r3[1]}$', 'A1', (r1[0]*p + r2[0]*s, r3[0]), (r1[1]*p + r2[1]*s, r3[1]))
        A.step(f'$p={p}$, $q={s}$', 'A1').step(f'$a={A0}$', 'A1', (p*r1[2]+s*r2[2], A0))
        A.alt('determinant')
        k0 = sp.expand(sp.Matrix([r1, r2, [r3[0], r3[1], a_]]).det())
        A.step('attempt to set the determinant of the coefficients equal to zero', 'M1').step(f'determinant is ${tx(k0)}$', 'A1A1', (k0.subs(a_, A0), 0)).step(f'$a={A0}$', 'A1')
        A.note('No unique solution means the left-hand side of one equation is a combination of the other two. Eliminate the same variable twice and compare.')
        B = q.part('<p>For this value of $a$, find the value of $b$ for which the system has infinitely many solutions.</p>', 1).ans('value', sp.Integer(B0), f'b={B0}').step(f'$b={B0}$', 'A1', (p*b1+s*b2, B0))
        B.note('For infinitely many solutions the right-hand sides must follow the same combination as the left-hand sides.')
        z0 = next(([sp.Integer(sol[i] + t*d[i]) for i in range(3)] for t in range(-9, 10) if sol[2] + t*d[2] == 0), None) or [sp.Integer(v) for v in sol]
        D = q.part('<p>For these values of $a$ and $b$, find the general solution of the system in the form of a vector equation of a line.</p>', 4)
        lt = rf'\begin{{pmatrix}}x\\y\\z\end{{pmatrix}}={tx(z0)}+\lambda{tx(tuple(d))}'
        D.ans('line', (tuple(z0), tuple(d)), lt)
        D.step('attempt to eliminate one variable from the first two equations', 'M1').step(f'a direction is ${tx(tuple(d))}$', 'A1', (sum(u*v for u, v in zip(r1, d)), 0), (sum(u*v for u, v in zip(r2, d)), 0)).step(f'one solution is $({z0[0]},\\,{z0[1]},\\,{z0[2]})$', 'A1').step(f'${lt}$', 'A1')
        D.note('Let one variable equal λ and solve for the other two, or use the vector product of two normals for the direction and find any one point.')
    elif route == 'curve_fit':
        a, b, c = r.nz(-3, 3), r.nz(-6, 6), r.nz(-7, 7)
        deg = r.choice([2, 3])
        f = a*x**3 + b*x + c if deg == 3 else a*x**2 + b*x + c
        ft = f'ax^{{{q.g("deg", deg)}}}+bx+c'
        p1, p2, p3 = r.nz(-2, 3), r.nz(-2, 3), r.nz(-2, 2)
        need(p1 != p2 and max(abs(f.subs(x, v)) for v in (p1, p2)) < 60)
        rows = [[p1**deg, p1, 1], [p2**deg, p2, 1], [deg*p3**(deg-1), 1, 0]]
        det = sp.Matrix(rows).det()
        need(det != 0)
        gr = sp.diff(f, x).subs(x, p3)
        q.stem = (f'<p>The function $f$ is defined by $f(x)={ft}$, where $a,\\,b,\\,c\\in\\mathbb{{R}}$ and $a\\neq {S("0")}$.</p>'
                  f'<p>The graph of $f$ passes through the points $({q.g("x1", p1)},\\,{q.g("y1", f.subs(x, p1))})$ and $({q.g("x2", p2)},\\,{q.g("y2", f.subs(x, p2))})$. The gradient of the graph at the point where $x={q.g("x3", p3)}$ is ${q.g("m", gr)}$.</p>')
        A = q.part('<p>Find the value of $a$, the value of $b$ and the value of $c$.</p>', 6)
        at = f'a={a},\\;b={b},\\;c={c}'
        A.ans('tuple', (sp.Integer(a), sp.Integer(b), sp.Integer(c)), at, names=('a', 'b', 'c'))
        e3 = lambda row, v: lin(list(zip(row, 'abc'))) + f'={v}'
        A.step('attempt to substitute one of the points into $f(x)$', '(M1)').step(f'${e3(rows[0], f.subs(x, p1))}$ and ${e3(rows[1], f.subs(x, p2))}$', 'A1').step(f"$f'(x)={'3ax^2+b' if deg == 3 else '2ax+b'}$", '(A1)').step(f'${e3(rows[2], gr)}$', 'A1').step('attempt to solve the three equations', 'M1').step(f'${at}$', 'A1')
        A.note('Each piece of information gives one equation. A gradient gives an equation in f′(x), not in f(x). Subtract the two point equations to remove c.')
    else:
        things, unit, who = r.choice([(('adult tickets', 'child tickets', 'senior tickets'), 'dollars', ('Family A', 'Family B', 'Family C')), (('notebooks', 'pens', 'folders'), 'dollars', ('Ana', 'Ben', 'Chloe')),
                                 (('coffees', 'sandwiches', 'cakes'), 'euros', ('Group A', 'Group B', 'Group C')), (('kilograms of apples', 'kilograms of pears', 'kilograms of plums'), 'dollars', ('Dina', 'Emil', 'Farah'))])
        sol = [r.int(2, 14) for _ in range(3)]
        rows = [[r.int(1, 5) for _ in range(3)] for _ in range(3)]
        rows[r.int(0, 2)][r.int(0, 2)] = 0
        M = sp.Matrix(rows)
        need(len(set(sol)) == 3 and 0 < abs(M.det()) < 30)
        tot = [sum(u*v for u, v in zip(row, sol)) for row in rows]
        verb = 'buys'
        sing = {'adult tickets': 'adult ticket', 'child tickets': 'child ticket', 'senior tickets': 'senior ticket', 'notebooks': 'notebook', 'pens': 'pen', 'folders': 'folder', 'coffees': 'coffee', 'sandwiches': 'sandwich', 'cakes': 'cake'}
        nm = lambda c, t: sing.get(t, t.replace('kilograms', 'kilogram')) if c == 1 else t
        def line(i):
            parts = [f'${q.g(f"m{i}{j}", rows[i][j])}$ {nm(rows[i][j], things[j])}' for j in range(3) if rows[i][j]]
            return f'{who[i]} {verb} ' + ', '.join(parts[:-1]) + ' and ' + parts[-1] + f' for ${q.g(f"t{i}", tot[i])}$ {unit}.'
        names = [t.split(' of ')[-1] for t in things]
        q.stem = '<p>' + ' '.join(line(i) for i in range(3)) + '</p>'
        ones = [('one ' + sing.get(t, 'kilogram of ' + t.split(' of ')[-1])) for t in things]
        q.stem += f'<p>Let $x$, $y$ and $z$ be the cost, in {unit}, of {ones[0]}, {ones[1]} and {ones[2]} respectively.</p>'
        A = q.part('<p>Write down three equations in $x$, $y$ and $z$.</p>', 2).proof()
        A.step(f'${eq(rows[0], tot[0])}$ &nbsp; ${eq(rows[1], tot[1])}$ &nbsp; ${eq(rows[2], tot[2])}$', 'A1A1').step('<i>Award <b>A1</b> for any two correct equations and <b>A1</b> for the third.</i>')
        A.note('Write one equation for each sentence and keep the variables in the same order in every equation.')
        B = q.part('<p>Find the value of $x$, the value of $y$ and the value of $z$.</p>', 4)
        at = f'x={sol[0]},\\;y={sol[1]},\\;z={sol[2]}'
        B.ans('tuple', tuple(map(sp.Integer, sol)), at, names=('x', 'y', 'z')).step('attempt to eliminate one variable', 'M1').step('two correct equations in the same two variables', 'A1').step('attempt to solve these two equations', 'M1').step(f'${at}$', 'A1', *[(sum(u*v for u, v in zip(row, sol)), t) for row, t in zip(rows, tot)])
        B.note('Eliminate the same variable from two different pairs of equations. Check the solution in the equation you used least.')


MONEY = ['Ana', 'Bilal', 'Clara', 'Deniz', 'Elif', 'Farid', 'Greta', 'Hugo', 'Ines', 'Jonas', 'Kaya', 'Lena', 'Mateo', 'Nadia']


@family('alg.finance', 'Interest, depreciation and growth', {'compound': ['SL1.4', 'SL1.3'], 'deposits': ['SL1.3', 'SL1.4'], 'depreciation': ['SL1.4', 'SL2.10'], 'standard_form': ['SL1.1', 'SL1.5', 'SL1.3']},
        (2,), 'A', {'compound': 2, 'deposits': 4, 'depreciation': 3, 'standard_form': 2})
def finance(q, r, route):
    F_ = lambda v: mp.mpf(str(v))
    T = lambda v: thousands(str(v))
    if route == 'compound':
        who, P, rt = r.choice(MONEY), r.int(12, 180)*100, r.int(15, 64)/10
        word, m = r.choice([('quarterly', 4), ('monthly', 12), ('half-yearly', 2)])
        yrs = r.int(3, 12)
        i = F_(rt)/(100*m)
        need(rt != int(rt) or True)
        V = P*(1+i)**(m*yrs)
        tgt = int(round(P*r.uniform(1.5, 2.6), -3 if P > 5000 else -2))
        k_ = mp.log(F_(tgt)/P)/mp.log(1+i)
        K = int(mp.ceil(k_))
        need(abs(k_ - mp.nint(k_)) > .02 and K > m*yrs and m > 1)
        q.stem = f'<p>{who} invests ${q.g("P", P, T(P))}$ dollars in an account that pays a nominal annual interest rate of ${q.g("rate", str(rt))}\\%$, compounded {word}.</p>'
        A = q.part(f'<p>Find the value of the investment after ${q.g("yrs", yrs)}$ years.</p>', 3).ans('value', V, sf=True)
        A.step('attempt to use the compound interest formula, or the finance app', '(M1)').step(rf'${T(P)}\left(1+\frac{{{rt}}}{{100\times {m}}}\right)^{{{m}\times {yrs}}}$', '(A1)').step(f'$={approx(V)}$ (dollars)', 'A1')
        A.slip(P*(1+F_(rt)/100)**yrs, 'You compounded once a year. Divide the rate by the number of periods per year, and multiply the years by it.').slip(P*(1+i)**yrs, 'You used the number of years as the number of compounding periods.')
        A.note('Rate per period = annual rate ÷ periods per year. Number of periods = years × periods per year.', 'Finance → Compound interest: N = number of periods, rI = annual rate, PV negative, PMT = 0, P/Y and C/Y as compounded.')
        unit = {4: 'quarters', 12: 'months', 2: 'half-years'}[m]
        B = q.part(f'<p>Find the least number of complete {unit} needed for the value of the investment to exceed ${q.g("goal", tgt, T(tgt))}$ dollars.</p>', 3).ans('value', sp.Integer(K))
        B.step(rf'${T(P)}\left(1+\frac{{{rt}}}{{100\times {m}}}\right)^n>{T(tgt)}$', '(M1)').step(f'$n>{dots(k_)}$', '(A1)', (P*(1+i)**k_, tgt)).step(f'$n={K}$', 'A1').slip(sp.Integer(K-1), 'You rounded down. After that many periods the target has not been reached yet.')
        B.note('Solve the equation, then round up, because the target must be passed.', 'Finance → solve for N, or graph the value and use the intersection.')
    elif route == 'deposits':
        who, D, rt = r.choice(MONEY), r.int(5, 60)*100, r.int(20, 65)/10
        g_ = 1 + F_(rt)/100
        nn, tgt = r.int(5, 15), None
        S_ = lambda m: D*g_*(g_**m - 1)/(g_ - 1)
        tgt = int(round(float(S_(r.int(18, 30))), -3))
        k_ = mp.log(1 + F_(tgt)*(g_-1)/(D*g_))/mp.log(g_)
        K = int(mp.ceil(k_))
        need(abs(k_ - mp.nint(k_)) > .02 and tgt > S_(K-1) + D)
        gs = str(mp.nstr(g_, 6))
        q.stem = f'<p>At the start of each year, {who} pays ${q.g("D", D, T(D))}$ dollars into a savings account. The account pays interest at a rate of ${q.g("rate", str(rt))}\\%$ per year, compounded annually and added at the end of each year.</p>'
        A = q.part(f'<p>Show that the amount in the account at the end of the second year is ${T(D)}\\left({q.g("g", gs)}+{q.g("g", gs)}^{S("2")}\\right)$ dollars.</p>'.replace(f'${T(D)}', f'${q.g("D", D, T(D))}', 1), 2).proof()
        A.step(rf'the first payment earns interest twice: ${T(D)}\times {gs}^2$', 'M1').step(rf'the second payment earns interest once: ${T(D)}\times {gs}$', 'A1').step(rf'total is ${T(D)}\left({gs}+{gs}^2\right)$', 'AG')
        A.note('Follow each payment separately. A payment made at the start of a year earns that year’s interest too.')
        V = S_(nn)
        B = q.part(f'<p>Find the amount in the account at the end of year ${q.g("n", nn)}$.</p>', 3).ans('value', V, sf=True)
        B.step(f'recognises a geometric series with first term ${T(D)}\\times {gs}$ and common ratio ${gs}$', '(M1)').step(rf'$\frac{{{T(D)}\times {gs}\left({gs}^{{{nn}}}-1\right)}}{{{gs}-1}}$', '(A1)').step(f'$={approx(V)}$ (dollars)', 'A1')
        B.slip(V/g_, 'Your first term is the payment without interest. Every payment earns at least one year of interest.').slip(D*g_**nn, 'That is only what the first payment grows to. Add all the payments.')
        B.note('List the first term, the ratio and the number of terms before using the sum formula.', 'Finance → N = years, PMT = −payment, PV = 0, payments at the beginning; or Sequences → sum of terms.')
        E = q.part(f'<p>Find the number of complete years after which the amount in the account first exceeds ${q.g("goal", tgt, T(tgt))}$ dollars.</p>', 3).ans('value', sp.Integer(K))
        E.step(f'attempt to find when the sum of $n$ terms exceeds ${T(tgt)}$, using a graph, a table or logarithms', '(M1)').step(f'$n>{dots(k_)}$', '(A1)', (S_(k_), tgt)).step(f'$n={K}$', 'A1').slip(sp.Integer(K-1), 'You rounded down. The target has not been passed at the end of that year.')
        E.note('Solve for n, then round up. Check the values for n and n − 1.', 'Use the solver, or a table of the sum with step 1.')
    elif route == 'depreciation':
        what = r.choice(['car', 'machine', 'boat', 'tractor', 'delivery van'])
        P, d = r.int(18, 90)*1000, r.int(80, 240)/10
        q1 = 1 - F_(d)/100
        yrs = r.int(3, 8)
        V = P*q1**yrs
        W0, up = r.int(3, 12)*1000, r.int(15, 60)/10
        need(W0 < P*.45)
        g_ = 1 + F_(up)/100
        t_ = mp.log(F_(P)/W0)/mp.log(g_/q1)
        need(t_ > 2)
        q.stem = f'<p>A {what} is bought for ${q.g("P", P, T(P))}$ dollars. Its value decreases by ${q.g("d", str(d))}\\%$ each year.</p>'
        A = q.part(f'<p>Find the value of the {what} after ${q.g("yrs", yrs)}$ years.</p>', 3).ans('value', V, sf=True)
        A.step(f'multiplier is ${mp.nstr(q1, 6)}$', '(A1)', (q1, 1 - F_(d)/100)).step(rf'${T(P)}\times {mp.nstr(q1, 6)}^{{{yrs}}}$', '(M1)').step(f'$={approx(V)}$ (dollars)', 'A1')
        A.slip(P*(1 - F_(d)*yrs/100), 'You took the same amount off every year. The percentage is taken from the current value each time.').slip(P*(F_(d)/100)**yrs, 'You used the percentage lost as the multiplier. Use 1 minus it.')
        A.note('A decrease of d% means multiplying by 1 − d/100 each year.')
        B = q.part(f'<p>On the day the {what} is bought, ${q.g("W", W0, T(W0))}$ dollars is invested in a fund whose value increases by ${q.g("up", str(up))}\\%$ each year. Find the time, in years, after which the value of the fund equals the value of the {what}.</p>', 4).ans('value', t_, sf=True)
        B.step(rf'${T(W0)}\times {mp.nstr(g_, 6)}^t={T(P)}\times {mp.nstr(q1, 6)}^t$', 'M1A1', (W0*g_**t_, P*q1**t_)).step('attempt to solve, using a graph or logarithms', '(M1)').step(f'$t={approx(t_)}$ (years)', 'A1')
        B.note('Write both values as functions of t, set them equal and solve. A sketch of the two curves shows there is only one solution.', 'Grapher: enter both functions and use Find → Intersection.')
    else:
        N0, e0 = r.int(12, 95)/10, r.int(3, 5)
        mins = r.int(18, 55)
        hrs = r.int(4, 9)
        th = [('bacteria', 'A culture'), ('yeast cells', 'A sample'), ('algae cells', 'A tank')]
        w, c = r.choice(th)
        V = F_(N0)*10**e0*mp.mpf(2)**(mp.mpf(60*hrs)/mins)
        e1 = int(mp.floor(mp.log10(V)))
        man = V/mp.mpf(10)**e1
        need(1.005 < man < 9.99)
        goal = e1 + r.choice([1, 2, 3])
        t_ = mins*mp.log(mp.mpf(10)**goal/(F_(N0)*10**e0))/mp.log(2)
        q.stem = f'<p>{c} initially contains ${q.g("N0", sp.Rational(str(N0))*10**e0, f"{N0}{chr(92)}times 10^{{{e0}}}")}$ {w}. The number of {w} doubles every ${q.g("mins", mins)}$ minutes.</p>'
        A = q.part(f'<p>Find the number of {w} after ${q.g("hrs", hrs)}$ hours. Give your answer in the form $a\\times {S("10")}^k$, where ${S("1")}\\leq a<{S("10")}$ and $k\\in\\mathbb{{Z}}$.</p>', 4)
        at = f'{sf3(man)}\\times 10^{{{e1}}}'
        A.ans('value', V, at, sf=True).step(rf'number of doublings is $\frac{{{hrs}\times 60}}{{{mins}}}={dots(mp.mpf(60*hrs)/mins)}$', '(A1)' if (60*hrs) % mins else '(A1)').step(rf'${N0}\times 10^{{{e0}}}\times 2^{{\frac{{{60*hrs}}}{{{mins}}}}}$', '(M1)').step(f'$={at}$', 'A1A1').step('<i>Award <b>A1</b> for $a$ and <b>A1</b> for $k$.</i>')
        A.slip(F_(N0)*10**e0*mp.mpf(2)**hrs, 'You doubled once per hour. Work out how many doubling periods fit into the time.')
        A.note('Number of doublings = total time ÷ doubling time, in the same units. Never write calculator notation such as 2.1E7 in the exam.')
        B = q.part(f'<p>Find the time, in minutes, that it takes for the number of {w} to reach ${S("10")}^{{{q.g("goal", goal)}}}$.</p>', 3).ans('value', t_, sf=True)
        B.step(rf'${N0}\times 10^{{{e0}}}\times 2^{{\frac{{t}}{{{mins}}}}}=10^{{{goal}}}$', 'M1').step(rf'$\frac{{t}}{{{mins}}}={dots(t_/mins)}$', '(A1)').step(f'$t={approx(t_)}$ (minutes)', 'A1')
        B.slip(t_/mins, 'That is the number of doublings. Multiply by the doubling time.').slip(t_/60, 'That is the time in hours. The question asks for minutes.')
        B.note('Set up the equation with t/(doubling time) as the power of 2, then solve with logarithms or the solver.', 'Equations → solver, with a sensible search interval.')
