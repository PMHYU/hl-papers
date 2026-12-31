import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root, thousands
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_geometry import V, co, col, plane, norm, deg, DEG, posn, prim
from .e_statistics import back, F_
from .i_calculator import vec, dstr, TH, plane_given

R, pi, E = sp.Rational, sp.pi, sp.E
x, y, n, k, u_ = sp.symbols('x y n k u')
LT, GT = '&lt;', '&gt;'
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
C_ = lambda a, b: rf'\binom{{{a}}}{{{b}}}'
eq0 = lambda a, b: tx(sp.sympify(a) - b)


@family('alg.binomial_calc', 'Binomial theorem with a calculator', {'one_term': ['SL1.9'], 'approximate': ['SL1.9', 'SL1.1'], 'find_both': ['SL1.9', 'SL2.10']}, (2,), 'A', {'one_term': 3, 'approximate': 2, 'find_both': 4}, points='')
def binomial_calc(q, r, route):
    if route == 'one_term':
        a, b, N = r.int(2, 5), r.nz(-5, 5, (1, -1)), r.int(7, 11)
        e1, e2 = r.choice([(2, 1), (3, 1), (1, 1), (1, 2), (3, 2)])
        ks = [j for j in range(2, N-1) if e1*(N-j) - e2*j not in (1,)]
        j = r.choice(ks)
        m = e1*(N-j) - e2*j
        c = sp.binomial(N, j)*sp.Integer(a)**(N-j)*sp.Integer(b)**j
        need(abs(c) < 10**8)
        X = lambda p: 'x' if p == 1 else f'x^{{{p}}}'
        base = f'{a}{X(e1)}{"+" if b > 0 else "-"}{fr(abs(b), X(e2))}'
        q.stem = T(r'<p>Consider the expansion of $\left(§\right)^{§}$, where $x\neq 0$.</p>', q.g('base', a*x**e1 + sp.Integer(b)/x**e2, base), q.g('N', N))
        P = q.part('<p>Write down the number of terms in this expansion.</p>', 1).ans('value', sp.Integer(N+1)).step(f'${N+1}$', 'A1').slip(sp.Integer(N), 'The powers go from 0 to n, so there is one more term than n.').note('An expansion of a power n has n + 1 terms.')
        ask = '<p>Find the constant term.</p>' if m == 0 else T('<p>Find the coefficient of $§$.</p>', q.g('xm', x**m, f'x^{{{m}}}'))
        P = q.part(ask, 5).ans('value', c, TH(c))
        P.step(rf'attempt to use the general term ${C_(N, "r")}\left({a}{X(e1)}\right)^{{{N}-r}}\left({fr(b, X(e2)) if b > 0 else "-" + fr(abs(b), X(e2))}\right)^r$', 'M1').step(rf'power of $x$: ${lin([(e1*N, ""), (-(e1+e2), "r")])}={m}$', 'M1', (e1*N - (e1+e2)*j, m)).step(f'$r={j}$', 'A1').step(rf'${C_(N, j)}\times {a}^{{{N-j}}}\times {b if b > 0 else f"({b})"}^{{{j}}}$', '(A1)', (sp.binomial(N, j)*sp.Integer(a)**(N-j)*sp.Integer(b)**j, c)).step(f'${TH(c)}$', 'A1')
        P.slip(sp.binomial(N, j), 'You left out the powers of the numbers in the bracket.').slip(-c, 'Check the sign: a negative number to an odd power is negative.').note('Write the general term, collect the powers of x and set the total power equal to the one you need. Then include the powers of both numbers.')
    elif route == 'approximate':
        a, N = r.nz(-5, 6, (1, -1)), r.int(5, 11)
        h = r.choice(['0.01', '0.02', '0.005', '0.03', '0.015', '0.004', '0.002', '0.025'])
        need(abs(a)*R(h)*N <= R(7, 5) and abs(a)*R(h) < R(1, 8))
        H = R(h)
        v = 1 + a*H
        c1, c2 = sp.Integer(N*a), sp.Integer(sp.binomial(N, 2)*a*a)
        q.stem = ''
        P = q.part(T('<p>Expand $\\left(§\\right)^{§}$ in ascending powers of $x$, up to and including the term in $x^2$.</p>', q.g('base', 1 + a*x, lin([(1, ''), (a, 'x')])), q.g('N', N)), 3).ans('expr', 1 + c1*x + c2*x**2, lin([(1, ''), (c1, 'x'), (c2, 'x^2')]))
        P.step('attempt to use the binomial theorem', '(M1)').step(f'${lin([(1, ""), (c1, "x"), (c2, "x^2")])}$', 'A1A1').step('<i>Award <b>A1</b> for the term in $x$ and <b>A1</b> for the term in $x^2$. Ignore further terms.</i>').slip(1 + c1*x + sp.binomial(N, 2)*a*x**2, 'In the third term you must square the coefficient of x as well.').note('Put brackets round the whole second term before you square it.')
        ap = 1 + c1*H + c2*H**2
        P = q.part(T('<p>By substituting a suitable value of $x$, use your expansion to find an approximate value of $§^{§}$. Write down every digit of the value that your expansion gives.</p>', q.g('v', dstr(v)), q.g('N', N)), 2).ans('value', ap, dstr(ap)).step(f'$x={h}$', '(M1)').step(f'${dstr(ap)}$', 'A1').note('Set the bracket equal to the given number to find x. Then substitute into the three terms.')
        tv = F_(v)**N
        er = abs(F_(ap) - tv)/tv*100
        need(er > mp.mpf('0.0005'))
        P = q.part('<p>Find the percentage error in this approximation.</p>', 2).ans('value', er, sf3(er) + r'\%', sf=True).step(rf'$\left|\frac{{{dstr(ap)}-{dots(tv, 9)}}}{{{dots(tv, 9)}}}\right|\times 100$', '(M1)').step(rf'${approx(er, chr(92) + "%")}$', 'A1').slip(er/100, 'Multiply by 100 to turn the error into a percentage.').note('Divide by the exact value, not by the approximation. Keep every digit, because the difference is small.')
    else:
        N = r.int(5, 14)
        a = r.choice([R(i, d) for d in (1, 2, 3, 4, 5) for i in range(1, 8) if math.gcd(i, d) == 1])*r.choice([1, 1, -1])
        c1, c2 = N*a, sp.binomial(N, 2)*a*a
        need(abs(a) != 1 and c1.q == 1 and c2.q <= 5 and abs(c1) <= 40 and c1 != 0)
        q.stem = T(r'<p>In the expansion of $(1+ax)^n$ in ascending powers of $x$, where $n\in\mathbb{Z}^+$, the coefficient of $x$ is $§$ and the coefficient of $x^2$ is $§$.</p>', q.g('c1', c1), q.g('c2', c2))
        P = q.part('<p>Find the value of $n$ and the value of $a$.</p>', 5).ans('tuple', (sp.Integer(N), a), f'n={N},\\;a={tx(a)}', names=('n', 'a'))
        P.step(f'$na={tx(c1)}$', 'A1', (N*a, c1)).step(rf'$\frac{{n(n-1)}}{{2}}\,a^2={tx(c2)}$', 'A1', (R(N*(N-1), 2)*a*a, c2)).step('attempt to eliminate one unknown', 'M1').step(rf'$\frac{{n-1}}{{2n}}={tx(c2/c1**2)}$', 'A1', (R(N-1, 2*N), c2/c1**2)).step(f'$n={N},\\;a={tx(a)}$', 'A1').note('Write the first two coefficients in terms of n and a. Divide the second equation by the square of the first, and a disappears.')
        c3 = sp.binomial(N, 3)*a**3
        P = q.part(T('<p>Hence find the coefficient of $x^3$.</p>'), 2).ans('value', c3).step(rf'${C_(N, 3)}\times\left({tx(a)}\right)^3$', '(M1)').step(f'$={tx(c3)}$', 'A1').slip(sp.binomial(N, 3)*a, 'Cube a as well.').note('The coefficient of x³ is nC3 multiplied by a³.')


@family('trig.solve_calc', 'Triangles, sectors and trigonometric equations', {'ambiguous': ['SL3.5', 'SL3.2'], 'equation': ['SL3.8', 'SL3.7', 'SL2.10'], 'wiper': ['SL3.4', 'SL2.10']}, (2,), 'A', {'ambiguous': 4, 'equation': 3, 'wiper': 2}, points='ABCDO')
def solve_calc(q, r, route):
    if route == 'ambiguous':
        A_, c, a = r.int(22, 62), r.int(8, 25), r.int(5, 22)
        s = c*mp.sin(mp.radians(A_))/a
        need(a < c - .5 and s < .97 and s > mp.sin(mp.radians(A_))*1.04)
        C1 = deg(mp.asin(s))
        C2 = 180 - C1
        need(C2 - C1 > 12)
        b1, b2 = [a*mp.sin(mp.radians(180 - A_ - C))/mp.sin(mp.radians(A_)) for C in (C1, C2)]
        q.stem = T('<p>In triangle $ABC$, $AB=§$ cm, $BC=§$ cm and $\\hat{A}=§^\\circ$. There are two possible triangles with these measurements.</p>', q.g('c', c), q.g('a', a), q.g('A', A_))
        P = q.part('<p>Find the two possible values of $\\hat{C}$.</p>', 4).ans('set', [C1, C2], rf'{sf3(C1)}^\circ,\;{sf3(C2)}^\circ', sf=True)
        P.step('attempt to use the sine rule', 'M1').step(rf'$\frac{{\sin\hat{{C}}}}{{{c}}}=\frac{{\sin {A_}^\circ}}{{{a}}}$', 'A1', (mp.sin(mp.radians(C1))/c, mp.sin(mp.radians(A_))/a)).step(rf'${sf3(C1)}^\circ,\;{sf3(C2)}^\circ$ &nbsp; $({dots(C1)}^\circ,\;{dots(C2)}^\circ)$', 'A1A1').note('The inverse sine gives only the acute angle. The other possible angle is 180° minus this one.')
        P = q.part('<p>Find the difference between the two possible lengths of $[AC]$.</p>', 3).ans('value', b1 - b2, sf=True, band=a*(mp.sin(mp.radians(180-A_-back(C1))) - mp.sin(mp.radians(180-A_-back(C2))))/mp.sin(mp.radians(A_)))
        P.step(r'attempt to find $AC$ in one of the triangles', '(M1)').step(f'${dots(b1)}$ and ${dots(b2)}$', '(A1)').step(f'difference $={approx(b1-b2)}$ (cm)', 'A1', (b1 - b2, 2*mp.sqrt(a*a - (c*mp.sin(mp.radians(A_)))**2))).note('Find angle B in each triangle first, then use the sine rule or the cosine rule for AC.')
    elif route == 'equation':
        a, b = r.int(2, 9), r.int(2, 9)
        w = r.choice([1, 2, 3])
        need(a != b)
        f = a*sp.sin(w*x) + b*sp.cos(w*x)
        fl = sp.lambdify(x, f, 'mpmath')
        M = mp.sqrt(a*a + b*b)
        d = r.int(-int(M) + 1, int(M) - 1)
        need(abs(d) < M - .3 and d not in (b, -b, 0))
        per = 2*mp.pi/w
        ph = mp.atan2(b, a)
        so = sorted(((v - ph)/w) % per for v in (mp.asin(d/M), mp.pi - mp.asin(d/M)))
        need(all(.03 < s < per - .03 for s in so) and so[1] - so[0] > .05)
        et = '2\\pi' if w == 1 else '\\pi' if w == 2 else fr('2\\pi', 3)
        q.stem = T('<p>Let $f(x)=§$, for $0\\leq x\\leq §$.</p>', q.g('f', f, lin([(a, rf'\sin {"" if w == 1 else w}x'), (b, rf'\cos {"" if w == 1 else w}x')])), q.g('e', 2*pi/w, et))
        P = q.part('<p>Find the maximum value of $f$.</p>', 2).ans('value', M, sf=True).step('attempt to use the maximum point of the graph', '(M1)').step(f'${approx(M)}$', 'A1').slip(mp.mpf(a+b), 'The two parts do not reach their greatest values at the same x.').note('Graph the function in radians and find the maximum point. The answer is the y-coordinate.', 'Settings → Angle measure → Radians. Then Grapher → Calculate → Maximum.')
        P = q.part(T('<p>Solve the equation $f(x)=§$.</p>', q.g('d', d)), 3).ans('set', so, rf'x={sf3(so[0])},\;x={sf3(so[1])}', sf=True).step(rf'attempt to find the points where the graph meets $y={d}$', '(M1)').step(rf'$x={sf3(so[0])},\;x={sf3(so[1])}$ &nbsp; $({dots(so[0])},\;{dots(so[1])})$', 'A1A1').note('Draw the horizontal line and find every intersection in the interval. The angle unit must be radians.', 'Grapher → add the line → Calculate → Intersection.')
        m = r.int(3, 12)
        P = q.part(T('<p>The domain of $f$ is now extended to $0\\leq x\\leq §$. Find the number of solutions of $f(x)=§$ in this domain.</p>', q.g('big', 2*pi*m/w, tx(2*pi*m/w)), q.g('d', d)), 2).ans('value', sp.Integer(2*m)).step(rf'recognises that the new domain contains ${m}$ periods of $f$', '(M1)').step(f'${2*m}$', 'A1').note('The graph repeats. Count the periods in the new interval and multiply by the number of solutions in one period.')
    else:
        L, b = r.int(45, 75), r.int(28, 55)
        need(L - b >= 8)
        s = L - b
        th = r.choice(['1.6', '1.7', '1.8', '1.9', '2.1', '2.2', '2.3', '2.4', '1.4', '1.5'])
        t = F_(R(th))
        pic = Plane(300, 170)
        a0, a1 = math.pi/2 + float(t)/2, math.pi/2 - float(t)/2
        pt = lambda ra, an: (ra*math.cos(an), ra*math.sin(an))
        pic.arc((0, 0), L, a1, a0).arc((0, 0), s, a1, a0).seg(pt(s, a0), pt(L, a0)).seg(pt(s, a1), pt(L, a1)).seg((0, 0), pt(s, a0), True).seg((0, 0), pt(s, a1), True)
        pic.text((0, 0), 'O', 0, 14).text(pt(L, a0), 'A', -10, 0).text(pt(L, a1), 'B', 10, 0).text(pt(s, a1), 'C', 11, 7).text(pt(s, a0), 'D', -11, 7)
        q.figure = pic.svg()
        q.stem = T('<p>A windscreen wiper, $[OA]$, turns about the point $O$ through an angle of $§$ radians. The rubber blade, $[AD]$, is $§$ cm long, where $D$ lies on $[OA]$ and $OA=§$ cm. The blade cleans the region $ABCD$ of the windscreen, where $AB$ and $CD$ are arcs of circles with centre $O$.</p>', q.g('t', th), q.g('b', b), q.g('L', L)) + '{FIG}'
        ar = t*(L*L - s*s)/2
        P = q.part('<p>Find the area of the region that is cleaned.</p>', 3).ans('value', ar, sf=True).step(f'$OD={s}$', '(A1)', (L - b, s)).step(rf'$\frac{{1}}{{2}}\times {L}^2\times {th}-\frac{{1}}{{2}}\times {s}^2\times {th}$', '(M1)', (ar, mp.mpf(L*L - s*s)*t/2)).step(rf'$={approx(ar)}\;(\text{{cm}}^2)$', 'A1').slip(t*b*b/2, 'The blade does not reach O. Subtract the small sector from the large one.').slip(t*L*L/2, 'That is the whole sector. The part nearest to O is not cleaned.').note('The region is a large sector minus a small sector with the same angle.')
        pe = t*(L + s) + 2*b
        P = q.part('<p>Find the perimeter of this region.</p>', 2).ans('value', pe, sf=True).step(rf'${L}\times {th}+{s}\times {th}+2\times {b}$', '(M1)').step(f'$={approx(pe)}$ (cm)', 'A1').slip(t*(L+s), 'Include the two straight sides as well as the arcs.').note('The perimeter has four pieces: two arcs and two straight lines.')
        big = int(round(float(ar)*r.uniform(1.08, 1.3), -1))
        tn = 2*mp.mpf(big)/(L*L - s*s)
        need(tn < 3.05 and big > ar + 15)
        P = q.part(T('<p>The angle is increased so that the wiper cleans an area of $§$ cm$^2$. Find the new angle, in radians.</p>', q.g('big', big, TH(big))), 2).ans('value', tn, sf=True).step(rf'$\frac{{1}}{{2}}\theta\left({L}^2-{s}^2\right)={TH(big)}$', '(M1)', (tn*(L*L-s*s)/2, big)).step(rf'$\theta={approx(tn)}$', 'A1').note('Only the angle changes. Keep both radii and solve for the angle.')


@family('func.practical_calc', 'Functions in practical problems', {'average_cost': ['SL2.8', 'SL2.10', 'SL2.4'], 'remainders': ['AHL2.12', 'SL2.10'], 'decibels': ['SL1.5', 'SL2.9', 'SL1.7']}, (2,), 'A', {'average_cost': 2, 'remainders': 3, 'decibels': 3}, points='')
def practical_calc(q, r, route):
    if route == 'average_cost':
        what = r.choice(['bicycles', 'tables', 'lamps', 'guitars', 'jackets', 'clocks', 'chairs'])
        F, v = r.int(8, 60)*100, r.int(12, 85)
        N = r.choice([40, 50, 80, 25, 60, 120])
        A0 = R(F, N) + v
        q.stem = T('<p>A factory makes §. When $n$ § are made, the average cost of each one, $C$ euros, is modelled by $C(n)=§+\\dfrac{§}{n}$, for $n\\in\\mathbb{Z}^+$.</p>', what, what, q.g('v', v), q.g('F', F, TH(F)))
        P = q.part(T('<p>Find the average cost when $§$ § are made.</p>', q.g('N', N), what), 2).ans('value', F_(A0), sf=True).step(rf'${v}+\frac{{{TH(F)}}}{{{N}}}$', '(M1)').step(f'$={approx(F_(A0))}$ (euros)', 'A1').note('Substitute the number that are made into the formula.')
        P = q.part(T('<p>Write down the equation of the horizontal asymptote of the graph of $C$, and interpret this asymptote in the context of the question.</p>'), 2).proof().step(f'$C={v}$ (accept $y={v}$)', 'A1').step(f'when a very large number are made, the average cost of each one approaches ${v}$ euros (but is always greater)', 'A1').note('An asymptote is a line, so write an equation. Then say what the cost does when a very large number are made.')
        lim = v + r.choice([5, 8, 10, 12, 15, 20])
        nn = R(F, lim - v)
        need(nn.q != 1)
        M = int(sp.floor(nn)) + 1
        P = q.part(T('<p>Find the least number of § that must be made for the average cost to be less than $§$ euros.</p>', what, q.g('lim', lim)), 3).ans('value', sp.Integer(M), TH(M)).step(rf'attempt to solve ${v}+\frac{{{TH(F)}}}{{n}}{LT}{lim}$', '(M1)').step(f'$n{GT}{dots(F_(nn))}$', '(A1)', (v + F/F_(nn), lim)).step(f'${TH(M)}$', 'A1').slip(sp.Integer(M-1), 'With this number the average cost is still too high. Round up.').note('Solve the equation first. The cost falls as n increases, so round up.')
    elif route == 'remainders':
        a, b, c = r.nz(-5, 5), r.nz(-9, 9), r.nz(-9, 9)
        p = x**3 + a*x**2 + b*x + c
        s, t = r.nz(-3, 3), r.nz(-3, 3)
        need(s != -t and s != t)
        r1, r2 = p.subs(x, s), p.subs(x, t)
        roots = [z for z in mp.polyroots([1, a, b, c], maxsteps=200, extraprec=200)]
        real = sorted(mp.re(z) for z in roots if abs(mp.im(z)) < 1e-12)
        need(len(real) == 1 or min(abs(real[0]-real[1]), abs(real[1]-real[2])) > .1)
        need(all(abs(z - mp.nint(z)) > .02 for z in real) and max(map(abs, real)) < 9)
        q.stem = T(r'<p>Let $p(x)=x^3+ax^2+bx§$, where $a,\,b\in\mathbb{R}$. When $p(x)$ is divided by $(x§)$ the remainder is $§$. When $p(x)$ is divided by $(x§)$ the remainder is $§$.</p>', q.g('c', c, signed(c)), q.g('s', -s, signed(-s)), q.g('r1', r1), q.g('t', -t, signed(-t)), q.g('r2', r2))
        P = q.part('<p>Find the value of $a$ and the value of $b$.</p>', 5).ans('tuple', (sp.Integer(a), sp.Integer(b)), f'a={a},\\;b={b}', names=('a', 'b'))
        E_ = lambda s, rr: f'{lin([(s*s, "a"), (s, "b")])}={tx(rr - s**3 - c)}'
        P.step(rf'attempt to use the remainder theorem: $p({s})={r1}$ or $p({t})={r2}$', 'M1').step(f'${E_(s, r1)}$', 'A1', (s*s*a + s*b, r1 - s**3 - c)).step(f'${E_(t, r2)}$', 'A1', (t*t*a + t*b, r2 - t**3 - c)).step('attempt to solve the two equations', '(M1)').step(f'$a={a},\\;b={b}$', 'A1').note('The remainder on division by x − k is p(k). Watch the sign: x + 2 means k = −2.', 'Equations → Add equation → system of two equations.')
        rs = r',\;'.join(f'x={sf3(z)}' for z in real)
        one = len(real) == 1
        P = q.part('<p>Hence find all the real solutions of the equation $p(x)=' + S('0') + '$.</p>', 2)
        if one:
            P.ans('value', real[0], f'x={sf3(real[0])}', sf=True).step('attempt to use the graph or a polynomial solver', '(M1)').step(f'$x={approx(real[0])}$', 'A1')
        else:
            P.ans('set', real, rs, sf=True).step('attempt to use the graph or a polynomial solver', '(M1)').step(f'${rs}$ &nbsp; $({",".join((chr(92)+";" if i else "") + dots(z) for i, z in enumerate(real))})$', 'A1')
        P.note('Put your values of a and b into p(x) and solve with technology. Give every real solution.', 'Equations → Add equation → cubic.')
    else:
        thing, src, many = r.choice([('machine', 'A machine', 'machines'), ('violin', 'A violin', 'violins'), ('motor', 'A motor', 'motors'), ('vacuum cleaner', 'A vacuum cleaner', 'vacuum cleaners'), ('drill', 'A drill', 'drills')])
        m, e = r.choice(['1.6', '2.5', '3.2', '4.5', '5.4', '6.3', '7.1', '8.2']), r.int(4, 7)
        Iv = R(m)*R(1, 10**e)
        L = 120 + 10*mp.log10(F_(Iv))
        q.stem = T(r'<p>The loudness, $L$ decibels, of a sound with intensity $I$ watts per square metre is given by $L=§\log_{10}\left(§^{§}I\right)$.</p>', q.g('ten', 10), q.g('base', 10), q.g('pw', 12))
        P = q.part(T(r'<p>§ makes a sound with intensity $§$ watts per square metre. Find the loudness of this sound.</p>', src, q.g('I', Iv, rf'{m}\times 10^{{-{e}}}')), 2).ans('value', L, sf=True).step(rf'$10\log_{{10}}\left(10^{{12}}\times {m}\times 10^{{-{e}}}\right)$', '(M1)').step(f'$={approx(L)}$ (decibels)', 'A1').note('Substitute the intensity. Put brackets round the whole number in standard form.')
        k_ = r.int(3, 30)
        L2 = L + 10*mp.log10(k_)
        P = q.part(T('<p>Find the loudness when $§$ of these § make this sound at the same time, so that the intensity is multiplied by $§$.</p>', q.g('k', k_), many, q.g('k', k_)), 2).ans('value', L2, sf=True, band=back(L) + 10*mp.log10(k_)).step(rf'$10\log_{{10}}\left({k_}\times 10^{{12}}\times {m}\times 10^{{-{e}}}\right)$', '(M1)').step(f'$={approx(L2)}$ (decibels)', 'A1').slip(L*k_, 'Multiply the intensity, not the loudness.').note('Multiply the intensity, then use the formula again. Loudness in decibels does not add up directly.')
        d = r.int(4, 28)
        rt = mp.mpf(10)**(mp.mpf(d)/10)
        need(d % 10)
        P = q.part(T('<p>One sound is $§$ decibels louder than another. The intensity of the louder sound is $m$ times the intensity of the other. Find the value of $m$.</p>', q.g('d', d)), 3).ans('value', rt, sf=True).step(rf'attempt to subtract the two formulas: $10\log_{{10}}m={d}$', 'M1').step(rf'$m=10^{{{dstr(R(d, 10))}}}$', '(A1)').step(f'$={approx(rt)}$', 'A1').slip(mp.mpf(d), 'A difference in decibels is a ratio of intensities, so use a power of 10.').note('Subtracting two logarithms gives the logarithm of a ratio. Then change to a power of 10.')


@family('vec.lines_exact', 'Lines and planes in exact form', {'find_constant': ['AHL3.15', 'AHL3.14'], 'foot': ['AHL3.14', 'AHL3.13', 'AHL3.12'], 'plane_equation': ['AHL3.17', 'AHL3.16', 'AHL3.12']}, (1,), 'A', {'find_constant': 3, 'foot': 4, 'plane_equation': 3}, points='ABCFOP')
def lines_exact(q, r, route):
    LN = lambda p, d, s=r'\lambda': rf'\boldsymbol{{r}}={col(p)}+{s}{col(d)}'
    gen = lambda p, d, s=r'\lambda': [lin([(p[i], ''), (d[i], s)]) for i in range(3)]
    if route == 'find_constant':
        P, d1, d2 = vec(r, 4), vec(r, 3), vec(r, 3)
        s, u = r.nz(-3, 3), r.nz(-3, 3)
        a, b = P - s*d1, P - u*d2
        i, j = r.choice([(0, 1), (0, 2), (1, 2)])
        m = 3 - i - j
        need(d1[i]*d2[j] != d1[j]*d2[i] and d1[m] != 0 and d2[m] != 0 and all(d1) and all(d2) and max(map(abs, list(a) + list(b))) <= 9 and b[m] != 0)
        c = b[m]
        bt = r'\begin{pmatrix}' + r'\\'.join('k' if h == m else q.g(f'b{h}', b[h]) for h in range(3)) + r'\end{pmatrix}'
        q.stem = T(r'<p>The lines $L_1$ and $L_2$ have equations</p><p class="eq">$L_1:\;\boldsymbol{r}=§+\lambda§\quad$ and $\quad L_2:\;\boldsymbol{r}=§+\mu§$,</p><p>where $\lambda,\,\mu\in\mathbb{R}$ and $k$ is a constant.</p>', q.g('a', tuple(a), col(a)), q.g('d', tuple(d1), col(d1)), bt, q.g('e', tuple(d2), col(d2)))
        A = q.part(T('<p>Show that $L_1$ and $L_2$ are not parallel.</p>'), 1).proof().step(rf'${col(d1)}$ is not a multiple of ${col(d2)}$', 'R1').note('Compare the two direction vectors. Say clearly that one is not a multiple of the other.')
        eq = lambda h: f'{gen(a, d1)[h]}={gen(b, d2, chr(92) + "mu")[h]}'
        A = q.part(T('<p>The lines $L_1$ and $L_2$ intersect at the point $P$. Find the value of $k$ and the coordinates of $P$.</p>'), 6).ans('value', c, f'k={c}', names=('k',)).ans('tuple', tuple(P), co(P))
        A.step('attempt to equate the two components that do not contain $k$', 'M1').step(f'${eq(i)}$ and ${eq(j)}$', 'A1', (a[i] + s*d1[i], b[i] + u*d2[i]), (a[j] + s*d1[j], b[j] + u*d2[j])).step(rf'$\lambda={s}$ and $\mu={u}$', 'A1').step('attempt to use the third component', 'M1').step(f'$k={c}$', 'A1', (c + u*d2[m], a[m] + s*d1[m])).step(f'$P{co(P)}$', 'A1').note('Find λ and μ from the two components without k. The third component then gives k. Use λ in the first line to find P.')
    elif route == 'foot':
        F, d = vec(r, 4), vec(r, 3)
        N = vec(r, 4)
        need(N.dot(d) == 0 and sp.gcd_list(list(d)) == 1)
        s = r.nz(-3, 3)
        A_, a = F + N, F - s*d
        need(max(map(abs, list(A_) + list(a))) <= 9)
        D2 = N.dot(N)
        need(D2 > 2)
        dist = sp.sqrt(D2)
        q.stem = T(r'<p>The line $L$ has equation $\boldsymbol{r}=§+\lambda§$, where $\lambda\in\mathbb{R}$. The point $A$ has coordinates $§$, and $F$ is the point on $L$ that is closest to $A$.</p>', q.g('a', tuple(a), col(a)), q.g('d', tuple(d), col(d)), q.g('A', tuple(A_), co(A_)))
        P = q.part('<p>Find the coordinates of $F$.</p>', 5).ans('tuple', tuple(F), co(F))
        w = a - A_
        P.step(rf'$\overrightarrow{{AF}}=\begin{{pmatrix}}' + r'\\'.join(gen(w, d)) + r'\end{pmatrix}$', 'A1').step(r'recognises that $\overrightarrow{AF}$ is perpendicular to $L$, so the scalar product with the direction vector is $0$', 'M1')
        P.step('$' + lin([(d[i], rf'\left({gen(w, d)[i]}\right)') for i in range(3)]) + '=0$', 'A1', (d.dot(w + s*d), 0)).step(rf'$\lambda={s}$', 'A1').step(f'$F{co(F)}$', 'A1').note('Write a general point of the line, form the vector from A to it, and make the scalar product with the direction equal to 0.')
        P = q.part('<p>Hence find the exact distance from $A$ to $L$.</p>', 2).ans('value', dist).step(rf'$\left|\overrightarrow{{AF}}\right|=\sqrt{{{"+".join(f"({c})^2" if c < 0 else f"{c}^2" for c in (F - A_))}}}$', '(M1)', (D2, (F-A_).dot(F-A_))).step(f'$={tx(dist)}$', 'A1').note('The shortest distance is the length of AF.')
    else:
        A_, u, v = vec(r, 4), vec(r, 3), vec(r, 3)
        N = u.cross(v)
        need(any(N) and max(map(abs, N)) <= 14 and list(N).count(0) <= 1)
        nn = posn(prim(N))
        c = nn.dot(A_)
        need(c != 0)
        if c < 0 and r.random() < .5:
            pass
        B, C = A_ + u, A_ + v
        need(max(map(abs, list(B) + list(C))) <= 7)
        dist = abs(c)/sp.sqrt(nn.dot(nn))
        q.stem = f'<p>The points $A{q.g("A", tuple(A_), co(A_))}$, $B{q.g("B", tuple(B), co(B))}$ and $C{q.g("C", tuple(C), co(C))}$ lie in the plane $\\Pi$.</p>'
        P = q.part('<p>Find the Cartesian equation of $\\Pi$.</p>', 5).ans('eqn', nn.dot(V(*sp.symbols('x y z'))) - c, f'{plane(nn)}={c}')
        P.step(rf'$\overrightarrow{{AB}}={col(u)}$ and $\overrightarrow{{AC}}={col(v)}$', 'A1').step('attempt to find a vector product', 'M1').step(rf'normal vector ${col(N)}$', 'A1').step('attempt to use a point in the plane', 'M1').step(f'${plane(nn)}={c}$', 'A1', (nn.dot(B), c), (nn.dot(C), c)).note('The normal is the vector product of two vectors in the plane. Check all three points in your equation.')
        P = q.part('<p>Find the exact distance from the origin $O$ to $\\Pi$.</p>', 3).ans('value', dist)
        P.step(rf'the line through $O$ perpendicular to $\Pi$ is $\boldsymbol{{r}}=\lambda{col(nn)}$', 'M1').step(rf'${nn.dot(nn)}\lambda={c}$, so it meets $\Pi$ when $\lambda={tx(R(c, nn.dot(nn)))}$', 'A1', (nn.dot(nn)*R(c, nn.dot(nn)), c)).step(rf'distance $={tx(R(abs(c), nn.dot(nn)))}\times\sqrt{{{nn.dot(nn)}}}={tx(dist)}$', 'A1', (R(abs(c), nn.dot(nn))*sp.sqrt(nn.dot(nn)), dist)).note('Go from the origin along the normal until you meet the plane. The distance is |λ| times the length of the normal.')


@family('calc.techniques', 'Methods of integration', {'parts_twice': ['AHL5.16', 'SL5.10'], 'inverse_trig': ['AHL5.15', 'AHL5.16', 'SL5.6'], 'complete_square': ['AHL5.15', 'SL2.6', 'SL5.11']}, (1,), 'A', {'parts_twice': 4, 'inverse_trig': 4, 'complete_square': 3}, points='')
def techniques(q, r, route):
    if route == 'parts_twice':
        a, m = r.nz(-5, 5), r.int(1, 9)
        kind = r.choice(['exp', 'sin', 'cos'])
        a = abs(a) if kind != 'exp' else a
        ax = 'x' if a == 1 else '-x' if a == -1 else f'{a}x'
        if kind == 'exp':
            g = sp.exp(a*x)
            st = lambda c: rf'\mathrm{{e}}^{{{ax}}}'
            up = r.choice([1, 2]) if abs(a) == 1 else 1
            G1, G2, G3 = g/a, g/a**2, g/a**3
            body = rf'\mathrm{{e}}^{{{ax}}}'
        else:
            g = sp.sin(a*x) if kind == 'sin' else sp.cos(a*x)
            up = r.choice([pi/a, pi/(2*a)])
            G1 = sp.integrate(g, x)
            G2 = sp.integrate(G1, x)
            G3 = sp.integrate(G2, x)
            body = rf'\{kind} {ax}'
        F = sp.expand(m*(x**2*G1 - 2*x*G2 + 2*G3))
        Ft = tx(F)
        f = m*x**2*g
        ft = ('' if m == 1 else str(m)) + 'x^2' + (r'\,' if kind == 'exp' else '') + body
        P = q.part(rf'<p>Find $\displaystyle\int {q.g("f", f, ft)}\,\mathrm{{d}}x$.</p>', 5).ans('antideriv', F, Ft + '+c')
        P.step('attempt to use integration by parts', 'M1').step(f'${tx(m*x**2*G1)}-\\int {tx(2*m*x*G1)}\\,\\mathrm{{d}}x$', 'A1', (sp.diff(m*x**2*G1, x) - 2*m*x*G1, f)).step('attempt to use integration by parts again', 'M1').step(rf'$\int {tx(2*m*x*G1)}\,\mathrm{{d}}x={tx(sp.expand(2*m*(x*G2 - G3)))}+c$', 'A1', (sp.expand(sp.diff(2*m*(x*G2 - G3), x)), sp.expand(2*m*x*G1))).step(f'${Ft}+c$', 'A1').note('Differentiate the power of x each time, so it gets smaller. Two rounds are needed for x². Keep brackets round the second integral.')
        val = sp.simplify(sp.expand(F.subs(x, up) - F.subs(x, 0)))
        val = sp.expand(val)
        need(val != 0 and len(tx(val)) < 60)
        P = q.part(T(r'<p>Hence find the exact value of $\displaystyle\int_0^{§}', q.g('up', up, tx(up))) + rf'{q.g("f", f, ft)}\,\mathrm{{d}}x$.</p>', 2).ans('value', val).step('attempt to substitute both limits', '(M1)').step(f'${tx(val)}$', 'A1').slip(sp.expand(F.subs(x, up)), 'The lower limit 0 does not always give 0. Subtract the value at 0.').note('Substitute both limits. The value at 0 is often not 0.')
        if F.subs(x, 0) == 0:
            P.slips.clear()
    elif route == 'inverse_trig':
        a = r.int(1, 8)
        m = r.int(1, 7)
        kind = r.choice(['arctan', 'arcsin'])
        ax = 'x' if a == 1 else f'{a}x'
        if kind == 'arctan':
            g, dg = sp.atan(a*x), a/(1 + a*a*x**2)
            up = r.choice([R(1, a), sp.sqrt(3)/a])
            F = m*(x*g - sp.log(1 + a*a*x**2)/(2*a))
            sub = rf'\frac{{{a}x}}{{1+{"" if a == 1 else a*a}x^2}}'.replace('{1x}', '{x}')
            back_ = m*sp.log(1 + a*a*x**2)/(2*a)
        else:
            g, dg = sp.asin(a*x), a/sp.sqrt(1 - a*a*x**2)
            up = r.choice([R(1, 2*a), R(1, a)])
            F = m*(x*g + sp.sqrt(1 - a*a*x**2)/a)
            sub = rf'\frac{{{a}x}}{{\sqrt{{1-{"" if a == 1 else a*a}x^2}}}}'.replace('{1x}', '{x}')
            back_ = -m*sp.sqrt(1 - a*a*x**2)/a
        ft = ('' if m == 1 else str(m)) + rf'\{kind}\left({ax}\right)' if a != 1 else ('' if m == 1 else str(m)) + rf'\{kind} x'
        P = q.part(rf'<p>Write down $\displaystyle\frac{{\mathrm{{d}}}}{{\mathrm{{d}}x}}\left({q.g("f", m*g, ft)}\right)$.</p>', 1).ans('expr', m*dg).step(f'${tx(m*dg)}$', 'A1').note('This derivative is in the formula booklet. Multiply by the derivative of the inside function.')
        val = sp.simplify(F.subs(x, up) - F.subs(x, 0))
        val = sp.expand(sp.expand_log(val, force=True))
        need(len(tx(val)) < 60)
        P = q.part(T(r'<p>Hence find the exact value of $\displaystyle\int_0^{§}', q.g('up', up, tx(up))) + rf'{q.g("f", m*g, ft)}\,\mathrm{{d}}x$.</p>', 6).ans('value', val)
        U = tx(up)
        P.step(rf'attempt to use integration by parts with $\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}=1$', 'M1').step(rf'$\left[{"" if m == 1 else m}x\,{ft[len(str(m)):] if m != 1 else ft}\right]_0^{{{U}}}-{"" if m == 1 else m}\int_0^{{{U}}}{sub}\,\mathrm{{d}}x$', 'A1').step('attempt to integrate by substitution or inspection', 'M1').step(rf'$\int {"" if m == 1 else m}{sub}\,\mathrm{{d}}x={tx(back_)}+c$', 'A1', (sp.diff(back_, x), m*x*dg)).step('attempt to substitute the limits', 'M1').step(f'${tx(val)}$', 'A1').note('Write the integrand as 1 times the inverse function, then use parts. The derivative from part (a) appears in the second integral.')
    else:
        h, kk = r.nz(-5, 5), r.choice([1, 2, 3, 4, 5, 6])
        b, c = 2*h, h*h + kk*kk
        m = r.int(1, 9)
        th1, th2 = r.choice([(0, R(1, 4)), (0, R(1, 6)), (0, R(1, 3)), (-R(1, 4), R(1, 4)), (R(1, 6), R(1, 3)), (-R(1, 4), 0), (R(1, 4), R(1, 3)), (-R(1, 6), R(1, 6))])
        lo, hi = kk*sp.tan(th1*pi) - h, kk*sp.tan(th2*pi) - h
        need(m != kk or m == 1)
        Q = x**2 + b*x + c
        P = q.part(T('<p>Express $§$ in the form $(x+h)^2+k$, where $h,\\,k\\in\\mathbb{Z}$.</p>', q.g('Q', Q)), 2).ans('expr', (x+h)**2 + kk*kk, rf'\left({lin([(1, "x"), (h, "")])}\right)^2+{kk*kk}').step('attempt to complete the square', '(M1)').step(rf'$\left({lin([(1, "x"), (h, "")])}\right)^2+{kk*kk}$', 'A1', (sp.expand((x+h)**2 + kk*kk), Q)).note('Half the coefficient of x goes in the bracket. Then correct the constant.')
        val = m*(th2-th1)*pi/kk
        inner = rf'\left({lin([(1, "x"), (h, "")])}\right)^2+{kk*kk}'
        at = rf'\arctan\left({fr(lin([(1, "x"), (h, "")]), kk)}\right)' if kk != 1 else rf'\arctan\left({lin([(1, "x"), (h, "")])}\right)'
        P = q.part(T(r'<p>Hence find the exact value of $\displaystyle\int_{§}^{§}', q.g('lo', lo, tx(lo)), q.g('hi', hi, tx(hi))) + rf'\frac{{{q.g("m", m)}}}{{{q.g("Q", Q)}}}\,\mathrm{{d}}x$.</p>', 5).ans('value', val)
        P.step(rf'attempt to use $\int\frac{{1}}{{a^2+u^2}}\,\mathrm{{d}}u=\frac{{1}}{{a}}\arctan\frac{{u}}{{a}}+c$', 'M1').step(rf'$\int\frac{{{m}}}{{{inner}}}\,\mathrm{{d}}x={"" if R(m, kk) == 1 else tx(R(m, kk))}{at}+c$', 'A1').step('attempt to substitute the limits', 'M1').step(rf'${"" if R(m, kk) == 1 else tx(R(m, kk))}\left({tx(th2*pi)}{"-" if th1 >= 0 else "+"}{tx(abs(th1)*pi)}\right)$', 'A1', (R(m, kk)*(th2-th1)*pi, val)).step(f'$={tx(val)}$', 'A1').note('After completing the square the integral matches the arctan result in the formula booklet. Remember the factor 1/a in front.')


@family('func.rational_exact', 'Rational functions', {'linear': ['SL2.8', 'SL2.5', 'SL2.2'], 'oblique': ['AHL2.13', 'SL5.8'], 'no_intersection': ['SL2.10', 'SL2.8', 'SL2.7']}, (1,), 'A', {'linear': 2, 'oblique': 4, 'no_intersection': 4}, points='')
def rational_exact(q, r, route):
    if route == 'linear':
        a, b, c, d = r.nz(-6, 6), r.nz(-9, 9), r.int(1, 4), r.nz(-7, 7)
        need(a*d != b*c and math.gcd(math.gcd(a, b), math.gcd(c, d)) == 1 and a + d != 0)
        f = (a*x + b)/(c*x + d)
        ft = fr(lin([(a, 'x'), (b, '')]), lin([(c, 'x'), (d, '')]))
        va, ha = R(-d, c), R(a, c)
        q.stem = T(r'<p>The function $f$ is defined by $f(x)=§$, for $x\in\mathbb{R}$, $x\neq§$.</p>', q.g('f', f, ft), q.g('va', va))
        P = q.part('<p>Write down the equation of the vertical asymptote and the equation of the horizontal asymptote of the graph of $f$.</p>', 2).ans('eqn', x - va, f'x={tx(va)}').ans('eqn', y - ha, f'y={tx(ha)}').step(f'$x={tx(va)}$', 'A1').step(f'$y={tx(ha)}$', 'A1').note('The vertical asymptote is where the denominator is 0. The horizontal one is the ratio of the coefficients of x. Write both as equations.')
        inv = (b - d*x)/(c*x - a)
        it = fr(lin([(b, ''), (-d, 'x')]), lin([(c, 'x'), (-a, '')]))
        P = q.part(r'<p>Find $f^{-' + S('1') + r'}(x)$.</p>', 3).ans('expr', inv, it).step('attempt to interchange $x$ and $y$, or to make $x$ the subject', 'M1').step(rf'$x\left({lin([(c, "y"), (d, "")])}\right)={lin([(a, "y"), (b, "")])}$', 'A1').step(rf'$f^{{-1}}(x)={it}$', 'A1', (sp.simplify(f.subs(x, inv)), x)).note('Swap x and y, multiply out, and collect the y terms on one side. Then take y out as a factor.')
        P = q.part('<p>Write down the range of $f^{-' + S('1') + '}$.</p>', 1).proof().step(rf'$f^{{-1}}(x)\neq{tx(va)}$ (accept $y\neq{tx(va)}$)', 'A1').note('The range of the inverse is the domain of the original function.')
    elif route == 'oblique':
        p, s, w = r.nz(-3, 3), r.nz(-5, 5), r.nz(-5, 5)
        m2 = r.choice([1, 4, 9, 16])
        rem = p*m2
        num = sp.expand((p*x + w)*(x - s) + rem)
        need(num.coeff(x, 0) != 0 and sp.discriminant(num, x) != 0)
        f = num/(x - s)
        ft = fr(tx(num), lin([(1, 'x'), (-s, '')]))
        q.stem = T(r'<p>The function $f$ is defined by $f(x)=§$, for $x\in\mathbb{R}$, $x\neq§$.</p>', q.g('f', f, ft), q.g('s', s))
        ob = p*x + w
        P = q.part('<p>Find the equation of the oblique asymptote of the graph of $f$.</p>', 3).ans('eqn', y - ob, f'y={tx(ob)}').step('attempt to divide the numerator by the denominator', 'M1').step(rf'$f(x)={tx(ob)}{"+" if rem > 0 else "-"}{fr(abs(rem), lin([(1, "x"), (-s, "")]))}$', 'A1', (sp.simplify(ob + rem/(x-s) - f), 0)).step(f'$y={tx(ob)}$', 'A1').note('Divide first. The oblique asymptote is the linear part, because the remaining fraction approaches 0.')
        mm = sp.Integer(sp.sqrt(m2))
        xs = sorted([s - mm, s + mm])
        P = q.part("<p>Find the $x$-coordinates of the points on the graph of $f$ where the gradient is zero.</p>", 4).ans('set', xs, rf'x={xs[0]},\;x={xs[1]}').step(rf"$f'(x)={p}{'-' if rem > 0 else '+'}{fr(abs(rem), rf'\left({lin([(1, 'x'), (-s, '')])}\right)^2')}$", 'M1A1', (sp.simplify(sp.diff(f, x) - p + rem/(x-s)**2), 0)).step(rf'$\left({lin([(1, "x"), (-s, "")])}\right)^2={m2}$', 'A1').step(rf'$x={xs[0]},\;x={xs[1]}$', 'A1').note('Differentiate the divided form, not the original fraction. Take both square roots.')
    else:
        a, s, w = r.nz(-6, 6), r.nz(-4, 4), r.nz(-4, 4)
        m = r.choice([-1, 1])
        a = -m*r.choice([1, 4, 9, 2, 3])
        need(w != 0)
        A2 = abs(a)
        f = (w*x + a - w*s)/(x - s)
        ft = fr(lin([(w, 'x'), (a - w*s, '')]), lin([(1, 'x'), (-s, '')]))
        need(a - w*s != 0)
        k0 = w - m*s
        rt = 2*sp.sqrt(A2)
        lo, hi = k0 - rt, k0 + rt
        disc = sp.expand((k - m*s - w)**2 - 4*m*(-k*s - a + w*s))
        assert sp.expand((k - k0)**2 - 4*A2 - disc) == 0
        q.stem = T(r'<p>The function $f$ is defined by $f(x)=§$, for $x\in\mathbb{R}$, $x\neq§$. The line $L$ has equation $y=§$, where $k\in\mathbb{R}$.</p>', q.g('f', f, ft), q.g('s', s), q.g('L', m*x + k, 'x+k' if m == 1 else '-x+k'))
        qd = lin([(1, 'x^2')]) if m == 1 else '-x^2'
        co1 = -m*s - w
        const = lin([(-s, 'k'), (w*s - a, '')])
        P = q.part(T('<p>Show that the $x$-coordinates of any points where $L$ meets the graph of $f$ satisfy the equation $§=0$.</p>', q.g('quad', m*x**2 + (k + co1)*x - s*k + w*s - a, rf'{qd}+\left({lin([(1, "k"), (co1, "")])}\right)x{const if const.startswith("-") else "+" + const}' if co1 else rf'{qd}+kx{const if const.startswith("-") else "+" + const}')), 2).proof().step(rf'${ft}={"x+k" if m == 1 else "-x+k"}$, so ${lin([(w, "x"), (a - w*s, "")])}=\left({"x+k" if m == 1 else "-x+k"}\right)\left({lin([(1, "x"), (-s, "")])}\right)$', 'M1').step(f'${lin([(w, "x"), (a - w*s, "")])}={qd}{("-" if s*m > 0 else "+")+("" if abs(s) == 1 else str(abs(s)))}x{signed(1)[0]}kx{"-" if s > 0 else "+"}{"" if abs(s) == 1 else abs(s)}k$', 'A1').step('given result', 'AG').note('Set the two expressions equal and multiply by the denominator. Show the expanded brackets before the final line.')
        P = q.part('<p>Hence find the values of $k$ for which $L$ does not meet the graph of $f$.</p>', 5).ans('interval', (lo, hi), rf'{tx(lo)}{LT}k{LT}{tx(hi)}')
        P.step(rf'attempt to use $b^2-4ac{LT}0$', 'M1').step(rf'${tx(disc)}{LT}0$', 'A1').step('attempt to find the two critical values', 'M1').step(f'${tx(lo)}$ and ${tx(hi)}$', 'A1', (disc.subs(k, lo), 0), (disc.subs(k, hi), 0)).step(rf'${tx(lo)}{LT}k{LT}{tx(hi)}$', 'A1').note('No intersection means no real roots, so the discriminant is negative. A positive quadratic in k is negative between its zeros.')
