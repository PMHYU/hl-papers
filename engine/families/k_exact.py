import math
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from .g_analysis import T
from .d_statistics import table

R, pi, E = sp.Rational, sp.pi, sp.E
x, y, n, k, t = sp.symbols('x y n k t')
I = sp.I
LT, GT = '&lt;', '&gt;'
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
br = lambda s: rf'\left({s}\right)'
L1 = lambda m, c, v='x': lin([(m, v), (c, '')])
cf = lambda c: '' if c == 1 else '-' if c == -1 else tx(c)
EX = lambda s: rf'\mathrm{{e}}^{{{s}}}'
DASH = "'"
square = lambda v: v >= 0 and math.isqrt(v)**2 == v


def cn(z):
    a, b = sp.re(z), sp.im(z)
    return lin([(a, ''), (b, r'\mathrm{i}')])


@family('alg.arithmetic', 'Arithmetic sequences and their sums', {'from_sum': ['SL1.2'], 'three_terms': ['SL1.2', 'SL2.7'], 'multiples': ['SL1.2', 'SL1.6']}, (1,), 'A', {'from_sum': 2, 'three_terms': 3, 'multiples': 3}, points='')
def arithmetic(q, r, route):
    if route == 'from_sum':
        a, b = r.int(2, 7), r.nz(-9, 12)
        need(a + b != 0 and math.gcd(a, b) == 1 and b != a)
        s = lambda m: a*m*m + b*m
        st = lin([(a, 'n^2'), (b, 'n')])
        q.stem = T(r'<p>The sum of the first $n$ terms of an arithmetic sequence is given by $S_n=§$, where $n\in\mathbb{Z}^+$.</p>', q.g('S', a*n**2 + b*n, st))
        P = q.part(T('<p>Write down the value of the first term, $u_1$.</p>'), 1).ans('value', sp.Integer(a+b), f'u_1={a+b}').step(f'$u_1={a+b}$', 'A1').note('The sum of one term is that term, so put n = 1.')
        un = L1(2*a, b-a, 'n')
        P = q.part('<p>Find an expression for $u_n$, in terms of $n$.</p>', 3).ans('expr', 2*a*n + b - a, un)
        P.step(rf'attempt to find a second term &nbsp; $(u_2=S_2-S_1={s(2)-s(1)})$', '(M1)').step(f'$d={2*a}$', 'A1', (s(2)-2*s(1), 2*a)).step(f'$u_n={un}$', 'A1').alt('Using the difference of two sums').step(r'$u_n=S_n-S_{n-1}$', 'M1').step(f'$={st}-{br(lin([(a, "(n-1)^2"), (b, "(n-1)")]))}$', 'A1').step(f'$u_n={un}$', 'A1')
        P.slip(a*n**2 + b*n - (a*(n+1)**2 + b*(n+1)), 'Subtract the smaller sum from the larger one.').note('S₂ is the first two terms together. Take away u₁ to get u₂, and then you have d.')
        lo = r.int(6, 12)
        hi = lo + r.int(4, 9)
        v = s(hi) - s(lo-1)
        P = q.part(T(r'<p>Find the value of $\displaystyle\sum_{n=§}^{§}u_n$.</p>', q.g('lo', lo), q.g('hi', hi)), 3).ans('value', sp.Integer(v)).step(f'recognises that the sum is $S_{{{hi}}}-S_{{{lo-1}}}$', '(M1)').step(f'$={s(hi)}-{br(s(lo-1)) if s(lo-1) < 0 else s(lo-1)}$', '(A1)', (s(hi)-s(lo-1), v)).step(f'$={v}$', 'A1').slip(sp.Integer(s(hi)-s(lo)), f'The term u with n = {lo} is part of the sum, so subtract the sum of the terms before it.').note('Subtract the sum of everything before the first term that you want.')
    elif route == 'three_terms':
        kv, u1, d = r.int(2, 9), r.nz(-15, 25), r.nz(-7, 7)
        c = [r.int(1, 5) for _ in range(3)]
        need(c[0] + c[2] != 2*c[1])
        e = [u1 + i*d - c[i]*kv for i in range(3)]
        need(all(abs(v) <= 40 for v in e) and any(e))
        tt = [L1(c[i], e[i], 'k') for i in range(3)]
        q.stem = T(r'<p>The first three terms of an arithmetic sequence are $§$, $§$ and $§$, where $k\in\mathbb{Z}$.</p>', *[q.g(f't{i+1}', c[i]*k + e[i], tt[i]) for i in range(3)])
        P = q.part('<p>Find the value of $k$.</p>', 3).ans('value', sp.Integer(kv), f'k={kv}')
        P.step(rf'${br(tt[1])}-{br(tt[0])}={br(tt[2])}-{br(tt[1])}$', 'M1').step(f'${L1(c[1]-c[0], e[1]-e[0], "k")}={L1(c[2]-c[1], e[2]-e[1], "k")}$', 'A1', ((c[1]-c[0])*kv + e[1]-e[0], (c[2]-c[1])*kv + e[2]-e[1])).step(f'$k={kv}$', 'A1').note('In an arithmetic sequence the two differences are equal. Use brackets when you subtract.')
        P = q.part('<p>Write down the common difference.</p>', 1).ans('value', sp.Integer(d)).step(f'${d}$', 'A1').slip(sp.Integer(-d), 'The common difference is the second term minus the first.').note('Put your value of k into the first two terms.')
        N = r.int(8, 30)
        tot = N*(2*u1 + (N-1)*d)//2
        other = R(d - 2*u1, d) - N
        need(abs(tot) >= 20 and not (other.q == 1 and other > 0) and other != N and abs(tot) < 2500)
        P = q.part(T('<p>The sum of the first $m$ terms of the sequence is $§$. Find the value of $m$.</p>', q.g('tot', tot)), 4).ans('value', sp.Integer(N), f'm={N}')
        g0 = math.gcd(math.gcd(d, 2*u1-d), 2*tot)*(1 if d > 0 else -1)
        A, B, C = d//g0, (2*u1-d)//g0, -2*tot//g0
        P.step(rf'$\frac{{m}}{{2}}{br(f"2{br(u1) if u1 < 0 else chr(92)+"times "+str(u1)}+(m-1){br(d) if d < 0 else chr(92)+"times "+str(d)}")}={tot}$', 'M1').step(f'${lin([(A, "m^2"), (B, "m"), (C, "")])}=0$', 'A1', (A*N*N + B*N + C, 0)).step('attempt to factorise or use the quadratic formula', '(M1)').step(f'$m={N}$', 'A1').note('The formula gives a quadratic in m. Only a positive integer can count terms.')
    else:
        m, j = r.int(3, 9), r.int(2, 5)
        A, B = r.int(4, 30)*10, r.int(35, 60)*10
        a, b = -(-A//m)*m, B//m*m
        need(A % m and B % m)
        N = (b-a)//m + 1
        tot = N*(a+b)//2
        M = m*j
        a2, b2 = -(-A//M)*M, B//M*M
        N2 = (b2-a2)//M + 1
        tot2 = N2*(a2+b2)//2
        need(12 <= N <= 90 and N2 >= 5)
        q.stem = T('<p>Consider the multiples of $§$ that are greater than $§$ and less than $§$.</p>', q.g('m', m), q.g('A', A), q.g('B', B))
        P = q.part('<p>Find how many of these numbers there are.</p>', 2).ans('value', sp.Integer(N)).step(rf'first term ${a}$ and last term ${b}$, so ${a}+(n-1)\times {m}={b}$', '(M1)', (a + (N-1)*m, b)).step(f'$n={N}$', 'A1').slip(sp.Integer(N-1), 'Count both the first and the last multiple.').note('Find the first and the last multiple in the range, then use the formula for the nth term.')
        P = q.part('<p>Find the sum of these numbers.</p>', 2).ans('value', sp.Integer(tot)).step(rf'$\frac{{{N}}}{{2}}\left({a}+{b}\right)$', '(M1)').step(f'$={tot}$', 'A1').note('You know the first term, the last term and how many there are.')
        P = q.part(T('<p>Hence find the sum of those numbers that are not multiples of $§$.</p>', q.g('M', M)), 3).ans('value', sp.Integer(tot-tot2))
        P.step(f'the multiples of ${M}$ run from ${a2}$ to ${b2}$, and there are ${N2}$ of them', '(A1)', (a2 + (N2-1)*M, b2)).step(rf'${tot}-\frac{{{N2}}}{{2}}\left({a2}+{b2}\right)$', 'M1').step(f'$={tot-tot2}$', 'A1').note('The numbers to leave out form another arithmetic sequence. Subtract its sum.')


@family('alg.infinite_series', 'Infinite geometric series', {'two_conditions': ['SL1.8', 'SL1.3'], 'trig_ratio': ['SL1.8', 'SL3.5', 'SL3.8'], 'log_ratio': ['SL1.8', 'SL1.7', 'AHL2.15']}, (1,), 'A', {'two_conditions': 3, 'trig_ratio': 4, 'log_ratio': 4}, points='')
def infinite_series(q, r, route):
    if route == 'two_conditions':
        b = r.int(2, 6)
        a = r.int(1, b-1)
        need(math.gcd(a, b) == 1)
        rt, m = R(a, b), r.int(1, 8)
        s = sp.Integer(m*b*b)
        two = s*(1 - rt**2)
        need(s <= 200)
        q.stem = T('<p>All the terms of an infinite geometric series are positive. The sum of the series is $§$, and the sum of its first two terms is $§$.</p>', q.g('s', s), q.g('two', two))
        P = q.part('<p>Find the common ratio of the series.</p>', 4).ans('value', rt, tx(rt))
        P.step(rf'$\frac{{u_1}}{{1-r}}={s}$ and $u_1+u_1r={two}$', 'A1').step(r'attempt to eliminate $u_1$', 'M1').step(rf'${s}\left(1-r\right)\left(1+r\right)={two}$, so $r^2={tx(rt**2)}$', 'A1', (s*(1-rt**2), two)).step(rf'$r={tx(rt)}$ &nbsp; (since the terms are positive)', 'A1').slip(rt**2, 'This is r². Take the square root.').note('Write both facts with u₁ and r. Factorise the second one, and then divide or substitute.')
        u = s*(1-rt)
        P = q.part('<p>Find the first term of the series.</p>', 1).ans('value', u, tx(u)).step(f'$u_1={tx(u)}$', 'A1').note('Put r back into the formula for the sum to infinity.')
        v = u**2/(1-rt**2)
        P = q.part('<p>A new series is formed by squaring every term of the original series. Find the sum of the new series.</p>', 3).ans('value', v, tx(v)).step(f'first term ${tx(u**2)}$ and common ratio ${tx(rt**2)}$ in the new series', 'M1A1').step(f'the sum is ${tx(v)}$', 'A1', (u**2/(1-rt**2), v)).slip(s**2, 'The square of a sum is not the sum of the squares.').note('Squaring every term squares the first term and squares the common ratio.')
    elif route == 'trig_ratio':
        c, al = r.choice([(sp.Integer(2), pi/3), (sp.sqrt(2), pi/4), (2/sp.sqrt(3), pi/6)])
        a1 = r.int(1, 6)
        fnm = r.choice(['cos', 'sin'])
        cr = R(r.nz(-5, 5), r.int(2, 6))
        need(abs(cr) < 1 and cr.q > 1)
        rat = {'cos': c*sp.cos(x), 'sin': c*sp.sin(x)}[fnm]
        ct = tx(c)
        body = rf'{ct}\{fnm} x'
        q2 = tx(c**2)
        c1, c2 = a1*c, a1*c**2
        terms = f'{a1}+{tx(c1)}\\{fnm} x+{tx(c2)}\\{fnm}^2 x'
        dom = (0, pi) if fnm == 'cos' else (-pi/2, pi/2)
        q.stem = T(rf'<p>Consider the infinite geometric series $§+\ldots$, where $§&lt;x&lt;§$.</p>', q.g('ser', a1 + c1*(rat/c) + c2*(rat/c)**2, terms), q.g('lo', dom[0]), q.g('hi', dom[1]))
        P = q.part('<p>Write down an expression for the common ratio, in terms of $x$.</p>', 1).ans('expr', rat, body).step(f'${body}$', 'A1').note('Divide the second term by the first.')
        iv = (pi/2 - (pi/2-al), pi - al) if fnm == 'cos' else (-(pi/2-al), pi/2-al)
        P = q.part('<p>Find the set of values of $x$ for which the series has a finite sum.</p>', 3).ans('interval', iv, f'{tx(iv[0])}{LT}x{LT}{tx(iv[1])}')
        P.step(rf'$\left|{body}\right|{LT}1$', 'M1').step(rf'$-{tx(1/c)}{LT}\{fnm} x{LT}{tx(1/c)}$', 'A1').step(f'${P.answers[0].tex}$', 'A1').note('The ratio must be strictly between −1 and 1. Solve both sides, and look at the graph on the given domain.')
        tot = a1/(1-cr)
        v = cr/c
        P = q.part(T(rf'<p>Given that the sum of the series is $§$, find the exact value of $\{fnm} x$.</p>', q.g('tot', tot)), 3).ans('value', v, rf'\{fnm} x={tx(v)}')
        P.step(rf'$\frac{{{a1}}}{{1-{body}}}={tx(tot)}$', 'M1').step(rf'${body}={tx(cr)}$', 'A1', (1 - a1/tot, cr)).step(rf'$\{fnm} x={tx(v)}$', 'A1').note('Use the formula for the sum to infinity and solve for the ratio first.')
    else:
        b, a1 = r.choice([1, 2, 3, 4]), r.int(1, 7)
        cr = R(r.nz(-4, 4), r.int(2, 5))
        need(abs(cr) < 1 and cr.q > 1)
        c1 = lambda p: '' if b**p*a1 == 1 else str(b**p*a1)
        terms = rf'{a1}+{c1(1)}\ln x+{c1(2)}\left(\ln x\right)^2'
        l = sp.log(x)
        q.stem = T(r'<p>Consider the infinite geometric series $§+\ldots$, where $x&gt;0$.</p>', q.g('ser', a1 + a1*b*l + a1*b*b*l**2, terms))
        up = R(1, b)
        rtx = rf'{cf(b)}\ln x'
        P = q.part('<p>Find the set of values of $x$ for which the series converges.</p>', 4).ans('interval', (sp.exp(-up), sp.exp(up)), f'{EX(tx(-up))}{LT}x{LT}{EX(tx(up)) if b > 1 else chr(92)+"mathrm{e}"}')
        P.step(rf'common ratio ${rtx}$', '(A1)').step(rf'$-1{LT}{rtx}{LT}1$', 'M1').step(rf'$-{tx(up)}{LT}\ln x{LT}{tx(up)}$', 'A1').step(f'${P.answers[0].tex}$', 'A1').note('Find the ratio, put it between −1 and 1, and then apply the exponential function, which keeps the order.')
        tot = a1/(1-cr)
        ev = cr/b
        P = q.part(T('<p>Find the exact value of $x$ for which the sum of the series is $§$.</p>', q.g('tot', tot)), 3).ans('value', sp.exp(ev), f'x={EX(tx(ev))}')
        P.step(rf'$\frac{{{a1}}}{{1-{rtx}}}={tx(tot)}$', 'M1').step(rf'${rtx}={tx(cr)}$', 'A1', (1-a1/tot, cr)).step(f'$x={EX(tx(ev))}$', 'A1').note('Solve for ln x first. Then check that your value is inside the interval in part (a).')


@family('alg.induction', 'Proof by induction', {'nth_derivative': ['AHL1.15', 'AHL5.12', 'SL5.6'], 'rule': ['AHL1.15', 'SL1.3'], 'inequality': ['AHL1.15', 'AHL2.15']}, (1,), 'A', {'nth_derivative': 5, 'rule': 4, 'inequality': 5}, points='')
def induction(q, r, route):
    last = 'the statement is true for $n={}$, and if it is true for $n=k$ then it is true for $n=k+1$. So it is true for all $n\\in\\mathbb{{Z}}^+${}'
    if route == 'nth_derivative':
        a, b = r.nz(-5, 6), r.int(-6, 6)
        need(a != 1)
        at = lambda p: (f'{br(a)}' if a < 0 else str(a)) + f'^{{{p}}}'
        ex = EX(lin([(a, 'x')]))
        lead = 'x' if b == 0 else br(L1(1, b))
        f = (x+b)*sp.exp(a*x)
        bt = lambda p: (br(L1(1, b)) if b else 'x')
        form = lambda p, p1, c: rf'{br(rf"{at(p)}{bt(0)}+{c}{chr(92)+"times " if a > 0 else ""}{at(p1)}")}{ex}'
        q.stem = T('<p>Let $f(x)=§$, for $x\\in\\mathbb{R}$. The $n$th derivative of $f$ is $f^{(n)}(x)$.</p>', q.g('f', f, lead + ex))
        P = q.part(f"<p>Find $f{DASH}(x)$.</p>", 2)
        d1 = sp.expand((a*(x+b) + 1))
        P.ans('expr', d1*sp.exp(a*x), br(L1(a, a*b+1)) + ex if a*b + 1 else lin([(a, 'x')]) + ex)
        P.step('attempt to use the product rule', '(M1)').step(f'$f{DASH}(x)={P.answers[0].tex}$', 'A1').note('Differentiate each factor in turn. The exponential stays as a common factor.')
        gen = (a**n*(x+b) + n*a**(n-1))*sp.exp(a*x)
        rhs = rf'{br(rf"{at("n")}{bt(0)}+n{at("n-1")}")}{ex}'
        P = q.part(T(r'<p>Prove by mathematical induction that $f^{(n)}(x)=§$, for all $n\in\mathbb{Z}^+$.</p>', q.g('F', gen, rhs)), 6).proof()
        P.step(rf'$n=1$: &nbsp; ${br(rf"{tx(a)}{bt(0)}+1")}{ex}=f{DASH}(x)$, so the statement is true for $n=1$', 'R1')
        P.step(rf'assume that $f^{{(k)}}(x)={br(rf"{at("k")}{bt(0)}+k{at("k-1")}")}{ex}$ for some $k\in\mathbb{{Z}}^+$', 'M1').step(r'attempt to differentiate $f^{(k)}(x)$', 'M1')
        P.step(rf'$f^{{(k+1)}}(x)={at("k")}{ex}+{tx(a) if a > 0 else br(a)}{br(rf"{at("k")}{bt(0)}+k{at("k-1")}")}{ex}$', 'A1').step(rf'$={br(rf"{at("k+1")}{bt(0)}+(k+1){at("k")}")}{ex}$', 'A1').step(last.format(1, ''), 'R1')
        P.step('<i>Award the final <b>R1</b> only if at least four of the previous marks have been awarded.</i>').note('Differentiate the formula for n = k once more. The aim is the same formula with k + 1 in place of k.')
    elif route == 'rule':
        p, c = r.int(2, 6), r.nz(-9, 9)
        A = r.int(1, 6)
        h = r.nz(-6, 7)
        c = h*(1-p)
        u1 = A + h
        need(u1 != h and u1 != 0 and abs(c) <= 24)
        rec = lin([(p, 'u_n'), (c, '')])
        cl = rf'{"" if A == 1 else str(A) + chr(92) + "times "}{p}^{{n-1}}{signed(h)}'
        q.stem = T(r'<p>A sequence is defined by $u_1=§$ and $u_{n+1}=§u_n§$, for $n\in\mathbb{Z}^+$.</p>', q.g('u1', u1), q.g('p', p), q.g('c', c, signed(c)))
        u3 = p*(p*u1+c)+c
        P = q.part(T('<p>Find the value of $u_3$.</p>'), 2).ans('value', sp.Integer(u3), f'u_3={u3}').step(f'$u_2={p*u1+c}$', '(A1)', (p*u1+c, A*p+h)).step(f'$u_3={u3}$', 'A1', (u3, A*p*p+h)).note('Apply the rule twice, one term at a time.')
        P = q.part(T(r'<p>Prove by mathematical induction that $u_n=§$, for all $n\in\mathbb{Z}^+$.</p>', q.g('F', A*sp.Integer(p)**(n-1) + h, cl)), 6).proof()
        K = lambda e: rf'{"" if A == 1 else str(A) + chr(92) + "times "}{p}^{{{e}}}'
        P.step(f'$n=1$: &nbsp; ${A}{signed(h)}={u1}=u_1$, so the statement is true for $n=1$', 'R1').step(rf'assume that $u_k={K("k-1")}{signed(h)}$ for some $k\in\mathbb{{Z}}^+$', 'M1').step(rf'$u_{{k+1}}={p}{br(K("k-1") + signed(h))}{signed(c)}$', 'M1')
        P.step(rf'$={K("k")}{signed(p*h)}{signed(c)}$', 'A1').step(rf'$={K("k")}{signed(h)}$, which is the statement for $n=k+1$', 'A1', (p*h+c, h)).step(last.format(1, ''), 'R1')
        P.step('<i>Award the final <b>R1</b> only if at least four of the previous marks have been awarded.</i>').note('Start from the rule for the next term and put the assumed formula into it.')
    else:
        p = r.int(2, 6)
        a, b = r.int(1, 9), r.int(-4, 12)
        ok = lambda m: p**m > a*m + b
        need(b != 0)
        n0 = next(m for m in range(1, 30) if all(ok(i) for i in range(m, 30)))
        need(2 <= n0 <= 5 and not ok(n0-1) and (p-1)*(a*n0+b) >= a)
        gx = L1(a, b, 'n')
        q.stem = ''
        P = q.part(T(rf'<p>Show that the inequality $§&gt;§$ is not true when $n=§$.</p>', q.g('L', sp.Integer(p)**n, f'{p}^n'), q.g('G', a*n + b, gx), q.g('nb', n0-1)), 1).proof()
        lo = p**(n0-1)
        P.step(f'${p}^{{{n0-1}}}={lo}$ and ${a}\\times{n0-1}{signed(b)}={a*(n0-1)+b}$, and ${lo}{LT if lo < a*(n0-1)+b else "="}{a*(n0-1)+b}$', 'A1').note('Work out both sides and compare them.')
        P = q.part(T(rf'<p>Prove by mathematical induction that $§&gt;§$ for all integers $n\geq§$.</p>', q.g('L', sp.Integer(p)**n, f'{p}^n'), q.g('G', a*n + b, gx), q.g('n0', n0)), 7).proof()
        gk = L1(a, b, 'k')
        ex = L1((p-1)*a, (p-1)*b - a, 'k')
        P.step(f'$n={n0}$: &nbsp; ${p}^{{{n0}}}={p**n0}$ and ${a}\\times{n0}{signed(b)}={a*n0+b}$; &nbsp; ${p**n0}{GT}{a*n0+b}$, so the statement is true for $n={n0}$', 'R1')
        P.step(rf'assume that ${p}^k{GT}{gk}$ for some integer $k\geq{n0}$', 'M1').step(rf'${p}^{{k+1}}={p}\times{p}^k{GT}{p}{br(gk)}$', 'M1A1')
        P.step(rf'${p}{br(gk)}-{br(rf"{a if a > 1 else ""}(k+1){signed(b)}")}={ex}$', 'M1', (p*(a*k+b) - a*(k+1) - b, (p-1)*a*k + (p-1)*b - a)).step(rf'$k\geq{n0}$, so ${ex}{GT}0$ and ${p}^{{k+1}}{GT}{a if a > 1 else ""}(k+1){signed(b)}$', 'R1')
        need((p-1)*(a*n0+b) - a > 0)
        P.step(rf'the statement is true for $n={n0}$, and if it is true for $n=k$ then it is true for $n=k+1$. So it is true for all integers $n\geq{n0}$', 'R1').note('Multiply the assumption by the base. Then show that what you have is at least as big as the right-hand side for k + 1.')


@family('alg.complex_equations', 'Equations with complex numbers', {'conjugate': ['AHL1.12', 'AHL1.16'], 'square_root': ['AHL1.12', 'AHL1.14', 'SL2.7'], 'real_or_imaginary': ['AHL1.12', 'AHL1.13']}, (1,), 'A', {'conjugate': 3, 'square_root': 4, 'real_or_imaginary': 3}, points='')
def complex_equations(q, r, route):
    if route == 'conjugate':
        X, Y = r.nz(-5, 6), r.nz(-5, 6)
        a, b, c = r.int(-3, 4), r.nz(-3, 4), r.nz(-4, 5, (-1, 1))
        z = X + Y*I
        need(a != c and a != -c)
        rhs = sp.expand((a+b*I)*z + c*(X-Y*I))
        need(a*a + b*b != c*c and sp.im(rhs) and sp.re(rhs))
        q.stem = T(r'<p>The complex number $z$ satisfies the equation $§z§z^*=§$, where $z^*$ is the complex conjugate of $z$.</p>', q.g('w', a+b*I, br(cn(a+b*I)) if a else lin([(b, r'\mathrm{i}')])), q.g('c', c, signed(c)), q.g('rhs', rhs, cn(rhs)))
        P = q.part(r'<p>By writing $z=x+y\mathrm{i}$, where $x,\,y\in\mathbb{R}$, find $z$.</p>', 6).ans('value', z, f'z={cn(z)}')
        e1, e2 = lin([(a+c, 'x'), (-b, 'y')]), lin([(b, 'x'), (a-c, 'y')])
        P.step(rf'${br(cn(a+b*I)) if a else lin([(b, chr(92)+"mathrm{i}")])}\left(x+y\mathrm{{i}}\right){"+" if c > 0 else "-"}{cf(abs(c))}\left(x-y\mathrm{{i}}\right)={cn(rhs)}$', 'M1').step('attempt to equate real parts and imaginary parts', 'M1')
        P.step(f'${e1}={tx(sp.re(rhs))}$', 'A1', ((a+c)*X - b*Y, sp.re(rhs))).step(f'${e2}={tx(sp.im(rhs))}$', 'A1', (b*X + (a-c)*Y, sp.im(rhs))).step('attempt to solve the two equations', 'M1').step(f'$z={cn(z)}$', 'A1').slip(X-Y*I, 'This is the conjugate of z.').note('One complex equation is two real ones: the real parts are equal, and the imaginary parts are equal.')
        P = q.part('<p>Hence find the exact value of $|z|$.</p>', 1).ans('value', sp.sqrt(X*X+Y*Y), tx(sp.sqrt(X*X+Y*Y))).step(f'$|z|={tx(sp.sqrt(X*X+Y*Y))}$', 'A1').note('Use Pythagoras on the real and imaginary parts.')
    elif route == 'square_root':
        a, b = r.int(1, 6), r.nz(-6, 6)
        need(a != abs(b))
        w = sp.expand((a+b*I)**2)
        p, s = sp.re(w), sp.im(w)
        q.stem = ''
        P = q.part(T(r'<p>Find the two complex numbers $x+y\mathrm{i}$, where $x,\,y\in\mathbb{R}$, such that $\left(x+y\mathrm{i}\right)^2=§$.</p>', q.g('w', w, cn(w))), 5)
        z1, z2 = a+b*I, -a-b*I
        P.ans('set', [z1, z2], rf'{cn(z1)},\;{cn(z2)}').step(rf'$x^2-y^2={tx(p)}$ and $2xy={tx(s)}$', 'M1A1', (a*a-b*b, p), (2*a*b, s)).step('attempt to eliminate one variable', 'M1')
        P.step(f'${lin([(1, "x^4"), (-p, "x^2"), (-(s/2)**2, "")])}=0$, so $x^2={a*a}$', 'A1', (a**4 - p*a*a - (s/2)**2, 0)).step(f'${P.answers[0].tex}$', 'A1').note('Expand the square and compare real and imaginary parts. x is real, so reject the negative value of x².')
        h = r.nz(-5, 5)
        c = sp.expand(h*h - w)
        roots = [h+z1, h+z2]
        need(all(sp.im(v) or sp.re(v) for v in roots))
        P = q.part(T(r'<p>Hence solve the equation $z^2§z+\left(§\right)=0$.</p>', q.g('b', -2*h, signed(-2*h)), q.g('c', c, cn(c))), 3).ans('set', roots, rf'z={cn(roots[0])},\;z={cn(roots[1])}')
        P.step(rf'${br(L1(1, -h, "z"))}^2={cn(w)}$', 'M1A1').step(f'${P.answers[0].tex}$', 'A1').note('Complete the square, or use the quadratic formula. The number under the root is the one in part (a), or four times it.')
    else:
        a, b, c = r.nz(-7, 7, (-1, 1)), r.nz(-5, 6), r.nz(-5, 6)
        need(math.gcd(b, c) == 1 and abs(b) != abs(c))
        den = b*b + c*c
        re, im = b*k + a*c, a*b - c*k
        q.stem = T(r'<p>Let $w=\dfrac{k§\mathrm{i}}{§}$, where $k\in\mathbb{R}$.</p>', q.g('a', a, signed(a)), q.g('d', b+c*I, cn(b+c*I)))
        rt, it = lin([(b, 'k'), (a*c, '')]), lin([(-c, 'k'), (a*b, '')])
        P = q.part(r'<p>Express $w$ in the form $p+q\mathrm{i}$, where $p$ and $q$ are real and are given in terms of $k$.</p>', 3).ans('expr', (re + im*I)/den, rf'{fr(rt, den)}+{fr(it, den)}\,\mathrm{{i}}')
        P.step(rf'attempt to multiply the numerator and the denominator by ${cn(b-c*I)}$', 'M1').step(rf'denominator ${den}$', 'A1', ((b+c*I)*(b-c*I), den)).step(f'${P.answers[0].tex}$', 'A1').note('Multiply top and bottom by the conjugate of the denominator. Then group real and imaginary parts.')
        k1, k2 = R(a*b, c), R(-a*c, b)
        P = q.part('<p>Find the value of $k$ for which $w$ is a real number.</p>', 1, 'i').ans('value', k1, f'k={tx(k1)}').step(f'${it}=0$, so $k={tx(k1)}$', 'A1').slip(k2, 'A real number has imaginary part 0, not real part 0.').note('A real number has imaginary part 0.')
        P = q.part('<p>Find the value of $k$ for which $w$ is purely imaginary.</p>', 1, 'ii').ans('value', k2, f'k={tx(k2)}').step(f'${rt}=0$, so $k={tx(k2)}$', 'A1').slip(k1, 'A purely imaginary number has real part 0, not imaginary part 0.').note('A purely imaginary number has real part 0.')
        need(b + c != 0)
        k3 = R(a*b - a*c, b + c)
        need((b*k3 + a*c) > 0 and k3 not in (k1, k2))
        P = q.part(T(r'<p>Find the value of $k$ for which $\arg w=§$.</p>', q.g('ar', pi/4, r'\frac{\pi}{4}')), 3).ans('value', k3, f'k={tx(k3)}')
        P.step('recognises that the real part and the imaginary part are equal', 'M1').step(f'${rt}={it}$', 'A1', (b*k3+a*c, a*b-c*k3)).step(f'$k={tx(k3)}$', 'A1').note('An argument of π/4 means that the point is on the line y = x in the first quadrant. Check that both parts are positive.')


@family('calc.rules', 'Rules of differentiation', {'table': ['SL5.6', 'SL5.4', 'SL2.5'], 'satisfies': ['AHL5.12', 'SL5.6', 'SL5.7'], 'arctan_constant': ['AHL5.15', 'SL5.6', 'AHL3.9']}, (1,), 'A', {'table': 3, 'satisfies': 4, 'arctan_constant': 5}, points='')
def rules(q, r, route):
    if route == 'table':
        A = r.sample(range(1, 7), 3)
        A.sort()
        a, b, c = r.sample(A, 3)
        fv, gv, fd, gd = [{i: r.nz(-6, 7) for i in A} for _ in range(4)]
        gv[b] = a if r.random() < .5 else c
        m = gv[b]
        need(gv[c] not in (0,) and len(set(fd.values())) == 3 and len(set(gd.values())) == 3)
        nm = {'fv': '$f(x)$', 'fd': f"$f{DASH}(x)$", 'gv': '$g(x)$', 'gd': f"$g{DASH}(x)$"}
        q.stem = '<p>The functions $f$ and $g$ are differentiable for all real values of $x$. The table shows some of their values and the values of their derivatives.</p>'
        rows = [['$x$'] + [f'${q.g(f"x{i}", v)}$' for i, v in enumerate(A)]] + [[nm[w]] + [f'${q.g(f"{w}{i}", d[v])}$' for i, v in enumerate(A)] for w, d in (('fv', fv), ('fd', fd), ('gv', gv), ('gd', gd))]
        q.stem += table(*rows)
        P = q.part(T(f"<p>Let $h(x)=f(x)g(x)$. Find $h{DASH}(§)$.</p>", q.g('a', a)), 2)
        v1 = fd[a]*gv[a] + fv[a]*gd[a]
        neg = lambda v: br(v) if v < 0 else str(v)
        P.ans('value', sp.Integer(v1)).step(f"$h{DASH}({a})=f{DASH}({a})g({a})+f({a})g{DASH}({a})$", 'M1').step(rf'$={fd[a]}\times{neg(gv[a])}+{neg(fv[a])}\times{neg(gd[a])}={v1}$', 'A1').slip(sp.Integer(fd[a]*gd[a]), 'The derivative of a product is not the product of the derivatives.').note('Write the product rule with letters first. Then read the four values from the table.')
        P = q.part(T(f"<p>Let $p(x)=f\\left(g(x)\\right)$. Find $p{DASH}(§)$.</p>", q.g('b', b)), 3)
        v2 = fd[m]*gd[b]
        P.ans('value', sp.Integer(v2)).step(f"$p{DASH}({b})=f{DASH}\\left(g({b})\\right)\\times g{DASH}({b})$", 'M1').step(f"$=f{DASH}({m})\\times{neg(gd[b])}$", 'A1').step(f'$={v2}$', 'A1').slip(sp.Integer(fd[b]*gd[b]), 'The outer derivative must be taken at g(x), not at x.').note('The outside derivative is worked out at the inside value. Look up g first.')
        gr = R(fd[c]*gv[c] - fv[c]*gd[c], gv[c]**2)
        y0 = R(fv[c], gv[c])
        need(gr != 0)
        P = q.part(T(r'<p>Find the gradient of the tangent to the curve $y=\dfrac{f(x)}{g(x)}$ at the point where $x=§$.</p>', q.g('c', c)), 3)
        P.ans('value', gr, tx(gr)).step(f"$\\frac{{f{DASH}({c})g({c})-f({c})g{DASH}({c})}}{{\\left(g({c})\\right)^2}}$", 'M1').step(rf'$=\frac{{{fd[c]}\times{neg(gv[c])}-{neg(fv[c])}\times{neg(gd[c])}}}{{{neg(gv[c])}^2}}$', 'A1').step(f'$={tx(gr)}$', 'A1').note('Quotient rule: bottom times derivative of top, minus top times derivative of bottom, over the bottom squared.')
    elif route == 'satisfies':
        a, b = r.nz(-4, 4), r.int(1, 5)
        fnm = r.choice(['sin', 'cos'])
        u = {'sin': sp.sin(b*x), 'cos': sp.cos(b*x)}[fnm]
        f = sp.exp(a*x)*u
        ex, bx = EX(lin([(a, 'x')])), lin([(b, 'x')])
        q.stem = T(rf'<p>Let $y=§$, for $x\in\mathbb{{R}}$.</p>', q.g('f', f, rf'{ex}\{fnm} {bx}'))
        ot, sg = ('cos', 1) if fnm == 'sin' else ('sin', -1)
        d1t = rf'{ex}\left({lin([(a, chr(92)+fnm+" "+bx), (sg*b, chr(92)+ot+" "+bx)])}\right)'
        P = q.part(r'<p>Find $\dfrac{\mathrm{d}y}{\mathrm{d}x}$.</p>', 2).ans('expr', sp.diff(f, x), d1t).step('attempt to use the product rule', 'M1').step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={d1t}$', 'A1').note('Both factors depend on x, and each one also needs the chain rule.')
        q0 = a*a + b*b
        eq = rf'\frac{{\mathrm{{d}}^2y}}{{\mathrm{{d}}x^2}}{signed(-2*a) if abs(2*a) != 1 else ""}\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}+{q0}y=0'
        P = q.part(T(r'<p>Show that $\dfrac{\mathrm{d}^2y}{\mathrm{d}x^2}§\dfrac{\mathrm{d}y}{\mathrm{d}x}+§y=0$.</p>', q.g('c1', -2*a, signed(-2*a)), q.g('c0', q0)), 4).proof()
        d2t = rf'{ex}\left({lin([(a*a-b*b, chr(92)+fnm+" "+bx), (2*a*b*sg, chr(92)+ot+" "+bx)])}\right)'
        P.step('attempt to differentiate again', 'M1').step(rf'$\frac{{\mathrm{{d}}^2y}}{{\mathrm{{d}}x^2}}={d2t}$', 'A1', (sp.diff(f, x, 2), sp.exp(a*x)*((a*a-b*b)*u + 2*a*b*sg*{'sin': sp.sin(b*x), 'cos': sp.cos(b*x)}[ot])))
        P.step('substitutes $y$ and both derivatives into the left-hand side', 'M1').step(rf'the coefficient of ${ex}\{fnm} {bx}$ is ${a*a-b*b}{signed(-2*a*a)}+{q0}=0$, and the coefficient of ${ex}\{ot} {bx}$ is ${tx(2*a*b*sg)}{signed(-2*a*b*sg)}=0$', 'A1').step(f'${eq}$', 'AG').note('Work out the second derivative, collect the sine and cosine terms, and show that each group adds up to zero.')
        P = q.part(T(r'<p>Hence find $\dfrac{\mathrm{d}^2y}{\mathrm{d}x^2}$ in terms of $y$ at a stationary point of the curve.</p>'), 2)
        P.ans('expr', -q0*sp.Symbol('y'), f'-{q0}y').step(r'uses $\frac{\mathrm{d}y}{\mathrm{d}x}=0$ in the equation from part (b)', 'M1').step(rf'$\frac{{\mathrm{{d}}^2y}}{{\mathrm{{d}}x^2}}=-{q0}y$', 'A1').note('At a stationary point the first derivative is 0, so only two terms are left in the equation.')
    else:
        a, m = r.choice([(sp.Integer(1), 1), (sp.sqrt(3), 1), (sp.Integer(r.int(2, 9)), 1), (sp.Integer(r.int(1, 7)), r.int(2, 7)), (sp.Integer(r.int(1, 7)), r.int(2, 7))])
        need(m == 1 or math.gcd(int(a), m) == 1)
        at = tx(a/m)
        a2 = a**2
        lo = m/a
        top, bot = L1(m, a), lin([(m, ''), (-a, 'x')])
        f = sp.atan((m*x+a)/(m-a*x))
        q.stem = T(rf'<p>Let $f(x)=§$, for $x&lt;§$.</p>', q.g('f', f, rf'\arctan\left({fr(top, bot)}\right)'), q.g('lo', lo))
        P = q.part(f"<p>Show that $f{DASH}(x)={fr(S('1'), S('1') + '+x^' + S('2'))}$.</p>", 5).proof()
        P.step(rf'attempt to use the quotient rule on ${fr(top, bot)}$', 'M1').step(rf'$\frac{{{cf(m)}{br(bot)}{signed(a) if a != 1 else "+"}{br(top)}}}{{{br(bot)}^2}}={fr(tx(m*m+a2), br(bot)+"^2")}$', 'A1', (m*(m-a*x) + a*(m*x+a), m*m+a2))
        P.step(rf"$f{DASH}(x)=\frac{{1}}{{1+{br(fr(top, bot))}^2}}\times{fr(tx(m*m+a2), br(bot)+'^2')}$", 'M1').step(rf'$={fr(tx(m*m+a2), br(bot) + "^2+" + br(top) + "^2")}$', 'A1').step(rf'$={fr(tx(m*m+a2), tx(m*m+a2) + br("1+x^2"))}$', 'A1', ((m-a*x)**2 + (m*x+a)**2, (m*m+a2)*(1+x**2))).step(r'$=\frac{1}{1+x^2}$', 'AG').note('Use the chain rule with the derivative of arctan. The denominators cancel, and then the sum of squares factorises.')
        v = sp.atan(a/m)
        vt = tx(v) if v.has(pi) else rf'\arctan {at}' if m == 1 else rf'\arctan\left({at}\right)'
        P = q.part(r'<p>Hence show that $f(x)=\arctan x+c$, where $c$ is a constant, and find the exact value of $c$.</p>', 3).ans('value', v, f'c={vt}')
        P.step(r'$f(x)=\int\frac{1}{1+x^2}\,\mathrm{d}x=\arctan x+c$', 'M1').step(rf'uses $x=0$: &nbsp; $\arctan\left({at}\right)=0+c$', 'M1').step(f'$c={vt}$', 'A1').note('Two functions with the same derivative on an interval differ by a constant. Choose an easy value of x to find it.')
