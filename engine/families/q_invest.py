import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T, aim
from .e_statistics import back, F_, btail
from .j_calculator import br, fr, LT, GT
from .k_exact import cf, EX

R, pi = sp.Rational, sp.pi
x, y, n, k, t, a_, b_, c_, p_, q_, r_, L_ = sp.symbols('x y n k t a b c p q r L')
AG = ('given result', 'AG')
Pr = r'\mathrm{P}'
Ex, Va = r'\mathrm{E}', r'\mathrm{Var}'
one_ = lambda v: sp.Integer(v)


def show(q, text, marks, sub, steps, note):
    P = q.part(text, marks, sub=sub).proof()
    for s in steps:
        P.step(*s)
    P.note(*(note if isinstance(note, tuple) else (note,)))
    return P


def ask(q, text, marks, sub, ans, steps, note, slip=None):
    P = q.part(text, marks, sub=sub)
    for a in ans if isinstance(ans, list) else [ans]:
        kw = a[3] if len(a) > 3 else {}
        P.ans(a[0], a[1], *([a[2]] if len(a) > 2 and a[2] else []), **kw)
    for s in steps:
        P.step(*s)
    if slip:
        P.slip(*slip)
    P.note(*(note if isinstance(note, tuple) else (note,)))
    return P


V = lambda v, tex=None, **kw: ('value', v, tex, kw)
W = lambda v, tex=None, **kw: ('value', v, tex, dict(sf=True, **kw))
MET = r'\frac{1+\sqrt{5}}{2}'


@family('p3.recurrences', 'Rules that repeat', {'two_terms_back': ['SL1.3', 'SL2.7', 'AHL1.15', 'SL1.5'], 'repeated_fractions': ['SL2.7', 'AHL1.15', 'SL1.7', 'AHL5.12'], 'populations': ['SL1.3', 'AHL1.15', 'SL2.7', 'SL5.1']}, (3,), '3', {'two_terms_back': 4, 'repeated_fractions': 5, 'populations': 5}, points='')
def recurrences(q, r, route):
    if route == 'two_terms_back':
        u = r.int(2, 6)
        v = r.choice([w for w in range(-4, 5) if w and abs(w) < u and abs(u+w) > 1])
        A, B = r.nz(-3, 5), r.nz(-3, 5)
        need(A > 0)
        a, b = u+v, -u*v
        f = lambda m: A*u**m+B*v**m
        need(abs(b) > 1)
        rc = lin([(a, 'u_{n+1}'), (b, 'u_n')])
        q.stem = aim('sequences in which each term depends on the two terms before it') + T('<p>A sequence is defined by $u_1=§$, $u_2=§$ and $u_{n+2}=§u_{n+1}§u_n$ for $n\\in\\mathbb{Z}^+$.</p>', q.g('u1', f(1)), q.g('u2', f(2)), q.g('a', a), q.g('b', b, signed(b)))
        ask(q, T('<p>Find $u_3$ and $u_4$.</p>'), 2, 'i', ('tuple', (f(3), f(4)), f'u_3={f(3)},\\;u_4={f(4)}', dict(names=('u₃', 'u₄'))), [(f'$u_3={f(3)},\\;u_4={f(4)}$', 'A1A1')], 'Use the rule once for each new term.')
        qk = lin([(1, 'k^2'), (-a, 'k'), (-b, '')])
        show(q, T('<p>Show that the sequence with $u_n=k^n$, where $k\\neq0$, satisfies the rule $u_{n+2}=§u_{n+1}§u_n$ if $§=0$.</p>', q.g('a', a), q.g('b', b, signed(b)), q.g('ch', k**2-a*k-b, qk)), 2, 'ii', [(f'$k^{{n+2}}={lin([(a, "k^{n+1}"), (b, "k^n")])}$', 'M1'), (f'dividing by $k^n$ gives ${qk}=0$', 'A1'), AG], 'Put the powers into the rule and divide by the smallest power.')
        ask(q, '<p>Find the two values of $k$.</p>', 2, 'iii', ('set', [one_(u), one_(v)], f'k={u},\\;k={v}'), [('attempt to solve the quadratic equation', '(M1)'), (f'$k={u},\\;k={v}$', 'A1')], ('Factorize or use the polynomial solver.', 'Equations → polynomial of degree 2.'))
        k1, k2 = br(str(u)) if u < 0 else str(u), br(str(v)) if v < 0 else str(v)
        show(q, T('<p>Show that $u_n=A\\times§^n+B\\times§^n$ satisfies the rule for all values of the constants $A$ and $B$.</p>', q.g('k1', u), q.g('k2', v, k2)), 3, 'i', [(rf'${lin([(a, "u_{n+1}"), (b, "u_n")])}=A\times{k1}^n\left({a}\times{k1}{signed(b)}\right)+B\times{k2}^n\left({a}\times{k2}{signed(b)}\right)$', 'M1'), (rf'the two brackets are ${u*u}$ and ${v*v}$', 'A1', (a*u+b, u*u), (a*v+b, v*v)), (rf'$=A\times{k1}^{{n+2}}+B\times{k2}^{{n+2}}=u_{{n+2}}$', 'A1'), AG], 'Put the formula into the right side of the rule and collect the terms with A and the terms with B.')
        ask(q, T('<p>Find the values of $A$ and $B$ for the sequence with $u_1=§$ and $u_2=§$.</p>', q.g('u1', f(1)), q.g('u2', f(2))), 3, 'ii', ('tuple', (A, B), f'A={A},\\;B={B}', dict(names=('A', 'B'))), [(f'${lin([(u, "A"), (v, "B")])}={f(1)}$ and ${lin([(u*u, "A"), (v*v, "B")])}={f(2)}$', 'M1A1', (u*A+v*B, f(1)), (u*u*A+v*v*B, f(2))), (f'$A={A},\\;B={B}$', 'A1')], ('Use the first two terms to write two equations.', 'Equations → system of 2 equations.'))
        M = 10**r.int(5, 9)
        m = 1
        while f(m) <= M:
            m += 1
        need(all(f(j) > M for j in range(m, m+6)))
        ask(q, T('<p>Hence find the least value of $n$ for which $u_n>§$.</p>', q.g('M', M, rf'10^{{{int(math.log10(M)+.5)}}}')), 2, 'iii', V(one_(m), f'n={m}'), [(f'$u_{{{m-1}}}={f(m-1)}$ and $u_{{{m}}}={f(m)}$', '(M1)'), (f'$n={m}$', 'A1')], ('Make a table of values of the formula.', 'Sequences → explicit term, then the table.'))
        show(q, T(r'<p>Show that $\dfrac{u_{n+1}}{u_n}\to§$ as $n\to\infty$.</p>', q.g('k1', u)), 3, None, [(rf'attempt to divide the numerator and the denominator by ${k1}^n$', 'M1'), (rf'$\frac{{{lin([(A*u, ""), (B*v, "w^n")])}}}{{{lin([(A, ""), (B, "w^n")])}}}$, where $w={tx(R(v, u))}$', 'A1', (R(A*u, A), u)), (rf'$w^n\to0$, because $-1{LT}w{LT}1$', 'R1'), AG], 'Divide by the power that grows fastest. The other power then disappears in the limit.')
        phi, psi = (1+sp.sqrt(5))/2, (1-sp.sqrt(5))/2
        q_t = r'\frac{1-\sqrt{5}}{2}'
        ask(q, T('<p>The Fibonacci sequence is defined by $F_1=1$, $F_2=1$ and $F_{n+2}=F_{n+1}+F_n$. Find the exact values of $k$ for which $k^n$ satisfies this rule.</p>'), 2, 'i', ('set', [phi, psi], rf'k={MET},\;k={q_t}'), [('$k^2-k-1=0$', 'M1'), (rf'$k={MET},\;k={q_t}$', 'A1')], 'Use the same method as in part (a), and keep the square root.')
        show(q, T(r'<p>Let $\alpha$ be the greater and $\beta$ the smaller of these two values. Show that $F_n=\dfrac{\alpha^n-\beta^n}{\sqrt{5}}$ for all $n\in\mathbb{Z}^+$.</p>'), 4, 'ii', [(r'by part (b)(i), this expression satisfies the rule', 'R1'), (r'$n=1$: $\frac{\alpha-\beta}{\sqrt{5}}=\frac{\sqrt{5}}{\sqrt{5}}=1$', 'A1', (sp.simplify((phi-psi)/sp.sqrt(5)), 1)), (r'$n=2$: $\frac{\alpha^2-\beta^2}{\sqrt{5}}=\frac{\left(\alpha-\beta\right)\left(\alpha+\beta\right)}{\sqrt{5}}=1$', 'A1', (sp.simplify((phi**2-psi**2)/sp.sqrt(5)), 1)), ('the first two terms and the rule fix every later term, so the two sequences are the same', 'R1'), AG], 'A sequence of this type is fixed by its first two terms and its rule. Check both.')
        N = r.int(20, 45)
        fb = int(sp.fibonacci(N))
        ask(q, T(r'<p>Given that $\left|\dfrac{\beta^n}{\sqrt{5}}\right|<\dfrac{1}{2}$ for all $n\in\mathbb{Z}^+$, find the exact value of $F_{§}$ by calculating only a power of $\alpha$.</p>', q.g('N', N)), 3, 'iii', V(one_(fb)), [(rf'$F_{{{N}}}$ is the integer that is closest to $\frac{{\alpha^{{{N}}}}}{{\sqrt{{5}}}}$', 'R1'), (r'attempt to calculate this value', 'M1'), (f'${fb}$', 'A1')], ('The part with β is less than one half, so round the part with α to the nearest whole number.', 'Store α first, then calculate its power divided by √5.'))
    elif route == 'repeated_fractions':
        a = r.int(2, 9)
        Lm = (a+sp.sqrt(a*a+4))/2
        lt = tx(Lm) if a % 2 == 0 else rf'\frac{{{a}+\sqrt{{{a*a+4}}}}}{{2}}'
        if a % 2 == 0:
            Lm = a//2+sp.sqrt(a*a//4+1)
            lt = rf'{a//2}+\sqrt{{{a*a//4+1}}}'
        need(sp.sqrt(a*a+4).is_rational is not True and sp.sqrt(a*a//4+1).is_rational is not True)
        ps = [0, 1, a]
        for _ in range(12):
            ps.append(a*ps[-1]+ps[-2])
        X = lambda m: R(ps[m+1], ps[m])
        q.stem = aim('numbers that are built from repeated fractions') + T(r'<p>A sequence is defined by $x_1=§$ and $x_{n+1}=§+\dfrac{1}{x_n}$ for $n\in\mathbb{Z}^+$.</p>', q.g('a', a), q.g('a', a))
        ask(q, T('<p>Find $x_2$ and $x_3$, giving your answers as fractions.</p>'), 2, 'i', ('tuple', (X(2), X(3)), f'x_2={tx(X(2))},\\;x_3={tx(X(3))}', dict(names=('x₂', 'x₃'))), [(f'$x_2={tx(X(2))},\\;x_3={tx(X(3))}$', 'A1A1')], 'Use the rule twice and simplify each fraction.')
        show(q, T('<p>The sequence converges to a limit $L$. Show that $L^2-§L-1=0$.</p>', q.g('a', a)), 2, 'ii', [(rf'both $x_n$ and $x_{{n+1}}$ approach $L$, so $L={a}+\frac{{1}}{{L}}$', 'M1'), ('multiplying by $L$ gives the equation', 'A1'), AG], 'In the limit, two neighbouring terms are equal.')
        ask(q, '<p>Find the exact value of $L$.</p>', 2, 'iii', V(Lm, f'L={lt}'), [('attempt to solve the quadratic equation and choose the positive solution', 'M1'), (f'$L={lt}$', 'A1')], 'All terms are positive, so the limit cannot be negative.')
        show(q, T(r'<p>Show that $\left|x_{n+1}-L\right|=\dfrac{\left|x_n-L\right|}{x_nL}$.</p>'), 3, 'i', [(rf'$x_{{n+1}}-L=\left({a}+\frac{{1}}{{x_n}}\right)-\left({a}+\frac{{1}}{{L}}\right)$', 'M1'), (r'$=\frac{1}{x_n}-\frac{1}{L}=\frac{L-x_n}{x_nL}$', 'A1'), ('takes absolute values, where $x_n$ and $L$ are positive', 'R1'), AG], 'Write both x with index n + 1 and L with the same rule, and subtract.')
        show(q, T(r'<p>Hence explain why each error $\left|x_{n+1}-L\right|$ is less than $\dfrac{1}{§}$ of the error before it.</p>', q.g('a2', a*a)), 2, 'ii', [(rf'$x_n\geq{a}$ and $L{GT}{a}$', 'A1'), (rf'so $x_nL{GT}{a*a}$, and the new error is less than the old error divided by ${a*a}$', 'R1')], 'Find the least possible value of the product in the denominator.')
        ex = r.int(6, 15)
        e1 = F_(Lm)-a
        ns = 1+(ex*mp.log(10)+mp.log(e1))/mp.log(a*a)
        N = int(mp.ceil(ns))
        need(.03 < ns-mp.floor(ns) < .97)
        ask(q, T(r'<p>The first error is $L-§$. Find the least value of $n$ for which part (b)(ii) guarantees that the error in $x_n$ is less than $10^{-§}$.</p>', q.g('a', a), q.g('ex', ex)), 3, 'iii', V(one_(N), f'n={N}'), [(rf'$\frac{{{dots(e1)}}}{{{a*a}^{{n-1}}}}{LT}10^{{-{ex}}}$', 'M1'), (f'$n{GT}{dots(ns)}$', '(A1)', (e1/mp.mpf(a*a)**(ns-1), mp.mpf(10)**-ex)), (f'$n={N}$', 'A1')], 'The error is divided at least once by this number in every step. There are n − 1 steps.')
        show(q, T('<p>Let $p_1=1$, $p_2=§$ and $p_{n+2}=§p_{n+1}+p_n$. Use mathematical induction to prove that $x_n=\\dfrac{p_{n+1}}{p_n}$ for all $n\\in\\mathbb{Z}^+$.</p>', q.g('a', a), q.g('a', a)), 6, None, [(rf'$n=1$: $\frac{{p_2}}{{p_1}}={a}=x_1$', 'A1'), (r'assume that $x_k=\frac{p_{k+1}}{p_k}$', 'M1'), (rf'$x_{{k+1}}={a}+\frac{{p_k}}{{p_{{k+1}}}}$', 'M1'), (rf'$=\frac{{{a}p_{{k+1}}+p_k}}{{p_{{k+1}}}}$', 'A1'), (r'$=\frac{p_{k+2}}{p_{k+1}}$', 'A1'), ('true for $n=1$, and if true for $n=k$ then true for $n=k+1$, so true for all $n\\in\\mathbb{Z}^+$', 'R1')], 'Use the rule for x and replace the last x by the assumed fraction.')
        dt = rf'p_{{n+1}}^2-{a}p_{{n+1}}p_n-p_n^2'
        show(q, T('<p>Let $d_n=p_{n+1}^2-§p_{n+1}p_n-p_n^2$. Show that $d_{n+1}=-d_n$.</p>', q.g('a', a)), 4, 'i', [(rf'$d_{{n+1}}=p_{{n+2}}^2-{a}p_{{n+2}}p_{{n+1}}-p_{{n+1}}^2$', 'M1'), (rf'$=p_{{n+2}}\left(p_{{n+2}}-{a}p_{{n+1}}\right)-p_{{n+1}}^2=p_{{n+2}}p_n-p_{{n+1}}^2$', 'A1'), (rf'attempt to replace $p_{{n+2}}$: $\left({a}p_{{n+1}}+p_n\right)p_n-p_{{n+1}}^2$', 'M1'), (r'$=-\left(' + dt + r'\right)$', 'A1'), AG], 'Write the expression for the next term and use the rule for p to remove the greatest index.')
        ask(q, T('<p>Hence find $d_n$ in terms of $n$.</p>'), 2, 'ii', ('expr', (-1)**n, r'\left(-1\right)^n'), [(rf'$d_1={a}^2-{a}\times{a}\times1-1^2=-1$', 'M1', (a*a-a*a-1, -1)), (r'$\left(-1\right)^n$', 'A1')], 'Find the first value. After that the sign changes in every step.')
    else:
        g = r.choice(['1.1', '1.15', '1.2', '1.25', '1.3', '1.4'])
        G = R(g)
        eq = r.int(4, 40)*50
        c = eq*(G-1)
        need(c.q == 1)
        P0 = eq-r.int(1, eq//20)*5
        need(P0 > eq*R(1, 2) and P0 < eq)
        ani = r.choice(['fish in a lake', 'deer in a forest', 'rabbits on an island'])
        q.stem = aim('models for a population that changes from year to year') + T(f'<p>At the start of year $n$ there are $P_n$ {ani}. In every year the population is multiplied by $§$, and then $§$ animals are taken away. So $P_{{n+1}}=§P_n-§$ for $n\\geq0$.</p>', q.g('g', G, g), q.g('c', c), q.g('g', G, g), q.g('c', c))
        ask(q, '<p>Find the size of the population that stays constant from year to year.</p>', 2, 'i', V(one_(eq)), [(f'$P={g}P-{c}$', 'M1', (G*eq-c, eq)), (f'${eq}$', 'A1')], 'Put the same number on both sides of the rule.')
        show(q, T('<p>Use mathematical induction to prove that $P_n=§+\\left(P_0-§\\right)\\times§^n$ for all $n\\in\\mathbb{N}$.</p>', q.g('eq', eq), q.g('eq', eq), q.g('g', G, g)), 6, 'ii', [(f'$n=0$: ${eq}+P_0-{eq}=P_0$', 'A1'), (rf'assume that $P_k={eq}+\left(P_0-{eq}\right)\times{g}^k$', 'M1'), (rf'$P_{{k+1}}={g}\left({eq}+\left(P_0-{eq}\right)\times{g}^k\right)-{c}$', 'M1'), (rf'$={tx(G*eq) if (G*eq).q == 1 else float(G*eq)}-{c}+\left(P_0-{eq}\right)\times{g}^{{k+1}}$', 'A1'), (rf'$={eq}+\left(P_0-{eq}\right)\times{g}^{{k+1}}$', 'A1', (G*eq-c, eq)), ('true for $n=0$, and if true for $n=k$ then true for $n=k+1$, so true for all $n\\in\\mathbb{N}$', 'R1')], 'Put the assumed formula into the rule and collect the constant terms.')
        ns = mp.log(mp.mpf(eq)/(eq-P0))/mp.log(F_(G))
        N = int(mp.ceil(ns))
        need(.04 < ns-mp.floor(ns) < .96 and N < 40)
        ask(q, T('<p>Find the first value of $n$ for which the model gives no animals if $P_0=§$.</p>', q.g('P0', P0)), 3, 'iii', V(one_(N), f'n={N}'), [(rf'${eq}-{eq-P0}\times{g}^n\leq0$', 'M1'), (rf'$n\geq{dots(ns)}$', '(A1)', ((eq-P0)*F_(G)**ns, eq)), (f'$n={N}$', 'A1')], ('Put the formula equal to zero, and round up to a whole year.', 'Sequences → recurrent term, then the table.'))
        show(q, T('<p>In a better model, the population is written as a proportion $x_n$ of the greatest possible population, and $x_{n+1}=f(x_n)$, where $f(x)=rx(1-x)$ and $r>0$. Show that $0\\leq f(x)\\leq1$ for all $0\\leq x\\leq1$ if $r\\leq4$.</p>'), 3, 'i', [(r'$x\left(1-x\right)\geq0$ for $0\leq x\leq1$', 'A1'), (r'the greatest value of $x\left(1-x\right)$ is $\frac{1}{4}$, at $x=\frac{1}{2}$', 'M1A1'), (r'so $f(x)\leq\frac{r}{4}\leq1$', 'AG')], 'Find the greatest value of the quadratic function.')
        ask(q, T('<p>Find, in terms of $r$, the non-zero value of $x$ for which $f(x)=x$, and state the values of $r$ for which it is positive.</p>'), 3, 'ii', ('expr', 1-1/r_, r'1-\frac{1}{r}'), [(r'$r\left(1-x\right)=1$', 'M1'), (r'$1-\frac{1}{r}$', 'A1'), (f'it is positive for $r{GT}1$', 'A1')], 'Divide by x, because x is not zero.')
        ask(q, T("<p>The sequence approaches this value when $\\left|f'(x)\\right|<1$ at this value of $x$. Find the set of values of $r$ for which this is true.</p>"), 3, 'iii', ('region', [(one_(1), one_(3))], f'1{LT}r{LT}3'), [(r"$f'(x)=r-2rx$", 'A1'), (r"at this value, $f'(x)=r-2\left(r-1\right)=2-r$", 'M1'), (f'$1{LT}r{LT}3$', 'A1')], 'Differentiate, put in the value from the part before and simplify. Then solve the inequality with the absolute value.')
        rt = r.choice(['3.1', '3.15', '3.2', '3.25', '3.3', '3.35', '3.4'])
        show(q, T(r'<p>For some values of $r>3$ the population changes between two values $u$ and $v$, where $f(u)=v$, $f(v)=u$ and $u\neq v$. Show that $u+v=\dfrac{r+1}{r}$.</p>'), 4, 'i', [(r'$v-u=ru\left(1-u\right)-rv\left(1-v\right)$', 'M1'), (r'$=r\left(u-v\right)\left(1-u-v\right)$', 'A1'), (r'attempt to divide by $u-v\neq0$: $-1=r\left(1-u-v\right)$', 'M1'), (r'$u+v=1+\frac{1}{r}$', 'A1'), AG], 'Subtract the two equations. The difference u − v is then a common factor.')
        Rr = mp.mpf(rt)
        s = (Rr+1)/Rr
        pr = (Rr+1)/Rr**2
        D = mp.sqrt(s*s-4*pr)
        u, v = (s-D)/2, (s+D)/2
        ask(q, T(r'<p>It is also given that $uv=\dfrac{r+1}{r^2}$. Find the two values between which the population changes when $r=§$.</p>', q.g('r', rt)), 3, 'ii', ('set', [u, v], f'{sf3(u)},\\;{sf3(v)}', dict(sf=True)), [(f'$x^2-{dots(s)}\\,x+{dots(pr)}=0$', 'M1A1', (u*u-s*u+pr, 0), (v*v-s*v+pr, 0)), (f'${sf3(u)},\\;{sf3(v)}$', 'A1')], ('Two numbers with a known sum and product are the roots of a quadratic equation.', 'Equations → polynomial of degree 2.'))


@family('p3.conics', 'Curves from distances', {'reflecting_dish': ['SL3.1', 'SL5.4', 'SL2.1', 'SL2.6'], 'two_fixed_points': ['AHL5.14', 'AHL5.16', 'SL3.1', 'SL5.4'], 'constant_product': ['SL2.8', 'SL5.4', 'SL2.1', 'SL5.11']}, (3,), '3', {'reflecting_dish': 4, 'two_fixed_points': 5, 'constant_product': 5}, points='PQFTABORD')
def conics(q, r, route):
    if route == 'reflecting_dish':
        q.stem = aim('a property of parabolas that is used in satellite dishes and headlights') + T(r'<p>Let $a>0$. The curve $C$ has equation $y=\dfrac{x^2}{4a}$, and $F$ is the point $(0,\,a)$. The point $P(p,\,\dfrac{p^2}{4a})$ is on $C$, where $p\neq0$.</p>')
        q.figure = Axes(-4.4, 4.4, -1.6, 4.6, 260, 180).plot(lambda s: s*s/4, -4.2, 4.2).dot(0, 1, 'F', it=False).dot(3, 2.25, 'P').svg()
        q.stem += '{FIG}'
        show(q, T(r'<p>Show that $PF=\dfrac{p^2}{4a}+a$.</p>'), 4, 'i', [(r'$PF^2=p^2+\left(\frac{p^2}{4a}-a\right)^2$', 'M1'), (r'$=\frac{p^4}{16a^2}+\frac{p^2}{2}+a^2$', 'A1', (p_**2+(p_**2/(4*a_)-a_)**2, p_**4/(16*a_**2)+p_**2/2+a_**2)), (r'$=\left(\frac{p^2}{4a}+a\right)^2$', 'M1A1'), AG], 'Use the distance formula, expand and look for a perfect square.')
        show(q, T('<p>Hence describe in words how the distance from $P$ to $F$ is connected with the distance from $P$ to the line $y=-a$.</p>'), 1, 'ii', [('the two distances are equal', 'A1')], 'The y-coordinate of P plus a is the distance from P down to this line.')
        show(q, T(r'<p>Show that the tangent to $C$ at $P$ has equation $y=\dfrac{p}{2a}x-\dfrac{p^2}{4a}$.</p>'), 3, 'i', [(r'$\frac{\mathrm{d}y}{\mathrm{d}x}=\frac{x}{2a}$, so the gradient is $\frac{p}{2a}$', 'A1'), (r'$y-\frac{p^2}{4a}=\frac{p}{2a}\left(x-p\right)$', 'M1'), (r'$y=\frac{p}{2a}x-\frac{p^2}{2a}+\frac{p^2}{4a}$', 'A1'), AG], 'Differentiate to find the gradient at P. Then use the coordinates of P.')
        show(q, T('<p>This tangent meets the $y$-axis at $T$. Show that $FT=FP$.</p>'), 2, 'ii', [(r'$T$ is the point $\left(0,\,-\frac{p^2}{4a}\right)$', 'A1'), (r'$FT=a+\frac{p^2}{4a}=FP$', 'A1'), AG], 'Put x = 0 into the equation of the tangent and compare with part (a)(i).')
        show(q, T('<p>A ray of light travels straight down, parallel to the $y$-axis, and reaches the dish at $P$. It is reflected so that the ray before and the ray after make equal angles with the tangent. Explain why the reflected ray passes through $F$.</p>'), 3, 'iii', [('triangle $FTP$ is isosceles, so the angles at $T$ and at $P$ are equal', 'R1'), ('the ray is parallel to $(FT)$, so it makes the same angle with the tangent as $(FT)$ does', 'R1'), ('so $(PF)$ and the ray make equal angles with the tangent, and the reflected ray is along $(PF)$', 'R1')], 'Use the isosceles triangle and the parallel lines.')
        w, d = r.int(4, 30)*10, r.int(6, 40)
        need(w > 3*d)
        fo = R(w*w, 16*d)
        ask(q, T('<p>A dish has this shape. It is $§$ cm wide and $§$ cm deep. Find the distance from its lowest point to $F$.</p>', q.g('w', w), q.g('d', d)), 3, 'iv', W(F_(fo)), [(rf'the point $\left({w//2},\,{d}\right)$ is on the curve', 'M1'), (rf'${d}=\frac{{{w//2}^2}}{{4a}}$', 'A1', (R(w//2)**2/(4*fo), d)), (f'${approx(F_(fo))}$ cm', 'A1')], 'Half of the width is the x-coordinate of the edge, and the depth is its y-coordinate.')
        show(q, T(r'<p>The point $Q(q,\,\dfrac{q^2}{4a})$ is also on $C$, where $q\neq p$. Show that the tangents at $P$ and $Q$ meet at the point $\left(\dfrac{p+q}{2},\,\dfrac{pq}{4a}\right)$.</p>'), 4, 'i', [(r'$\frac{p}{2a}x-\frac{p^2}{4a}=\frac{q}{2a}x-\frac{q^2}{4a}$', 'M1'), (r'$\frac{\left(p-q\right)x}{2a}=\frac{\left(p-q\right)\left(p+q\right)}{4a}$, so $x=\frac{p+q}{2}$', 'A1'), (r'$y=\frac{p}{2a}\times\frac{p+q}{2}-\frac{p^2}{4a}$', 'M1'), (r'$=\frac{pq}{4a}$', 'A1'), AG], 'Put the two equations equal to each other and factorize the difference of squares.')
        show(q, T('<p>Show that if the two tangents are perpendicular, then they meet on the line $y=-a$.</p>'), 3, 'ii', [(r'$\frac{p}{2a}\times\frac{q}{2a}=-1$', 'M1'), (r'$pq=-4a^2$', 'A1'), (r'$y=\frac{-4a^2}{4a}=-a$', 'A1'), AG], 'The product of perpendicular gradients is −1. Use the y-coordinate from the part before.')
        a, p = r.int(1, 8), r.nz(-12, 12)
        qq = R(-4*a*a, p)
        need(abs(p) != 2*a)
        ask(q, T('<p>The chord $[PQ]$ passes through $F$ exactly when the tangents at $P$ and $Q$ are perpendicular. Find the length of the chord through $F$ when $a=§$ and $p=§$.</p>', q.g('a', a), q.g('p', p)), 4, 'iii', W(F_(R(p*p, 4*a)+qq**2/(4*a)+2*a)), [(rf'$q=\frac{{-4\times{a}^2}}{{{p}}}={tx(qq)}$', 'M1A1', (qq*p, -4*a*a)), ('attempt to add $PF$ and $FQ$, or to use the distance formula', 'M1'), (f'${approx(F_(R(p*p, 4*a)+qq**2/(4*a)+2*a))}$', 'A1')], 'Find q from the product. Then add the two distances from F, which you know from part (a).')
    elif route == 'two_fixed_points':
        c, a = r.int(1, 12), r.int(3, 20)
        need(c < a and sp.sqrt(a*a-c*c).is_integer is not True)
        b2 = a*a-c*c
        q.stem = aim('the curve of all points whose distances from two fixed points have a constant sum') + T(r'<p>Let $a>c>0$, and let $A(-c,\,0)$ and $B(c,\,0)$ be fixed points. The curve $E$ consists of all points $P(x,\,y)$ for which $PA+PB=2a$.</p>')
        th = [i*math.pi/60 for i in range(121)]
        g_ = Axes(-5.8, 5.8, -4, 4, 270, 180)
        g_.plot(lambda s: 3*math.sqrt(max(0, 1-s*s/25)), -5, 5).plot(lambda s: -3*math.sqrt(max(0, 1-s*s/25)), -5, 5).dot(-4, 0, 'A', dy=16).dot(4, 0, 'B', dy=16).dot(3, 2.4, 'P')
        q.figure = g_.svg()
        q.stem += '{FIG}'
        ask(q, T('<p>Find the exact $y$-coordinate of the point where $E$ meets the positive $y$-axis when $a=§$ and $c=§$.</p>', q.g('a', a), q.g('c', c)), 2, 'i', V(sp.sqrt(b2)), [('recognises that $PA=PB=a$ at this point', 'M1'), (f'$y={tx(sp.sqrt(b2))}$', 'A1')], 'By symmetry the two distances are equal there. Use Pythagoras.')
        show(q, T(r'<p>Show that $a\,PB=a^2-cx$ for every point $P(x,\,y)$ of $E$. You may use $PA^2-PB^2=4cx$.</p>'), 3, 'ii', [(r'$\left(PA+PB\right)\left(PA-PB\right)=4cx$', 'M1'), (r'$PA-PB=\frac{2cx}{a}$', 'A1'), (r'subtracting from $PA+PB=2a$ gives $2PB=2a-\frac{2cx}{a}$', 'A1'), AG], 'Factorize the difference of squares. Then you know both the sum and the difference of the distances.')
        show(q, T(r'<p>Hence show that $E$ has equation $\dfrac{x^2}{a^2}+\dfrac{y^2}{b^2}=1$, where $b^2=a^2-c^2$.</p>'), 5, 'iii', [(r'$a^2\left(\left(x-c\right)^2+y^2\right)=\left(a^2-cx\right)^2$', 'M1'), (r'$a^2x^2-2a^2cx+a^2c^2+a^2y^2=a^4-2a^2cx+c^2x^2$', 'A1'), (r'$\left(a^2-c^2\right)x^2+a^2y^2=a^2\left(a^2-c^2\right)$', 'M1A1'), (r'$b^2x^2+a^2y^2=a^2b^2$, and divides by $a^2b^2$', 'A1'), AG], 'Square both sides of the result in the part before and collect the terms.')
        show(q, T(r'<p>The point $P(u,\,v)$ is on $E$, where $u,\,v>0$. Show that the tangent to $E$ at $P$ has equation $\dfrac{ux}{a^2}+\dfrac{vy}{b^2}=1$.</p>'), 5, 'i', [(r'$\frac{2x}{a^2}+\frac{2y}{b^2}\frac{\mathrm{d}y}{\mathrm{d}x}=0$', 'M1'), (r'the gradient at $P$ is $-\frac{b^2u}{a^2v}$', 'A1'), (r'$y-v=-\frac{b^2u}{a^2v}\left(x-u\right)$', 'M1'), (r'$\frac{ux}{a^2}+\frac{vy}{b^2}=\frac{u^2}{a^2}+\frac{v^2}{b^2}$', 'A1'), ('the right side is $1$, because $P$ is on $E$', 'R1'), AG], 'Use implicit differentiation. At the end, use the fact that P lies on the curve.')
        ask(q, T('<p>This tangent and the coordinate axes form a triangle. Find its area in terms of $a$, $b$, $u$ and $v$.</p>'), 2, 'ii', ('expr', a_**2*b_**2/(2*sp.Symbol('u')*sp.Symbol('v')), r'\frac{a^2b^2}{2uv}'), [(r'the tangent meets the axes at $\frac{a^2}{u}$ and $\frac{b^2}{v}$', 'M1'), (r'$\frac{a^2b^2}{2uv}$', 'A1')], 'Put y = 0 and then x = 0 into the equation of the tangent.')
        show(q, T(r'<p>By writing $u=a\cos\theta$ and $v=b\sin\theta$, show that the least possible area of this triangle is $ab$.</p>'), 3, 'iii', [(r'area $=\frac{ab}{2\sin\theta\cos\theta}$', 'M1'), (r'$=\frac{ab}{\sin 2\theta}$', 'A1'), (r'the greatest value of $\sin 2\theta$ is $1$, so the least area is $ab$', 'R1'), AG], 'Use the double angle formula for sine. A fraction is least when its denominator is greatest.')
        show(q, T(r'<p>Use the substitution $x=a\sin\theta$ to show that the area enclosed by $E$ is $\pi ab$.</p>'), 6, 'i', [(r'area $=4\int_0^a\frac{b}{a}\sqrt{a^2-x^2}\,\mathrm{d}x$', 'M1'), (r'$\mathrm{d}x=a\cos\theta\,\mathrm{d}\theta$, and the limits are $0$ and $\frac{\pi}{2}$', 'A1'), (r'$4ab\int_0^{\frac{\pi}{2}}\cos^2\theta\,\mathrm{d}\theta$', 'A1'), (r'$=2ab\int_0^{\frac{\pi}{2}}\left(1+\cos 2\theta\right)\,\mathrm{d}\theta$', 'M1'), (r'$=2ab\left[\theta+\frac{1}{2}\sin 2\theta\right]_0^{\frac{\pi}{2}}$', 'A1'), (r'$=2ab\times\frac{\pi}{2}$', 'A1'), AG], 'Find the area in the first quadrant and multiply by 4. Use a double angle formula for the square of the cosine.')
        l, s = r.int(8, 30)*2, r.int(4, 25)*2
        sa, sc = R(l, 2), R(s, 2)
        need(sc < sa*R(9, 10) and sc > sa*R(1, 4))
        B2 = sa**2-sc**2
        ar = mp.pi*sa*mp.sqrt(F_(B2))
        ask(q, T('<p>A gardener ties the ends of a rope of length $§$ metres to two posts that are $§$ metres apart. They keep the rope tight with a stick and draw a closed curve on the ground. Find the area enclosed by the curve.</p>', q.g('l', l), q.g('s', s)), 3, 'ii', W(ar), [(f'$a={sa}$ and $c={sc}$', 'A1', (2*sa, l), (2*sc, s)), (rf'$b=\sqrt{{{sa}^2-{sc}^2}}={dots(mp.sqrt(F_(B2)))}$', 'M1', (sp.sqrt(sa**2-sc**2), sp.sqrt(B2))), (f'${approx(ar)}$ square metres', 'A1')], 'The length of the rope is the constant sum of the two distances. The posts are the two fixed points.')
    else:
        q.stem = aim('the tangents, normals and triangles of a curve on which the product of the coordinates is constant') + T(r'<p>Let $c>0$. The curve $H$ has equation $y=\dfrac{c^2}{x}$, for $x\neq0$. The point $P\left(p,\,\dfrac{c^2}{p}\right)$ is on $H$.</p>')
        show(q, T(r'<p>Show that the tangent to $H$ at $P$ has equation $c^2x+p^2y=2c^2p$.</p>'), 3, 'i', [(r'$\frac{\mathrm{d}y}{\mathrm{d}x}=-\frac{c^2}{x^2}$', 'A1'), (r'$y-\frac{c^2}{p}=-\frac{c^2}{p^2}\left(x-p\right)$', 'M1'), (r'$p^2y-c^2p=-c^2x+c^2p$', 'A1'), AG], 'Find the gradient at P and multiply the equation of the line by p².')
        show(q, T('<p>The tangent meets the axes at $A$ and $B$. Show that $P$ is the midpoint of $[AB]$.</p>'), 3, 'ii', [(r'$A\left(2p,\,0\right)$ and $B\left(0,\,\frac{2c^2}{p}\right)$', 'A1A1'), (r'the midpoint is $\left(p,\,\frac{c^2}{p}\right)$, which is $P$', 'A1'), AG], 'Put y = 0 and then x = 0 into the equation of the tangent.')
        ask(q, T('<p>Find, in terms of $c$, the area of triangle $OAB$, where $O$ is the origin.</p>'), 2, 'iii', ('expr', 2*c_**2, '2c^2'), [(r'$\frac{1}{2}\times2p\times\frac{2c^2}{p}$', 'M1'), ('$2c^2$', 'A1')], 'The triangle has a right angle at O. The value of p cancels, so the area is the same for every tangent.')
        show(q, T(r'<p>The normal to $H$ at $P$ meets $H$ again at the point with $x$-coordinate $s$. Show that $s=-\dfrac{c^4}{p^3}$.</p>'), 5, 'i', [(r'the gradient of the normal is $\frac{p^2}{c^2}$', 'A1'), (r'the gradient of the line through the two points is $\frac{\frac{c^2}{s}-\frac{c^2}{p}}{s-p}$', 'M1'), (r'$=-\frac{c^2}{sp}$', 'A1'), (r'$-\frac{c^2}{sp}=\frac{p^2}{c^2}$', 'M1A1'), AG], 'Find the gradient of the chord between two points of the curve. It must be equal to the gradient of the normal.')
        c2, p = r.choice([2, 3, 4, 5, 6, 8, 10, 12]), r.choice([1, 2, 3, 4])
        ss = R(-c2*c2, p**3)
        need(c2 != p*p)
        P1, P2 = (R(p), R(c2, p)), (ss, R(c2)/ss)
        dd = mp.sqrt(F_((P1[0]-P2[0])**2+(P1[1]-P2[1])**2))
        ask(q, T(r'<p>The normal to the curve $y=\dfrac{§}{x}$ at the point where $x=§$ meets the curve again at $Q$. Find the distance between these two points.</p>', q.g('c2', c2), q.g('p', p)), 3, 'ii', W(dd), [(rf'$s=-\frac{{{c2}^2}}{{{p}^3}}={tx(ss)}$', 'M1', (ss*p**3, -c2**2)), (rf'the points are $\left({tx(P1[0])},\,{tx(P1[1])}\right)$ and $\left({tx(P2[0])},\,{tx(P2[1])}\right)$', 'A1', (P1[0]*P1[1], c2), (P2[0]*P2[1], c2)), (f'${approx(dd)}$', 'A1')], 'The number in the numerator is c². Use the result of the part before and then the distance formula.')
        show(q, T(r'<p>The points $P$, $Q$ and $R$ on $H$ have $x$-coordinates $p$, $q$ and $r$, which are all different. Show that the line through $P$ that is perpendicular to $(QR)$ has equation $y=\dfrac{qr}{c^2}\left(x-p\right)+\dfrac{c^2}{p}$.</p>'), 3, 'i', [(r'the gradient of $(QR)$ is $-\frac{c^2}{qr}$', 'M1A1'), (r'so the perpendicular gradient is $\frac{qr}{c^2}$', 'A1'), ('the line passes through $P$, so it has the given equation', 'AG')], 'The gradient of a chord is found in the same way as in part (b)(i).')
        show(q, T(r'<p>Show that this line passes through the point $D$ of $H$ that has $x$-coordinate $-\dfrac{c^4}{pqr}$.</p>'), 3, 'ii', [(r'$y=\frac{qr}{c^2}\left(-\frac{c^4}{pqr}-p\right)+\frac{c^2}{p}$', 'M1'), (r'$=-\frac{c^2}{p}-\frac{pqr}{c^2}+\frac{c^2}{p}=-\frac{pqr}{c^2}$', 'A1'), (r'this is $\frac{c^2}{x}$ for $x=-\frac{c^4}{pqr}$, so the point is on $H$', 'A1'), AG], 'Put the x-coordinate into the equation of the line and compare with the y-coordinate on the curve.')
        show(q, T('<p>Explain why the three perpendicular lines from the vertices of triangle $PQR$ to the opposite sides all pass through $D$.</p>'), 2, 'iii', [(r'the $x$-coordinate of $D$ does not change when $p$, $q$ and $r$ are exchanged', 'R1'), ('so the same calculation shows that the lines through $Q$ and $R$ also pass through $D$', 'R1')], 'Look at the symmetry of the product pqr.')
        k1 = r.int(2, 9)
        ask(q, T('<p>Let $p,\\,q>0$. The region under $H$ between $x=p$ and $x=q$ has the same area as the region between $x=§p$ and $x=w$, where $w>§p$. Find $w$ in terms of $q$.</p>', q.g('k1', k1), q.g('k1', k1)), 4, None, ('expr', k1*q_, f'w={k1}q'), [(r'the area is $\int_p^q\frac{c^2}{x}\,\mathrm{d}x=c^2\ln\frac{q}{p}$', 'M1A1'), (rf'$\ln\frac{{q}}{{p}}=\ln\frac{{w}}{{{k1}p}}$', 'M1'), (f'$w={k1}q$', 'A1')], 'The area depends only on the ratio of the two limits.')


@family('p3.inequalities', 'Inequalities', {'means_of_many': ['AHL1.15', 'SL5.8', 'SL1.7', 'SL2.7'], 'scalar_products': ['AHL3.13', 'SL2.7', 'AHL3.18', 'SL4.3'], 'compound_growth': ['AHL1.15', 'SL5.8', 'AHL5.13', 'SL1.4']}, (3,), '3', {'means_of_many': 5, 'scalar_products': 5, 'compound_growth': 5}, points='')
def inequalities(q, r, route):
    if route == 'means_of_many':
        q.stem = aim('the connection between the sum and the product of positive numbers') + T(r'<p>For positive numbers $a_1,\,a_2,\,\ldots,\,a_n$, let $A=\dfrac{a_1+a_2+\ldots+a_n}{n}$ and $G=\left(a_1a_2\cdots a_n\right)^{\frac{1}{n}}$.</p>')
        show(q, T(r'<p>Show that $G\leq A$ when $n=2$, by considering $\left(\sqrt{a_1}-\sqrt{a_2}\right)^2$.</p>'), 2, 'i', [(r'$a_1-2\sqrt{a_1a_2}+a_2\geq0$', 'M1'), (r'$\sqrt{a_1a_2}\leq\frac{a_1+a_2}{2}$', 'A1'), AG], 'Expand the square. It is never negative.')
        pe = r.int(5, 40)*4
        ask(q, T('<p>A rectangle has perimeter $§$. Use this result to find its greatest possible area.</p>', q.g('pe', pe)), 2, 'ii', V(R(pe*pe, 16)), [(rf'the mean of the two sides is ${pe//4}$, so $\sqrt{{a_1a_2}}\leq{pe//4}$', 'M1', (R(pe, 4), pe//4)), (f'${tx(R(pe*pe, 16))}$', 'A1')], 'The two sides have a fixed sum. Their product is the area.')
        show(q, T(r'<p>Let $f(x)=x-1-\ln x$, for $x>0$. Show that $\ln x\leq x-1$ for all $x>0$.</p>'), 4, 'i', [(r"$f'(x)=1-\frac{1}{x}$", 'A1'), (r"$f'(x)=0$ only at $x=1$", 'M1'), (r"$f'(x)<0$ for $x<1$ and $f'(x)>0$ for $x>1$, so there is a minimum at $x=1$".replace('<', LT).replace('>', GT), 'R1'), (r'the least value is $f(1)=0$, so $f(x)\geq0$', 'A1'), AG], 'Find the least value of the difference of the two sides.')
        show(q, T(r'<p>By putting $x=\dfrac{a_i}{A}$ for $i=1,\,2,\,\ldots,\,n$ into this inequality, show that $G\leq A$ for all $n\in\mathbb{Z}^+$.</p>'), 5, 'ii', [(r'$\ln\frac{a_i}{A}\leq\frac{a_i}{A}-1$', 'M1'), (r'adding gives $\sum\ln\frac{a_i}{A}\leq\frac{a_1+\ldots+a_n}{A}-n$', 'M1'), (r'the right side is $\frac{nA}{A}-n=0$', 'A1'), (r'the left side is $\ln\frac{a_1a_2\cdots a_n}{A^n}$', 'A1'), (r'so $a_1a_2\cdots a_n\leq A^n$', 'A1'), AG], 'Add the n inequalities. On the left, combine the logarithms.')
        show(q, T('<p>State when $G=A$.</p>'), 1, 'iii', [('when all the numbers are equal', 'A1')], 'The inequality with the logarithm is an equality only at x = 1.')
        sfc = r.int(2, 30)*r.choice([6, 12, 10, 25])
        vm = (mp.mpf(sfc)/6)**mp.mpf(1.5)
        ask(q, T('<p>A closed box in the shape of a cuboid has edges of length $x$, $y$ and $z$, and its surface area is $§$. By using the three numbers $xy$, $yz$ and $zx$, find the greatest possible volume of the box.</p>', q.g('sf', sfc)), 4, 'i', W(vm), [(rf'$xy+yz+zx={tx(R(sfc, 2))}$', 'A1'), (rf'$\left(x^2y^2z^2\right)^{{\frac{{1}}{{3}}}}\leq\frac{{{tx(R(sfc, 2))}}}{{3}}$', 'M1A1'), (f'${approx(vm)}$', 'A1')], 'The product of the three numbers is the square of the volume. Their sum is half of the surface area.')
        cc = r.int(1, 30)*2
        mv = 3*mp.cbrt(mp.mpf(cc)**2/4)
        ask(q, T(r'<p>By writing $x^2+\dfrac{§}{x}$ as a sum of three terms whose product is constant, find the least value of $x^2+\dfrac{§}{x}$ for $x>0$.</p>', q.g('cc', cc), q.g('cc', cc)), 4, 'ii', W(mv), [(rf'$x^2+\frac{{{cc//2}}}{{x}}+\frac{{{cc//2}}}{{x}}$', 'M1A1', (R(cc, 2), cc//2)), (rf'$\geq3\sqrt[3]{{{(cc//2)**2}}}$', 'A1'), (f'${approx(mv)}$', 'A1')], 'Divide the fraction into two equal parts. The powers of x then cancel in the product.')
        show(q, T(r'<p>Use the numbers $1,\,2,\,\ldots,\,n$ to show that $n!<\left(\dfrac{n+1}{2}\right)^n$ for $n>1$.</p>'), 4, None, [(r'$A=\frac{1}{n}\times\frac{n\left(n+1\right)}{2}=\frac{n+1}{2}$', 'M1A1'), (r'$G=\left(n!\right)^{\frac{1}{n}}$', 'A1'), ('the numbers are not all equal, so $G$ is less than $A$', 'R1'), AG], 'Find the sum with the formula for an arithmetic series. The product is a factorial.')
    elif route == 'scalar_products':
        va, vb = r'\boldsymbol{a}', r'\boldsymbol{b}'
        q.stem = aim('an inequality that comes from the scalar product, and some of its uses')
        show(q, T(rf'<p>Use the formula for the scalar product with the angle between two vectors to show that $\left({va}\cdot{vb}\right)^2\leq\left|{va}\right|^2\left|{vb}\right|^2$.</p>'), 2, 'i', [(rf'$\left({va}\cdot{vb}\right)^2=\left|{va}\right|^2\left|{vb}\right|^2\cos^2\theta$', 'M1'), (r'$\cos^2\theta\leq1$', 'R1'), AG], 'Square the formula. The square of a cosine is at most 1.')
        p, qq, s = [r.nz(-6, 6) for _ in range(3)]
        n2 = p*p+qq*qq+s*s
        need(len({abs(p), abs(qq), abs(s)}) > 1 and all(abs(v) > 1 for v in (p, qq, s)))
        fx = lin([(p, 'x'), (qq, 'y'), (s, 'z')])
        rr = r.int(2, 9)
        z_ = sp.Symbol('z')
        gf = lambda: q.g('F', p*x+qq*y+s*z_, fx)
        ask(q, T('<p>Hence find the greatest value of $§$ when $x^2+y^2+z^2=§$.</p>', gf(), q.g('r2', rr*rr)), 3, 'ii', V(rr*sp.sqrt(n2)), [(rf'$\left({fx}\right)^2\leq\left({p*p}+{qq*qq}+{s*s}\right)\left(x^2+y^2+z^2\right)$', 'M1'), (rf'$={n2}\times{rr*rr}$', 'A1', ((p*p+qq*qq+s*s)*rr*rr, n2*rr*rr)), (f'${tx(rr*sp.sqrt(n2))}$', 'A1')], 'Choose one vector with the coefficients and one with x, y and z.')
        show(q, T('<p>Explain, using vectors, for which point $(x,\\,y,\\,z)$ this greatest value occurs.</p>'), 2, 'iii', [('the angle between the vectors must be $0$', 'R1'), (rf'so $(x,\,y,\,z)$ is a positive multiple of the vector $\left({p},\,{qq},\,{s}\right)$ with length ${rr}$', 'A1')], 'The cosine is 1 when the vectors have the same direction.')
        d = r.int(2, 9)*r.choice([1, 2, 5])
        lam = R(d, n2)
        ask(q, T('<p>The plane $\\mathit{\\Pi}$ has equation $§=§$. Use the inequality to find the least value of $x^2+y^2+z^2$ for points on this plane.</p>', gf(), q.g('d', d)), 3, 'i', V(R(d*d, n2)), [(rf'${d}^2\leq{n2}\left(x^2+y^2+z^2\right)$', 'M1A1'), (f'${tx(R(d*d, n2))}$', 'A1')], 'The left side of the inequality is now a known number.')
        show(q, T('<p>State what the square root of this value represents.</p>'), 1, 'ii', [('the shortest distance from the origin to the plane', 'A1')], 'The expression is the square of the distance from the origin.')
        show(q, T(r'<p>For real numbers $a_1,\,\ldots,\,a_n$ and $b_1,\,\ldots,\,b_n$, where the $a_i$ are not all zero, let $Q(t)=\displaystyle\sum_{i=1}^{n}\left(a_it+b_i\right)^2$. By considering the number of real roots of $Q(t)=0$, show that $\left(\displaystyle\sum_{i=1}^{n}a_ib_i\right)^2\leq\left(\displaystyle\sum_{i=1}^{n}a_i^2\right)\left(\displaystyle\sum_{i=1}^{n}b_i^2\right)$.</p>'), 6, 'i', [(r'$Q(t)=t^2\sum a_i^2+2t\sum a_ib_i+\sum b_i^2$', 'M1A1'), (r'$Q(t)\geq0$ for all $t$, because it is a sum of squares', 'R1'), ('so the quadratic equation has at most one real root, and its discriminant is not positive', 'R1'), (r'$4\left(\sum a_ib_i\right)^2-4\sum a_i^2\sum b_i^2\leq0$', 'M1A1'), AG], 'Expand the squares to get a quadratic function of t. It is never negative, so what does this say about the discriminant?')
        show(q, T(r'<p>Deduce that $\left(\displaystyle\sum_{i=1}^{n}a_i\right)^2\leq n\displaystyle\sum_{i=1}^{n}a_i^2$.</p>'), 2, 'ii', [('attempt to choose $b_i=1$ for all $i$', 'M1'), (r'$\sum b_i^2=n$', 'A1'), AG], 'Choose a simple value for every b.')
        m, S1 = r.int(5, 30), r.int(20, 200)
        ask(q, T(r'<p>The sum of $§$ real numbers is $§$. Find the least possible value of the sum of their squares.</p>', q.g('m', m), q.g('S1', S1)), 2, 'iii', W(F_(R(S1*S1, m))), [(rf'$\frac{{{S1}^2}}{{{m}}}$', 'M1', (R(S1**2, m), R(S1**2, m))), (f'${approx(F_(R(S1*S1, m)))}$', 'A1')], 'Use the result of the part before.')
        show(q, T(r'<p>Use part (c)(i) to show that $\left(x+y+z\right)\left(\dfrac{1}{x}+\dfrac{1}{y}+\dfrac{1}{z}\right)\geq9$ for positive $x$, $y$ and $z$.</p>'), 3, 'i', [(r'chooses $a_1=\sqrt{x}$ and $b_1=\frac{1}{\sqrt{x}}$, and in the same way for $y$ and $z$', 'M1'), (r'each product $a_ib_i$ is $1$', 'A1'), (r'so $\left(1+1+1\right)^2\leq\left(x+y+z\right)\left(\frac{1}{x}+\frac{1}{y}+\frac{1}{z}\right)$', 'A1'), AG], 'Choose square roots, so that the squares give the two brackets.')
        T3 = r.int(2, 20)*3
        ask(q, T(r'<p>Find the least value of $\dfrac{1}{x}+\dfrac{1}{y}+\dfrac{1}{z}$ when $x$, $y$ and $z$ are positive and $x+y+z=§$, and state the values of $x$, $y$ and $z$ for which it occurs.</p>', q.g('T3', T3)), 2, 'ii', V(R(9, T3)), [(rf'$\frac{{9}}{{{T3}}}={tx(R(9, T3))}$', 'A1'), (f'when all three are equal to ${T3//3}$', 'A1')], 'Divide the inequality by the known sum. By symmetry, all three numbers are equal.')
    else:
        q.stem = aim('what happens when interest is added more and more often') + T(r'<p>For $n\in\mathbb{Z}^+$, let $e_n=\left(1+\dfrac{1}{n}\right)^n$.</p>')
        m = r.choice([5, 8, 10, 12, 20, 25, 50])
        v = (1+mp.mpf(1)/m)**m
        ask(q, T('<p>Find the value of $e_{§}$.</p>', q.g('m', m)), 1, 'i', W(v), [(f'${approx(v)}$', 'A1')], 'Put the number into the formula.')
        show(q, T(r'<p>Use mathematical induction to prove that $\left(1+x\right)^n\geq1+nx$ for all $n\in\mathbb{Z}^+$, where $x>-1$.</p>'), 6, 'ii', [('for $n=1$, both sides are $1+x$', 'A1'), (r'assume that $\left(1+x\right)^k\geq1+kx$', 'M1'), (r'$\left(1+x\right)^{k+1}\geq\left(1+kx\right)\left(1+x\right)$, because $1+x$ is positive', 'M1'), (r'$=1+\left(k+1\right)x+kx^2$', 'A1', ((1+k*x)*(1+x), 1+(k+1)*x+k*x**2)), (r'$\geq1+\left(k+1\right)x$, because $kx^2\geq0$', 'R1'), ('true for $n=1$, and if true for $n=k$ then true for $n=k+1$, so true for all $n\\in\\mathbb{Z}^+$', 'R1')], 'Multiply the assumption by 1 + x. This is allowed because it is positive.')
        show(q, T(r'<p>Hence show that $e_n\geq2$ for all $n\in\mathbb{Z}^+$.</p>'), 1, 'iii', [(r'uses $x=\frac{1}{n}$: $e_n\geq1+n\times\frac{1}{n}=2$', 'A1'), AG], 'Choose x so that the left side becomes the expression in the question.')
        show(q, T(r'<p>Show that $\ln\left(1+u\right)>\dfrac{u}{1+u}$ for all $u>0$.</p>'), 4, 'i', [(r'let $h(u)=\ln\left(1+u\right)-\frac{u}{1+u}$', 'M1'), (r"$h'(u)=\frac{1}{1+u}-\frac{1}{\left(1+u\right)^2}=\frac{u}{\left(1+u\right)^2}$", 'A1', (1/(1+x)-1/(1+x)**2, x/(1+x)**2)), (f"$h'(u){GT}0$ for $u{GT}0$, so $h$ is increasing", 'R1'), (f'$h(0)=0$, so $h(u){GT}0$ for $u{GT}0$', 'R1'), AG], 'Show that the difference of the two sides starts at zero and increases.')
        show(q, T(r'<p>Let $f(x)=x\ln\left(1+\dfrac{1}{x}\right)$ for $x>0$. Show that $f$ is an increasing function, and explain why this means that $e_{n+1}>e_n$.</p>'), 5, 'ii', [(r"$f'(x)=\ln\left(1+\frac{1}{x}\right)+x\times\frac{-\frac{1}{x^2}}{1+\frac{1}{x}}$", 'M1'), (r"$=\ln\left(1+\frac{1}{x}\right)-\frac{1}{x+1}$", 'A1'), (r'with $u=\frac{1}{x}$, $\frac{u}{1+u}=\frac{1}{x+1}$', 'M1'), (f"so $f'(x){GT}0$ by part (b)(i)", 'R1'), (rf'$f(n)=\ln e_n$, and $\ln$ is increasing, so $e_{{n+1}}{GT}e_n$', 'R1')], 'Use the product rule. Then compare with the inequality in the part before, with u = 1/x.')
        show(q, T(r'<p>Use l’Hôpital’s rule to show that $\displaystyle\lim_{x\to\infty}f(x)=1$, and hence find the limit of $e_n$ as $n\to\infty$.</p>'), 4, 'iii', [(r'$f(x)=\frac{\ln\left(1+\frac{1}{x}\right)}{\frac{1}{x}}$', 'M1'), (r'$\lim_{x\to\infty}\frac{-\frac{1}{x^2}\times\frac{1}{1+\frac{1}{x}}}{-\frac{1}{x^2}}$', 'A1'), (r'$=\lim_{x\to\infty}\frac{1}{1+\frac{1}{x}}=1$', 'A1'), (r'so $e_n\to\mathrm{e}$', 'A1')], 'Write the product as a quotient of two functions that approach zero.')
        A, i_ = r.int(2, 50)*1000, r.choice(['2', '2.5', '3', '3.5', '4', '4.5', '5', '6'])
        yr = r.int(5, 20)
        j = mp.mpf(i_)/100
        lim = A*mp.exp(j*yr)
        need(lim < 10**6)
        ask(q, T(r'<p>An amount of $§$ euros is invested for $§$ years at a nominal annual interest rate of $§\%$, compounded $n$ times per year. Find the value that the final amount approaches as $n\to\infty$.</p>', q.g('A', A), q.g('yr', yr), q.g('i', i_)), 3, 'i', W(lim), [(rf'final amount $={A}\left(1+\frac{{{dstr_(j)}}}{{n}}\right)^{{{yr}n}}$', 'M1'), (rf'approaches ${A}\,\mathrm{{e}}^{{{dstr_(j*yr)}}}$', 'A1'), (f'${approx(lim)}$ euros', 'A1')], 'Compare the bracket with the limit in part (b). The rate and the number of years go into the exponent.')
        gap = r.choice([1, 2, 5, 10])
        fa = lambda w: A*(1+j/w)**(yr*w)
        w = 1
        while lim-fa(w) >= gap:
            w += 1
        need(4 < w < 400 and abs(lim-fa(w)-gap) > .002*gap and abs(lim-fa(w-1)-gap) > .002*gap)
        ask(q, T('<p>Find the least value of $n$ for which the final amount is less than $§$ euros below this limit.</p>', q.g('gap', gap)), 3, 'ii', V(one_(w), f'n={w}'), [(rf'${dots(lim)}-{A}\left(1+\frac{{{dstr_(j)}}}{{n}}\right)^{{{yr}n}}{LT}{gap}$', 'M1'), (f'the difference is ${dots(lim-fa(w-1))}$ for the value ${w-1}$, and ${dots(lim-fa(w))}$ for the value ${w}$', 'A1'), (f'$n={w}$', 'A1')], ('Use the unrounded limit and a table of values.', 'Functions → table, with the difference as the function.'))


def dstr_(v):
    s = mp.nstr(v, 10)
    return s[:-2] if s.endswith('.0') else s


@family('p3.random_paths', 'Games, walks and meetings', {'playing_until_broke': ['SL4.6', 'SL1.8', 'AHL4.13', 'SL1.7'], 'back_to_the_start': ['SL4.8', 'AHL1.10', 'AHL1.15', 'AHL4.14'], 'meeting': ['AHL4.14', 'SL4.6', 'SL5.11', 'SL4.8']}, (3,), '3', {'playing_until_broke': 5, 'back_to_the_start': 5, 'meeting': 4}, points='')
def random_paths(q, r, route):
    if route == 'playing_until_broke':
        nm = r.choice(['Ada', 'Tomas', 'Yuki', 'Priya', 'Marek', 'Lucia'])
        p = r.choice(['0.4', '0.45', '0.48', '0.42', '0.46', '0.44', '0.47', '0.43'])
        P0 = mp.mpf(p)
        rho = (1-P0)/P0
        W_ = lambda i, N: (rho**i-1)/(rho**N-1)
        q.stem = aim('the chance of reaching a target before all the money is lost') + T(f'<p>{nm} plays a game many times. In each game they win $1$ euro with probability $p$ or lose $1$ euro with probability $1-p$, where $0<p<1$. The games are independent. {nm} stops when they have $N$ euros or when they have no money left. Let $w_i$ be the probability that they reach $N$ euros when they start with $i$ euros.</p>')
        show(q, T(r'<p>Show that $w_1=\dfrac{p^2}{1-p(1-p)}$ when $N=3$.</p>'), 4, 'i', [('to win from $1$ euro, the results are win, win, or win, lose and then win from $1$ euro again', 'R1'), (r'$p^2+p\left(1-p\right)p^2+p^2\left(1-p\right)^2p^2+\ldots$', 'M1A1'), (r'infinite geometric series with common ratio $p\left(1-p\right)$', 'A1'), AG], 'After a win and a loss the player is back at the start. List the ways to win and add them.')
        v3 = P0**2/(1-P0*(1-P0))
        ask(q, T('<p>Find this probability when $p=§$.</p>', q.g('p', p)), 1, 'ii', W(v3), [(f'${approx(v3)}$', 'A1')], 'Put the value of p into the formula.')
        show(q, T('<p>Explain why $w_i=p\\,w_{i+1}+(1-p)w_{i-1}$ for $0<i<N$, and write down the values of $w_0$ and $w_N$.</p>'), 3, 'i', [('after one game the player has $i+1$ euros with probability $p$ or $i-1$ euros with probability $1-p$', 'R1'), ('the later games do not depend on the first one, so the probabilities from there are $w_{i+1}$ and $w_{i-1}$', 'R1'), ('$w_0=0$ and $w_N=1$', 'A1')], 'Think about what can happen in the first game only.')
        show(q, T(r'<p>Show that $w_i=\dfrac{i}{N}$ satisfies all of these conditions when $p=\dfrac{1}{2}$.</p>'), 3, 'ii', [(r'$\frac{1}{2}\times\frac{i+1}{N}+\frac{1}{2}\times\frac{i-1}{N}$', 'M1'), (r'$=\frac{i}{N}$', 'A1'), (r'$\frac{0}{N}=0$ and $\frac{N}{N}=1$', 'A1'), AG], 'Check the rule and the two values at the ends.')
        show(q, T(r'<p>For $p\neq\dfrac{1}{2}$, let $\rho=\dfrac{1-p}{p}$. Show that $w_i=\dfrac{1-\rho^i}{1-\rho^N}$ satisfies all of these conditions.</p>'), 5, 'iii', [(r'it is enough to show that $\rho^i=p\rho^{i+1}+\left(1-p\right)\rho^{i-1}$', 'M1'), (r'$p\rho^{i+1}=\left(1-p\right)\rho^i$', 'A1'), (r'$\left(1-p\right)\rho^{i-1}=p\rho^i$', 'A1'), (r'the sum is $\left(1-p+p\right)\rho^i=\rho^i$', 'A1'), (r'$w_0=\frac{1-1}{1-\rho^N}=0$ and $w_N=1$', 'A1'), AG], 'The constant parts satisfy the rule already. Use the definition of ρ to simplify each power.')
        N = r.int(8, 30)
        g = r.choice(['0.5', '0.6', '0.7', '0.75', '0.8'])
        i = r.int(3, N-2)
        ask(q, T(f'<p>Let $p=§$ and $N=§$. Find the probability that {nm} reaches the target when they start with $§$ euros.</p>', q.g('p', p), q.g('N', N), q.g('i', i)), 2, 'i', W(W_(i, N)), [(rf'$\rho={dots(rho)}$', '(A1)'), (f'${approx(W_(i, N))}$', 'A1')], ('Find ρ first and keep its full value.', 'Store ρ, then calculate the fraction.'))
        need(W_(i, N) > .004)
        j = 1
        while W_(j, N) <= mp.mpf(g):
            j += 1
        need(j < N and all(abs(W_(s, N)-mp.mpf(g)) > .003 for s in (j-1, j)))
        ask(q, T('<p>For the same values of $p$ and $N$, find the least starting amount for which this probability is greater than $§$.</p>', q.g('g', g)), 2, 'ii', V(one_(j)), [(f'$w_{{{j-1}}}={dots(W_(j-1, N))}$ and $w_{{{j}}}={dots(W_(j, N))}$', 'M1'), (f'${j}$ euros', 'A1')], ('Make a table of the probabilities.', 'Functions → table.'))
        show(q, T(r'<p>The target is twice the starting amount, so that $N=2i$. Show that $w_i=\dfrac{1}{1+\rho^i}$ for $p\neq\dfrac{1}{2}$.</p>'), 2, 'i', [(r'$1-\rho^{2i}=\left(1-\rho^i\right)\left(1+\rho^i\right)$', 'M1'), (r'$\frac{1-\rho^i}{\left(1-\rho^i\right)\left(1+\rho^i\right)}$', 'A1'), AG], 'Factorize the denominator as a difference of squares.')
        i2 = r.int(5, 20)
        ask(q, T(f'<p>{nm} has $§$ euros and wants to double this amount. Find the probability that they succeed with bets of $1$ euro when $p=§$.</p>', q.g('i2', i2), q.g('p', p)), 2, 'ii', W(1/(1+rho**i2)), [(rf'$\frac{{1}}{{1+{dots(rho)}^{{{i2}}}}}$'.replace(dots(rho)+'^', rf'\left({dots(rho)}\right)^'), 'M1', (1/(1+rho**i2), 1/(1+rho**i2))), (f'${approx(1/(1+rho**i2))}$', 'A1')], 'Use the formula from the part before.')
        need(1/(1+rho**i2) > .001)
        show(q, T(f'<p>{nm} could also put the whole amount on one single game with the same probability of winning. Determine which method gives the better chance of doubling the money when $p<\\dfrac{{1}}{{2}}$.</p>'), 3, 'iii', [(r'one single game succeeds with probability $p=\frac{1}{1+\rho}$', 'M1'), (rf'$p{LT}\frac{{1}}{{2}}$ gives $\rho{GT}1$, so $\rho^i{GT}\rho$ for $i{GT}1$', 'R1'), ('so the single game is better', 'A1')], 'Write p in terms of ρ. Then compare the two denominators.')
    elif route == 'back_to_the_start':
        q.stem = aim('how often a random walk returns to the place where it started') + T(r'<p>A counter starts at $0$ on the number line. In each step it moves $1$ to the right or $1$ to the left, each with probability $\dfrac{1}{2}$, and the steps are independent. Let $S_n$ be its position after $n$ steps, and let $b_n=\mathrm{P}(S_{2n}=0)$.</p>')
        ask(q, T('<p>Find $b_1$ and $b_2$.</p>'), 2, 'i', ('tuple', (R(1, 2), R(3, 8)), r'b_1=\frac{1}{2},\;b_2=\frac{3}{8}', dict(names=('b₁', 'b₂'))), [(r'$b_1=\frac{1}{2},\;b_2=\frac{3}{8}$', 'A1A1')], 'List the equally likely sequences of steps. Half of the steps must go in each direction.')
        cb = r'\left(\begin{matrix}2n\\n\end{matrix}\right)'
        show(q, T(rf'<p>Show that $b_n=\dfrac{{1}}{{4^n}}{cb}$, and explain why $S_n$ cannot be $0$ when $n$ is odd.</p>'), 4, 'ii', [('to be at $0$ after $2n$ steps, exactly $n$ steps must go to the right', 'R1'), (rf'${cb}\left(\frac{{1}}{{2}}\right)^n\left(\frac{{1}}{{2}}\right)^n$', 'M1A1'), ('for $S_n=0$ the numbers of steps to the right and to the left are equal, so the total number of steps is even', 'R1')], 'The number of steps to the right has a binomial distribution.')
        show(q, T(r'<p>Let $Y$ be the number of steps to the right in the first $n$ steps. Show that $\mathrm{E}(S_n)=0$ and $\mathrm{Var}(S_n)=n$.</p>'), 4, 'i', [(r'$S_n=Y-\left(n-Y\right)=2Y-n$', 'M1A1'), (r'$\mathrm{E}(S_n)=2\times\frac{n}{2}-n=0$', 'A1'), (r'$\mathrm{Var}(S_n)=2^2\times\frac{n}{4}=n$', 'A1'), AG], 'Write the position in terms of Y. Then use the mean and variance of a binomial distribution.')
        n1 = r.int(10, 60)*2
        d = r.int(2, 8)*2
        lo = (n1-d)//2
        v = sum(mp.binomial(n1, j) for j in range(lo, n1-lo+1))/mp.mpf(2)**n1
        need(.2 < v < .95)
        ask(q, T(r'<p>Find the probability that the counter is at most $§$ units from $0$ after $§$ steps.</p>', q.g('d', d), q.g('n1', n1)), 3, 'ii', W(v), [(rf'$-{d}\leq2Y-{n1}\leq{d}$', 'M1'), (rf'${Pr}\left({lo}\leq Y\leq{n1-lo}\right)$', 'A1', (2*lo-n1, -d)), (f'${approx(v)}$', 'A1')], ('Change the condition for the position into a condition for Y.', 'Distributions → Binomial → interval between two values.'))
        show(q, T(r'<p>Show that $\dfrac{b_{n+1}}{b_n}=\dfrac{2n+1}{2n+2}$.</p>'), 3, 'i', [(r'$\frac{b_{n+1}}{b_n}=\frac{1}{4}\times\frac{\left(2n+2\right)!}{\left(\left(n+1\right)!\right)^2}\times\frac{\left(n!\right)^2}{\left(2n\right)!}$', 'M1'), (r'$=\frac{\left(2n+2\right)\left(2n+1\right)}{4\left(n+1\right)^2}$', 'A1', ((2*n+2)*(2*n+1)/(4*(n+1)**2), (2*n+1)/(2*n+2))), (r'$=\frac{2n+1}{2\left(n+1\right)}$', 'A1'), AG], 'Write the binomial coefficients with factorials and cancel.')
        show(q, T(r'<p>Use mathematical induction to prove that $b_n\leq\dfrac{1}{\sqrt{2n+1}}$ for all $n\in\mathbb{Z}^+$.</p>'), 6, 'ii', [(r'$n=1$: $\frac{1}{2}\leq\frac{1}{\sqrt{3}}$ is true, because $\sqrt{3}<2$'.replace('<', LT), 'A1'), (r'assume that $b_k\leq\frac{1}{\sqrt{2k+1}}$', 'M1'), (r'$b_{k+1}\leq\frac{2k+1}{2k+2}\times\frac{1}{\sqrt{2k+1}}=\frac{\sqrt{2k+1}}{2k+2}$', 'A1'), (r'it is enough to show that $\left(2k+1\right)\left(2k+3\right)\leq\left(2k+2\right)^2$', 'M1'), (r'$4k^2+8k+3\leq4k^2+8k+4$ is true', 'A1'), ('true for $n=1$, and if true for $n=k$ then true for $n=k+1$, so true for all $n\\in\\mathbb{Z}^+$', 'R1')], 'Use the ratio from the part before. Compare the squares of the two positive numbers at the end.')
        e = r.choice(['0.01', '0.02', '0.03', '0.04', '0.05', '0.06', '0.08'])
        ns = (1/mp.mpf(e)**2-1)/2
        M = int(mp.floor(ns))+1
        need(abs(ns-mp.nint(ns)) > .01)
        ask(q, T('<p>Find the least value of $n$ for which part (c)(ii) guarantees that $b_n<§$.</p>', q.g('e', e)), 2, 'iii', V(one_(M), f'n={M}'), [(rf'$\frac{{1}}{{\sqrt{{2n+1}}}}{LT}{e}$', 'M1'), (f'$n={M}$', 'A1')], 'Make the upper limit smaller than the number, and take the first whole number that works.')
        m = r.int(3, 12)
        bm = mp.binomial(2*m, m)/mp.mpf(4)**m
        ask(q, T('<p>A counter moves in a plane. In each step both coordinates change, and each of them changes in the same way as above, independently of the other. Find the probability that the counter is at the origin after $§$ steps.</p>', q.g('m2', 2*m)), 3, None, W(bm**2), [('both coordinates must be $0$, so the probability is the square of the probability for one of them', 'R1'), (rf'$b_{{{m}}}={dots(bm)}$', 'A1'), (f'${approx(bm**2)}$', 'A1')], 'The two coordinates are independent, so multiply the probabilities.')
    else:
        a, b = r.choice([('Ana', 'Ben'), ('Mia', 'Leo'), ('Zoe', 'Omar'), ('Nora', 'Finn')])
        H = r.choice([30, 40, 45, 60, 90, 120])
        w = r.int(H//10, H//3)
        q.stem = aim('the chance that two people who arrive at random times meet') + T(f'<p>{a} and {b} agree to meet. Each of them arrives at a random time, and their arrival times $X$ and $Y$, measured in units of the whole meeting period, are independent. Each time is equally likely to be anywhere between $0$ and $1$, so the point $(X,\\,Y)$ is equally likely to be anywhere in a square of area $1$. The probability that the point is in a region of the square is the area of this region.</p>')
        q.figure = Plane(190, 180).seg((0, 0), (4, 0)).seg((4, 0), (4, 4)).seg((4, 4), (0, 4)).seg((0, 4), (0, 0)).seg((1.2, 0), (4, 2.8)).seg((0, 1.2), (2.8, 4)).text((0, 0), '0', -7, 9).text((4, 0), '1', 3, 13).text((0, 4), '1', -9, 0).svg()
        q.stem += '{FIG}'
        show(q, T(r'<p>Each person waits for a time $w$, where $0<w<1$, and then leaves. The diagram shows the lines $y=x+w$ and $y=x-w$. Show that the probability that they meet is $1-(1-w)^2$.</p>'), 4, 'i', [(r'they meet when $\left|X-Y\right|\leq w$, which is the region between the two lines', 'R1'), (r'the other two regions are right-angled triangles with sides $1-w$', 'A1'), (r'$1-2\times\frac{1}{2}\left(1-w\right)^2$', 'M1A1'), AG], 'Find the area of the two corners where they do not meet.')
        pm = 1-(1-R(w, H))**2
        ask(q, T('<p>The meeting period is $§$ minutes long, and each person waits for $§$ minutes. Find the probability that they meet.</p>', q.g('H', H), q.g('w', w)), 2, 'ii', W(F_(pm)), [(rf'$w=\frac{{{w}}}{{{H}}}$', '(M1)'), (f'${approx(F_(pm))}$', 'A1')], 'Write the waiting time as a fraction of the whole period.')
        g = r.choice(['0.5', '0.6', '0.7', '0.75', '0.8', '0.9'])
        need(abs(F_(pm)-mp.mpf(g)) > .01)
        wt = H*(1-mp.sqrt(1-mp.mpf(g)))
        ask(q, T('<p>Find how many minutes each person must wait in this period of $§$ minutes so that the probability that they meet is $§$.</p>', q.g('H', H), q.g('g', g)), 3, 'iii', W(wt), [(rf'$\left(1-w\right)^2={dstr_(1-mp.mpf(g))}$', 'M1', ((1-wt/H)**2, 1-mp.mpf(g))), (f'$w={dots(wt/H)}$', 'A1'), (f'${approx(wt)}$ minutes', 'A1')], 'Solve for the fraction w first. Then change it into minutes.')
        show(q, T(r'<p>Let $D=\left|X-Y\right|$ be the time between the two arrivals. Show that the probability density function of $D$ is $f(d)=2(1-d)$, for $0\leq d\leq1$.</p>'), 2, 'i', [(r'$\mathrm{P}(D\leq d)=1-\left(1-d\right)^2$', 'M1'), (r'differentiating gives $2\left(1-d\right)$', 'A1'), AG], 'Part (a) gives the probability that D is at most d. Differentiate it.')
        ask(q, r'<p>Find the exact values of $\mathrm{E}(D)$ and $\mathrm{Var}(D)$.</p>', 4, 'ii', ('tuple', (R(1, 3), R(1, 18)), r'\mathrm{E}(D)=\frac{1}{3},\;\mathrm{Var}(D)=\frac{1}{18}', dict(names=('mean', 'variance'))), [(r'$\int_0^12d\left(1-d\right)\,\mathrm{d}d=\frac{1}{3}$', 'M1A1'), (r'$\int_0^12d^2\left(1-d\right)\,\mathrm{d}d=\frac{1}{6}$', 'A1'), (r'$\mathrm{E}(D)=\frac{1}{3},\;\mathrm{Var}(D)=\frac{1}{18}$', 'A1')], 'Integrate d and then the square of d, multiplied by the density. Subtract the square of the mean.')
        show(q, T(r'<p>A stick of length $1$ is broken at the two points $X$ and $Y$. The three pieces can form a triangle if no piece is longer than $\dfrac{1}{2}$. Write down three inequalities for $X$ and $Y$ in the case $X<Y$. Hence show that the probability that the pieces can form a triangle is $\dfrac{1}{4}$.</p>'), 6, None, [(r'the pieces are $X$, $Y-X$ and $1-Y$', 'M1'), (r'$X\leq\frac{1}{2}$, $\;Y\geq\frac{1}{2}$ and $Y-X\leq\frac{1}{2}$', 'A1A1'), (r'in the square this is a right-angled triangle with sides $\frac{1}{2}$, with area $\frac{1}{8}$', 'M1A1'), (r'the case $X>Y$ gives the same area by symmetry, so the probability is $2\times\frac{1}{8}$'.replace('>', GT), 'R1'), AG], 'Write each piece in terms of X and Y. Draw the three lines in the square and find the area of the region.')
        show(q, T(r'<p>Show that $\mathrm{P}(X^2+Y^2\leq1)=\dfrac{\pi}{4}$.</p>'), 2, 'i', [('the region is a quarter of a circle with radius $1$', 'M1'), (r'its area is $\frac{1}{4}\times\pi\times1^2$', 'A1'), AG], 'Recognise the equation of a circle.')
        N = r.choice([200, 400, 500, 1000, 2000])
        e = r.choice(['0.05', '0.1'])
        E = mp.mpf(e)
        lo, hi = N*(mp.pi-E)/4, N*(mp.pi+E)/4
        need(min(abs(lo-mp.nint(lo)), abs(hi-mp.nint(hi))) > .02)
        i1, i2 = int(mp.ceil(lo)), int(mp.floor(hi))
        P0 = mp.pi/4
        pr = sum(mp.binomial(N, j)*P0**j*(1-P0)**(N-j) for j in range(i1, i2+1))
        ask(q, T(r'<p>A computer chooses $§$ random points in the square and counts the number $C$ of points with $X^2+Y^2\leq1$. It uses $\dfrac{4C}{§}$ as an estimate of $\pi$. Find the probability that the estimate is less than $§$ away from $\pi$.</p>', q.g('N', N), q.g('N', N), q.g('e', e)), 4, 'ii', W(pr), [(rf'$C$ has a binomial distribution with $n={N}$ and $p=\frac{{\pi}}{{4}}$', 'M1'), (f'${dots(lo)}{LT}C{LT}{dots(hi)}$', 'A1'), (rf'${Pr}\left({i1}\leq C\leq{i2}\right)$', 'A1'), (f'${approx(pr)}$', 'A1')], ('Change the condition for the estimate into a condition for the number of points. This number is an integer.', 'Distributions → Binomial → interval between two values.'))
