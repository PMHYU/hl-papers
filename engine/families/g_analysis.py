import math
import re
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes

R = sp.Rational
x, n, b, k, u, h, y, m = sp.symbols('x n b k u h y m')
F_ = lambda v: mp.mpf(str(sp.N(v, 30)))
fr = lambda a, c: rf'\frac{{{a}}}{{{c}}}'
cf = lambda c: '' if c == 1 else '-' if c == -1 else tx(c)
ex = lambda s: rf'\mathrm{{e}}^{{{s}}}'
OR = r' &nbsp; <b>or</b> &nbsp; '


def T(s, *vals):
    out = re.sub(r'\d+', lambda d: S(d[0]), s)
    assert out.count('§') == len(vals), s
    for v in vals:
        out = out.replace('§', v, 1)
    return out


def aim(s):
    return f'<p class="aim"><b>This question asks you to investigate {s}.</b></p>'


def sci(v):
    e = int(mp.floor(mp.log10(v)))
    return rf'{float(v/mp.mpf(10)**e):.2f}\times 10^{{{e}}}'


@family('p3.iteration', 'Approximating roots step by step',
        {'square_roots': ['SL5.4', 'SL1.8', 'SL2.10', 'SL1.6'], 'tangent_method': ['SL5.4', 'SL5.1', 'AHL5.12', 'SL1.8', 'SL2.10'], 'fixed_points': ['AHL1.15', 'SL1.3', 'SL2.10', 'SL5.4', 'SL1.8']},
        (3,), '3', {'square_roots': 4, 'tangent_method': 4, 'fixed_points': 5}, points='')
def iteration(q, r, route):
    if route == 'square_roots':
        N = r.choice([v for v in range(3, 90) if math.isqrt(v)**2 != v])
        x0 = math.isqrt(N) + r.int(-1, 3)
        need(x0 >= 1 and x0*x0 != N)
        rt = mp.sqrt(N)
        st = lambda v: (v + N/v)/2
        x1 = R(x0*x0 + N, 2*x0)
        x2 = st(x1)
        need(x2.q < 10**7 and .04 < F_(x1) - rt < 1.2)
        q.stem = aim('a method for finding approximate values of square roots, and how quickly it works') + T(r'<p>Let $N$ be a positive integer that is not a square number. A sequence is defined by a first value $x_0$, where $x_0\in\mathbb{Z}^+$, and the rule</p><p class="eq">$x_{n+1}=\dfrac{1}{2}\left(x_n+\dfrac{N}{x_n}\right)$, for $n\geq 0$.</p>')
        P = q.part(T('<p>Consider $N=§$ and $x_0=§$. Find the value of $x_1$ and the value of $x_2$.</p>', q.g('N', N), q.g('x0', x0)), 2, sub='i').ans('value', x1, names=('x₁',)).ans('value', F_(x2), sf=True, names=('x₂',))
        P.step(rf'$x_1=\frac{{1}}{{2}}\left({x0}+\frac{{{N}}}{{{x0}}}\right)={tx(x1)}$', 'A1', (R(1, 2)*(x0 + R(N, x0)), x1)).step(f'$x_2={approx(F_(x2))}$', 'A1').note('Substitute carefully once, then let the calculator repeat the rule.', 'Sequences → recurrence, or type the rule with Ans and press EXE again.')
        P = q.part(T(r'<p>Given that the sequence converges to a positive number $L$, show that $L=\sqrt{N}$.</p>'), 2, sub='ii').proof()
        P.step(r'$L=\frac{1}{2}\left(L+\frac{N}{L}\right)$', 'M1').step('$2L^2=L^2+N$, so $L^2=N$ and $L$ is positive', 'A1').step(r'$L=\sqrt{N}$', 'AG').note('At the limit, two consecutive terms are equal. Replace both of them by L.')
        P = q.part(T(r'<p>Let $f(x)=x^2-N$. Show that the tangent to the graph of $f$ at the point where $x=x_n$ meets the $x$-axis at the point where $x=x_{n+1}$.</p>'), 4).proof()
        P.step("$f'(x_n)=2x_n$", 'A1').step(r'attempt to find the equation of the tangent: $y-\left(x_n^2-N\right)=2x_n\left(x-x_n\right)$', 'M1A1').step(r'when $y=0$, $x=x_n-\frac{x_n^2-N}{2x_n}=\frac{x_n^2+N}{2x_n}$', 'A1', (u - (u*u - n)/(2*u), (u*u + n)/(2*u))).step(r'$x=\frac{1}{2}\left(x_n+\frac{N}{x_n}\right)=x_{n+1}$', 'AG')
        P.note('Treat the nth term as a constant. Write the tangent, then put y = 0.')
        P = q.part(T(r'<p>Let $e_n=x_n-\sqrt{N}$ be the error in the $n$th approximation.</p><p>Show that $e_{n+1}=\dfrac{e_n^2}{2x_n}$.</p>'), 3, sub='i').proof()
        P.step(r'$e_{n+1}=\frac{x_n^2+N}{2x_n}-\sqrt{N}$', 'M1').step(r'$=\frac{x_n^2-2\sqrt{N}\,x_n+N}{2x_n}$', 'A1', ((u*u + n*n)/(2*u) - n, (u*u - 2*n*u + n*n)/(2*u))).step(r'$=\frac{\left(x_n-\sqrt{N}\right)^2}{2x_n}$', 'A1', ((u*u - 2*n*u + n*n)/(2*u), (u-n)**2/(2*u))).step('given result', 'AG').note('Write everything over one denominator and look for a perfect square.')
        P = q.part(T(r'<p>Hence explain why $x_n>\sqrt{N}$ for all $n\geq 1$.</p>'), 2, sub='ii').proof()
        P.step('$x_0$ is positive, so every $x_n$ is positive', 'R1').step(r'$e_n\neq 0$, because $x_n$ is rational and $\sqrt{N}$ is irrational, so $\frac{e_n^2}{2x_n}>0$ and $e_{n+1}>0$', 'R1').note('A square divided by a positive number is positive. Say why it cannot be zero.')
        P = q.part(T(r'<p>Show that $x_{n+1}<x_n$ for all $n\geq 1$.</p>'), 3, sub='iii').proof()
        P.step(r'$x_{n+1}-x_n=\frac{N-x_n^2}{2x_n}$', 'M1A1', ((u + n/u)/2 - u, (n - u*u)/(2*u))).step(r'$x_n^2>N$ from part (c)(ii), so the difference is negative', 'R1').step('$x_{n+1}<x_n$', 'AG').note('To compare two terms, look at the sign of their difference.')
        P = q.part(T(r'<p>Deduce that $e_{n+1}<\dfrac{e_n^2}{2\sqrt{N}}$ for all $n\geq 1$.</p>'), 1, sub='i').proof().step(r'$x_n>\sqrt{N}$, and a smaller positive denominator gives a larger fraction', 'R1').note('Only the denominator has changed. Compare the two denominators.')
        B = [F_(x1) - rt]
        lim = r.choice([8, 10, 12, 15, 20])
        while B[-1] >= mp.mpf(10)**-lim:
            B.append(B[-1]**2/(2*rt))
        K = len(B)
        need(K >= 4 and B[-1] < mp.mpf(10)**-lim*mp.mpf('.8') and B[-2] > mp.mpf(10)**-lim*mp.mpf('1.3'))
        P = q.part(T(r'<p>For $N=§$ and $x_0=§$, use the inequality in part (d)(i) repeatedly, starting from the value of $e_1$, to find the least value of $n$ for which it guarantees that $e_n<10^{§}$.</p>', q.g('N', N), q.g('x0', x0), q.g('lim', -lim)), 4, sub='ii').ans('value', sp.Integer(K), f'n={K}')
        P.step(rf'$e_1={dots(B[0])}$', 'A1').step(rf'attempt to use the inequality more than once: $e_2<{sci(B[1])}$', 'M1').step(rf'$e_{{{K-1}}}<{sci(B[-2])}$ and $e_{{{K}}}<{sci(B[-1])}$', 'A1').step(f'$n={K}$', 'A1').note('The number of correct decimal places roughly doubles at each step. Square the last bound and divide again.', 'Type the first error, then Ans²/(2√N) and press EXE repeatedly.')
        M = r.choice([v for v in range(3, 70) if round(v**(1/3))**3 != v])
        c0 = max(1, round(M**(1/3))) + r.int(0, 1)
        cs = lambda v: (2*v**3 + M)/(3*v*v)
        c2 = cs(cs(F_(c0)))
        P = q.part(T(r'<p>The method in part (b) is now used with $g(x)=x^3-M$, where $M>0$ and $x_0>0$. Show that this gives the rule $x_{n+1}=\dfrac{2x_n^3+M}{3x_n^2}$.</p>'), 2, sub='i').proof()
        P.step(r'$x_{n+1}=x_n-\frac{x_n^3-M}{3x_n^2}$', 'M1A1', (u - (u**3 - n)/(3*u*u), (2*u**3 + n)/(3*u*u))).step('given result', 'AG').note('Use the same tangent method with the new function: x minus f divided by its derivative.')
        P = q.part(T(r'<p>Use this rule with $M=§$ and $x_0=§$ to find $x_2$.</p>', q.g('M', M), q.g('c0', c0)), 2, sub='ii').ans('value', c2, sf=True).step(rf'$x_1={dots(cs(F_(c0)))}$', '(A1)', (cs(F_(c0)), R(2*c0**3 + M, 3*c0*c0))).step(rf'$x_2={approx(c2)}$', 'A1').note('Keep the unrounded value of the first step.')
        P = q.part(T(r'<p>Use the same method to suggest a rule for finding an approximate value of $\sqrt[k]{M}$, where $k\in\mathbb{Z}$, $k\geq 2$.</p>'), 2, sub='iii').proof()
        P.step(r'$x_{n+1}=\frac{(k-1)x_n^k+M}{k\,x_n^{k-1}}$', 'A1A1', (u - (u**k - n)/(k*u**(k-1)), ((k-1)*u**k + n)/(k*u**(k-1)))).step(r'<i>Award <b>A1</b> for the numerator and <b>A1</b> for the denominator. Accept equivalent forms.</i>').note('Compare the rules for k = 2 and k = 3 and look at what happens to each number.')
    elif route == 'tangent_method':
        q.stem = (aim('a method that uses tangents to find approximate roots of equations, and some cases in which the method fails')
                  + T(r"<p>Let $f$ be a differentiable function and let $x_0$ be a first approximation to a root of $f(x)=0$. For $n\geq 0$, the tangent to the graph of $y=f(x)$ at the point where $x=x_n$ meets the $x$-axis at the point where $x=x_{n+1}$. This is called the <b>tangent method</b>.</p>") + '{FIG}')
        c0 = lambda v: v*v/4 - 1
        q.figure = (Axes(-.5, 4.3, -1.3, 3.4, 300, 210).plot(c0).line(3.6, 0, 3.6, c0(3.6)).line(1.9, 1.8*(1.9-2.3556), 4.2, 1.8*(4.2-2.3556), dash=False)
                    .dot(3.6, c0(3.6)).xtick(3.6, 'x₀').xtick(2.3556, 'x₁', 7).label(4.05, 3.1, 'y = f(x)', -14, -2, 'end').svg())
        P = q.part(T(r"<p>Show that $x_{n+1}=x_n-\dfrac{f(x_n)}{f'(x_n)}$, where $f'(x_n)\neq 0$.</p>"), 2, sub='i').proof()
        P.step(r"tangent: $y-f(x_n)=f'(x_n)\left(x-x_n\right)$", 'M1').step(r"$-f(x_n)=f'(x_n)\left(x_{n+1}-x_n\right)$", 'A1').step('given result', 'AG').note('Write the equation of the tangent, then use the fact that y = 0 at the next approximation.')
        p, c = r.int(1, 9), r.int(3, 40)
        f = x**3 + p*x - c
        fF = lambda v: v**3 + p*v - c
        a0 = next(i for i in range(0, 9) if fF(i+1) > 0)
        need(fF(a0) < 0 and a0 >= 1)
        ft = f'x^3+{cf(p)}x-{c}'
        P = q.part(T("<p>Consider $f(x)=§$. Show that the equation $f(x)=0$ has exactly one real root, and that this root lies between § and §.</p>".replace('§ and §', '$§$ and $§$'), q.g('f', f, ft), q.g('a0', a0), q.g('a1', a0+1)), 4, sub='ii').proof()
        P.step(rf"$f'(x)=3x^2+{p}$, which is always positive", 'A1', (sp.diff(f, x), 3*x*x + p)).step('$f$ is always increasing, so there is at most one real root', 'R1').step(f'$f({a0})={fF(a0)}$ and $f({a0+1})={fF(a0+1)}$', 'A1', (f.subs(x, a0), fF(a0)), (f.subs(x, a0+1), fF(a0+1))).step(f'the sign changes and $f$ is continuous, so there is a root between ${a0}$ and ${a0+1}$', 'R1')
        P.note('Two arguments are needed. A sign change shows that a root exists, and an increasing function cannot have two.')
        nx = lambda v: v - fF(v)/(3*v*v + p)
        v1 = nx(mp.mpf(a0))
        v2 = nx(v1)
        e1 = R(a0) - R(fF(a0), 3*a0*a0 + p)
        need(e1.q > 1)
        P = q.part(T('<p>Use the tangent method with $x_0=§$ to find $x_1$ and $x_2$.</p>', q.g('a0', a0)), 3, sub='iii').ans('value', v1, sf=True, names=('x₁',)).ans('value', v2, sf=True, names=('x₂',))
        P.step(rf'$x_1={a0}-\frac{{{fF(a0)}}}{{{3*a0*a0+p}}}$', '(M1)', (a0 - R(fF(a0), 3*a0*a0 + p), e1)).step(f'$x_1={approx(v1)}$', 'A1').step(f'$x_2={approx(v2)}$', 'A1').note('Use the unrounded value of the first approximation to find the second.', 'Store the value, or use Ans in the rule and press EXE again.')
        d = r.int(2, 9)
        gg = x**3 - 2*d*d*x + 2*d**3
        gt = f'x^3-{2*d*d}x+{2*d**3}'
        P = q.part(T('<p>Consider $g(x)=§$. The tangent method is used to solve $g(x)=0$, with $x_0=0$. Find $x_1$ and $x_2$, and describe what happens to the later approximations.</p>', q.g('gg', gg, gt)), 4, sub='i').ans('value', sp.Integer(d), names=('x₁',)).ans('value', sp.Integer(0), names=('x₂',))
        P.step(rf'$x_1=0-\frac{{{2*d**3}}}{{-{2*d*d}}}={d}$', 'M1A1', (R(2*d**3, 2*d*d), d)).step(rf'$x_2={d}-\frac{{{d**3}}}{{{d*d}}}=0$', 'A1', (gg.subs(x, d), d**3), (sp.diff(gg, x).subs(x, d), d*d)).step(f'the values are alternately $0$ and ${d}$, so the method never gets closer to the root', 'R1').note('When a value comes back, the whole pattern repeats. Say that the sequence does not converge.')
        s_ = d*mp.sqrt(mp.mpf(2)/3)
        P = q.part(T('<p>Find the two values of $x_0$ for which $x_1$ does not exist.</p>'), 2, sub='ii').ans('set', [s_, -s_], rf'x_0=\pm {sf3(s_)}', sf=True).step(f"$g'(x_0)=0$, so $3x_0^2-{2*d*d}=0$", 'M1').step(rf'$x_0=\pm {sf3(s_)}$ &nbsp; $(\pm {dots(s_)})$', 'A1', (3*s_**2, 2*d*d)).note('The method fails when the tangent is horizontal, because it never meets the x-axis.')
        o = r.choice([3, 5, 7, 9])
        P = q.part(T(r'<p>Consider $h(x)=x^{\frac{1}{§}}$, where $x\in\mathbb{R}$. The only root of $h(x)=0$ is $x=0$, and $h$ is differentiable for $x\neq 0$. Show that the tangent method gives $x_{n+1}=§x_n$ when $x_n\neq 0$.</p>', q.g('o', o), q.g('o1', 1-o)), 3, sub='i').proof()
        P.step(rf"$h'(x)=\frac{{1}}{{{o}}}x^{{\frac{{1}}{{{o}}}-1}}$", 'A1', (R(1, o) - 1, R(1-o, o))).step(rf'$x_{{n+1}}=x_n-\frac{{x_n^{{\frac{{1}}{{{o}}}}}}}{{\frac{{1}}{{{o}}}x_n^{{\frac{{1}}{{{o}}}-1}}}}$', 'M1').step(f'$=x_n-{o}x_n$', 'A1', (u - o*u, (1-o)*u)).step(f'$x_{{n+1}}={1-o}x_n$', 'AG').note('Divide the powers of x by subtracting the indices. Only a multiple of the nth term is left.')
        P = q.part(T('<p>Hence explain why the tangent method fails for $h$ for every first value $x_0\\neq 0$.</p>'), 2, sub='ii').proof()
        P.step(f'the values form a geometric sequence with common ratio ${1-o}$', 'R1').step(f'$|{1-o}|>1$, so the distance from the root increases at every step', 'R1').note('Name the type of sequence and look at the size of its common ratio.')
        a_, s = r.int(-6, 9, avoid=(0,)), r.int(3, 6)
        w = r.int(1, 4)
        rat = R(s-1, s)
        tol = r.choice(['0.01', '0.001', '0.0001'])
        nn = mp.log(F_(R(tol))/w)/mp.log(F_(rat))
        K = int(mp.ceil(nn))
        need(.04 < nn - mp.floor(nn) < .96)
        kt = lambda z: rf'\left({z}{signed(-a_)}\right)'
        P = q.part(T('<p>Consider $k(x)=§$. The equation $k(x)=0$ has only one root. Show that $x_{n+1}§=§\\left(x_n§\\right)$ when $x_n§\\neq 0$.</p>'.replace('$x_n§\\neq 0$', '$x_n\\neq §$'), q.g('kf', (x-a_)**s, kt('x') + f'^{s}'), S(signed(-a_)), q.g('rat', rat, rf'\dfrac{{{s-1}}}{{{s}}}'), S(signed(-a_)), q.g('a', a_)), 3, sub='i').proof()
        P.step(rf'$x_{{n+1}}=x_n-\frac{{{kt("x_n")}^{s}}}{{{s}{kt("x_n")}^{{{s-1}}}}}$', 'M1A1').step(rf'$x_{{n+1}}=x_n-\frac{{1}}{{{s}}}{kt("x_n")}$', 'A1', (u - (u-a_)**s/(s*(u-a_)**(s-1)), u - (u-a_)/s)).step(f'subtracting ${a_}$ from both sides gives the result' if a_ > 0 else f'adding ${-a_}$ to both sides gives the result', 'AG').note('Cancel the common powers before you try to simplify anything else.')
        P = q.part(T('<p>Given that $x_0=§$, find the least value of $n$ for which $x_n$ is within § of the root.</p>'.replace('within §', 'within $§$'), q.g('w0', a_+w), q.g('tol', tol)), 3, sub='ii').ans('value', sp.Integer(K), f'n={K}')
        P.step(rf'${"" if w == 1 else str(w)+chr(92)+"times "}\left({tx(rat)}\right)^n<{tol}$', 'M1').step(f'$n>{dots(nn)}$', 'A1', (w*F_(rat)**nn, F_(R(tol)))).step(f'$n={K}$', 'A1').note('The distances from the root form a geometric sequence. Solve the inequality and round up.')
    else:
        q.stem = (aim('sequences in which each term is a function of the term before, and the number that such a sequence approaches')
                  + T('<p>Let $g$ be a function and let $x_0$ be a given number. A sequence is defined by $x_{n+1}=g(x_n)$, for $n\\geq 0$. A number $L$ for which $g(L)=L$ is called a <b>fixed point</b> of $g$.</p>'))
        d = r.int(3, 9)
        p = R(r.int(1, d-1), d)*r.choice([1, 1, -1])
        L = r.int(-6, 12, avoid=(0,))
        c = L*(1-p)
        X0 = L + r.int(1, 12)*r.choice([1, -1])
        need(X0 != 0)
        gt = lin([(p, 'x'), (c, '')])
        P = q.part(T('<p>Consider $g(x)=§$. Find the fixed point of $g$.</p>', q.g('g1', p*x + c, gt)), 2, sub='i').ans('value', sp.Integer(L), f'L={L}').step(f'${lin([(p, "L"), (c, "")])}=L$', 'M1', (p*L + c, L)).step(f'$L={L}$', 'A1').note('Replace both the input and the output by the same letter and solve.')
        sL = signed(-L)
        P = q.part(T('<p>Show that $x_{n+1}§=§\\left(x_n§\\right)$.</p>', S(sL), q.g('p', p), S(sL)), 2, sub='ii').proof()
        P.step(f'$x_{{n+1}}{sL}={lin([(p, "x_n"), (c, "")])}{sL}$', 'M1').step(f'$={lin([(p, "x_n"), (-p*L, "")])}$', 'A1', (c - L, -p*L)).step(rf'$x_{{n+1}}{sL}={tx(p)}\left(x_n{sL}\right)$', 'AG').note('Subtract the fixed point from both sides, then take out the common factor.')
        ansx = L + (X0-L)*p**n
        gd = X0 - L
        at = f'{L}{"+" if gd > 0 else "-"}{"" if abs(gd) == 1 else abs(gd)}\\left({tx(p)}\\right)^n'
        P = q.part(T('<p>Hence find an expression for $x_n$ in terms of $n$, given that $x_0=§$, and state why the sequence converges.</p>', q.g('X0', X0)), 3, sub='iii').ans('expr', ansx, at)
        P.step(f'recognises that the values of $x_n{sL}$ form a geometric sequence', 'M1').step(f'$x_n={at}$', 'A1').step(rf'the common ratio ${tx(p)}$ is between $-1$ and $1$, so its powers tend to $0$', 'R1').note('Find the first term and the common ratio of the differences, then add the fixed point back.')
        t = r.int(2, 9)
        C = t*(t-1)
        P = q.part(T('<p>Consider $g(x)=§$, where $x\\geq 0$, with $x_0=0$. Show that $§$ is the only fixed point of $g$.</p>', q.g('g2', sp.sqrt(x + C), rf'\sqrt{{x+{C}}}'), q.g('t', t)), 3, sub='i').proof()
        P.step(f'$L^2=L+{C}$', 'M1').step(rf'$\left(L-{t}\right)\left(L+{cf(t-1)}\right)=0$'.replace('+)', '+1)') if t > 2 else r'$\left(L-2\right)\left(L+1\right)=0$', 'A1', (sp.expand((x-t)*(x+t-1)), x*x - x - C)).step(rf'$L\geq 0$, so $L={t}$ is the only fixed point', 'R1').note('Squaring can add a false solution. Give a reason for rejecting the negative one.')
        P = q.part(T('<p>Use mathematical induction to prove that $x_n<§$ for all $n\\in\\mathbb{N}$.</p>', q.g('t', t)), 5, sub='ii').proof()
        P.step(f'for $n=0$: $x_0=0<{t}$, so the statement is true for $n=0$', 'A1').step(f'assumes that $x_k<{t}$ for some $k\\in\\mathbb{{N}}$', 'M1').step(rf'$x_{{k+1}}=\sqrt{{x_k+{C}}}<\sqrt{{{t}+{C}}}$', 'M1').step(rf'$=\sqrt{{{t*t}}}={t}$, so the statement is true for $n=k+1$', 'A1', (t + C, t*t)).step('true for $n=0$, and true for $n=k$ implies true for $n=k+1$, so true for all $n\\in\\mathbb{N}$', 'R1')
        P.note('Use the assumption inside the square root. An increasing function keeps the inequality in the same direction.')
        P = q.part(T('<p>By considering $x_{n+1}^2-x_n^2$, show that the sequence is increasing.</p>'), 3, sub='iii').proof()
        P.step(f'$x_{{n+1}}^2-x_n^2=x_n+{C}-x_n^2$', 'M1').step(rf'$=\left({t}-x_n\right)\left(x_n+{t-1}\right)$', 'A1', (sp.expand((t-x)*(x+t-1)), x + C - x*x)).step(rf'both factors are positive, because $0\leq x_n<{t}$, and the terms are not negative, so $x_{{n+1}}>x_n$', 'R1').note('Factorize, then use the result of part (b)(ii) to decide the sign of each factor.')
        A = R(r.int(10, 29), 20)
        aF = F_(A)
        at_ = str(float(A))
        L2 = root(lambda v: aF*mp.cos(v) - v, 0, mp.pi/2)
        sl = -aF*mp.sin(L2)
        fac = r.choice([100, 1000, 10000])
        nn = mp.log(mp.mpf(1)/fac)/mp.log(abs(sl))
        K = int(mp.ceil(nn))
        need(.5 < abs(sl) < .93 and .06 < nn - mp.floor(nn) < .94 and K < 60)
        P = q.part(T('<p>Consider $g(x)=§\\cos x$, for $0\\leq x\\leq\\frac{\\pi}{2}$. Find the fixed point, $L$, of $g$, and find $g\'(L)$.</p>', q.g('A', at_)), 3, sub='i').ans('value', L2, f'L={sf3(L2)}', sf=True, names=('L',)).ans('value', sl, sf=True, names=("g'(L)",), band=-aF*mp.sin(mp.mpf(sf3(L2))))
        ac = '' if A == 1 else at_
        P.step(rf'attempt to solve ${ac}\cos x=x$', '(M1)').step(f'$L={approx(L2)}$', 'A1', (aF*mp.cos(L2), L2)).step(rf"$g'(L)=-{ac}\sin\left({dots(L2)}\right)={approx(sl)}$", 'A1').note('The fixed point is where the graph meets the line y = x.', 'Grapher: plot the function and y = x, then Calculate → Intersection. Use radians.')
        P = q.part(T("<p>When $x_n$ is close to $L$, the graph of $g$ is close to its tangent at $x=L$. Use this to explain why $x_{n+1}-L\\approx g'(L)\\left(x_n-L\\right)$.</p>"), 2, sub='ii').proof()
        P.step(r"the tangent at $x=L$ is $y=L+g'(L)\left(x-L\right)$, because $g(L)=L$", 'M1').step(r"so $x_{n+1}=g(x_n)\approx L+g'(L)\left(x_n-L\right)$", 'A1').step('given result', 'AG').note('Write the equation of the tangent at the fixed point and use it in place of the function.')
        P = q.part(T('<p>Hence estimate the least number of steps needed to reduce the distance between $x_n$ and $L$ to less than $\\dfrac{1}{§}$ of its value, when $x_n$ is already close to $L$.</p>', q.g('fac', fac)), 3, sub='iii').ans('value', sp.Integer(K), str(K))
        P.step(rf'$\left({dots(abs(sl))}\right)^k<\frac{{1}}{{{fac}}}$', 'M1').step(f'$k>{dots(nn)}$', 'A1', (abs(sl)**nn, mp.mpf(1)/fac)).step(f'${K}$ steps', 'A1').note('Each step multiplies the distance by the size of the gradient at L. Solve an exponential inequality and round up.')
        Ls = root(lambda v: v*mp.tan(v) - 1, mp.mpf('.5'), mp.mpf('1.2'))
        P = q.part(T("<p>Now consider $g(x)=B\\cos x$, where $B>0$ and $0\\leq x\\leq\\frac{\\pi}{2}$. Let $L$ be the fixed point of $g$. In general, the sequence does not converge when $g'(L)<-1$. Find the value of $B$ for which $g'(L)=-1$.</p>"), 4).ans('value', Ls/mp.cos(Ls), f'B={sf3(Ls/mp.cos(Ls))}', sf=True)
        P.step(r'$B\cos L=L$ and $B\sin L=1$', 'M1').step(r'$L\tan L=1$', 'A1').step(f'$L={dots(Ls)}$', '(A1)', (Ls*mp.tan(Ls), 1)).step(f'$B={approx(Ls/mp.cos(Ls))}$', 'A1').note('There are two conditions and two unknowns. Divide one equation by the other to remove B.', 'Solve x tan x = 1 graphically in radians, then use either equation to find B.')



@family('p3.integrals', 'Families of integrals',
        {'factorials': ['AHL5.16', 'AHL1.15', 'AHL5.13', 'AHL4.14'], 'sine_powers': ['AHL5.16', 'SL5.11', 'AHL5.12', 'SL2.10'], 'symmetric': ['AHL5.16', 'AHL4.14', 'SL1.9', 'SL5.10']},
        (3,), '3', {'factorials': 5, 'sine_powers': 5, 'symmetric': 5}, points='')
def integrals(q, r, route):
    if route == 'factorials':
        q.stem = (aim('a family of integrals connected with factorials, and use it to study a continuous random variable')
                  + T(r'<p>For $n\in\mathbb{N}$, let $I_n=\displaystyle\lim_{b\to\infty}\int_0^b x^n\mathrm{e}^{-x}\,\mathrm{d}x$. You may use the fact that $\displaystyle\lim_{b\to\infty}b^n\mathrm{e}^{-b}=0$ for all $n\geq 0$. In particular, $I_0=1$.</p>'))
        P = q.part(T(r'<p>Use integration by parts to show that $\displaystyle\int_0^b x\,\mathrm{e}^{-x}\,\mathrm{d}x=§$.</p>', q.g('J1', 1 - (b+1)*sp.exp(-b), r'1-(b+1)\mathrm{e}^{-b}')), 3, sub='i').proof()
        P.step(r'attempt to use integration by parts with $u=x$', 'M1').step(r'$=\left[-x\,\mathrm{e}^{-x}\right]_0^b+\int_0^b\mathrm{e}^{-x}\,\mathrm{d}x$', 'A1', (sp.diff(-x*sp.exp(-x), x), -sp.exp(-x) + x*sp.exp(-x))).step(r'$=-b\,\mathrm{e}^{-b}-\mathrm{e}^{-b}+1$', 'A1', (-b*sp.exp(-b) - sp.exp(-b) + 1, 1 - (b+1)*sp.exp(-b))).step('given result', 'AG').note('Differentiate x and integrate the exponential. Watch the two minus signs.')
        P = q.part(T('<p>Hence find the value of $I_1$.</p>'), 1, sub='ii').ans('value', sp.Integer(1), 'I_1=1').step(r'$I_1=1$, since $\left(b+1\right)\mathrm{e}^{-b}\to 0$', 'A1').note('Both parts of the bracket multiplied by the exponential tend to zero.')
        P = q.part(T(r'<p>Show that $I_n=n\,I_{n-1}$ for all $n\in\mathbb{Z}^+$.</p>'), 4).proof()
        P.step(r'attempt to use integration by parts on $\int_0^b x^n\mathrm{e}^{-x}\,\mathrm{d}x$', 'M1').step(r'$=\left[-x^n\mathrm{e}^{-x}\right]_0^b+n\int_0^b x^{n-1}\mathrm{e}^{-x}\,\mathrm{d}x$', 'A1A1', (sp.diff(-x**5*sp.exp(-x), x), x**5*sp.exp(-x) - 5*x**4*sp.exp(-x))).step(r'$-b^n\mathrm{e}^{-b}\to 0$ as $b\to\infty$, and the term at $0$ is $0$', 'R1').step('$I_n=n\\,I_{n-1}$', 'AG').note('Repeat part (a) with a general power. Say what happens to the bracket as b tends to infinity.')
        P = q.part(T(r'<p>Use mathematical induction to prove that $I_n=n!$ for all $n\in\mathbb{N}$.</p>'), 5).proof()
        P.step('for $n=0$: $I_0=1$ and $0!=1$, so the statement is true for $n=0$', 'A1').step(r'assumes that $I_k=k!$ for some $k\in\mathbb{N}$', 'M1').step(r'$I_{k+1}=\left(k+1\right)I_k$', 'M1').step(r'$=\left(k+1\right)k!=\left(k+1\right)!$, so the statement is true for $n=k+1$', 'A1', (6*sp.factorial(5), sp.factorial(6))).step('true for $n=0$, and true for $n=k$ implies true for $n=k+1$, so true for all $n\\in\\mathbb{N}$', 'R1').note('Part (b) gives you the inductive step. Start from n = 0, because the statement includes it.')
        P = q.part(T(r'<p>Let $a>0$. Use the substitution $u=ax$ to show that $\displaystyle\lim_{b\to\infty}\int_0^b x^n\mathrm{e}^{-ax}\,\mathrm{d}x=\dfrac{n!}{a^{n+1}}$.</p>'), 3).proof()
        P.step(r'$x=\frac{u}{a}$ and $\mathrm{d}x=\frac{1}{a}\,\mathrm{d}u$', 'M1').step(r'$\int_0^{ab}\left(\frac{u}{a}\right)^n\mathrm{e}^{-u}\,\frac{1}{a}\,\mathrm{d}u$', 'A1').step(r'$=\frac{1}{a^{n+1}}\int_0^{ab}u^n\mathrm{e}^{-u}\,\mathrm{d}u$, and $ab\to\infty$', 'A1').step('given result', 'AG').note('Change every x, the differential and the limits. Then take the constants outside.')
        a, p = r.choice([R(1, 2), R(1, 3), R(1, 4), R(1, 5), sp.Integer(2), sp.Integer(3), sp.Integer(4), sp.Integer(5), R(3, 2), R(2, 3), R(5, 2)]), r.int(1, 4)
        c = a**(p+1)/sp.factorial(p)
        ctx = r.choice(['The time, $X$ minutes, that a customer waits in a queue', 'The lifetime, $X$ years, of a machine part', 'The time, $X$ hours, needed to repair a machine', 'The distance, $X$ km, between two faults in a cable'])
        ea = ex('-' + (cf(a) + 'x' if a.q == 1 else fr('x' if a.p == 1 else f'{a.p}x', a.q)))
        xp = 'x' if p == 1 else f'x^{p}'
        P = q.part(T('<p>§ is modelled by a continuous random variable with probability density function $f(x)=c\\,§$, for $x\\geq 0$, where $c$ is a constant. The total probability and the expected value are found with limits of integrals, as in the definition of $I_n$.</p><p>Find the value of $c$.</p>', ctx, q.g('w', x**p*sp.exp(-a*x), xp + ea)), 2, sub='i').ans('value', c, f'c={tx(c)}')
        P.step(rf'$c\times\frac{{{p}!}}{{\left({tx(a)}\right)^{{{p+1}}}}}=1$', 'M1', (c*sp.factorial(p)/a**(p+1), 1)).step(f'$c={tx(c)}$', 'A1').note('The total probability is 1. Use the result of part (d) with the numbers from the exponent.')
        mean, var = R(p+1)/a, R(p+1)/a**2
        P = q.part(T('<p>Find ${E}(X)$.</p>'.replace('{E}', r'\mathrm{E}')), 2, sub='ii').ans('value', mean).step(rf'$\mathrm{{E}}(X)={tx(c)}\times\frac{{{p+1}!}}{{\left({tx(a)}\right)^{{{p+2}}}}}$', 'M1', (c*sp.factorial(p+1)/a**(p+2), mean)).step(f'$={tx(mean)}$', 'A1').slip(R(p)/a, 'That is where the density is greatest, not the mean.').note('Multiplying by x raises the power by one. Use part (d) again.')
        P = q.part(T('<p>Show that $\\mathrm{Var}(X)=§$.</p>', q.g('var', var)), 3, sub='iii').proof()
        e2 = c*sp.factorial(p+2)/a**(p+3)
        P.step(rf'$\mathrm{{E}}\left(X^2\right)={tx(c)}\times\frac{{{p+2}!}}{{\left({tx(a)}\right)^{{{p+3}}}}}={tx(e2)}$', 'M1A1', (c*sp.factorial(p+2)/a**(p+3), e2)).step(rf'${tx(e2)}-\left({tx(mean)}\right)^2$', 'A1', (e2 - mean**2, var)).step(f'$={tx(var)}$', 'AG').note('Find the mean of the squares with the next power, then subtract the square of the mean.')
        P = q.part(T(r'<p>It can be shown that $\displaystyle\lim_{b\to\infty}\int_0^b\mathrm{e}^{-u^2}\,\mathrm{d}u=\dfrac{\sqrt{\pi}}{2}$. The definition of $I_n$ can also be used when $n=\frac{1}{2}$.</p><p>Use the substitution $x=u^2$, followed by integration by parts, to show that $I_{\frac{1}{2}}=\dfrac{\sqrt{\pi}}{2}$.</p>'), 4, sub='i').proof()
        P.step(r'$\int u\,\mathrm{e}^{-u^2}\times 2u\,\mathrm{d}u$', 'M1A1').step(r'$=\left[-u\,\mathrm{e}^{-u^2}\right]_0^{\sqrt{b}}+\int_0^{\sqrt{b}}\mathrm{e}^{-u^2}\,\mathrm{d}u$', 'A1', (sp.diff(-u*sp.exp(-u*u), u), 2*u*u*sp.exp(-u*u) - sp.exp(-u*u))).step(r'the bracket tends to $0$ as $b\to\infty$', 'R1').step(r'$I_{\frac{1}{2}}=\frac{\sqrt{\pi}}{2}$', 'AG').note('Split the integrand as u times the derivative of an exponential.')
        s = r.choice([R(3, 2), R(5, 2), R(7, 2)])
        v = sp.sqrt(sp.pi)/2
        w = R(3, 2)
        fs = []
        while w <= s:
            v, w = v*w, w+1
            fs.append(tx(w-1))
        co = v/sp.sqrt(sp.pi)
        vt = fr((f'{co.p}' if co.p != 1 else '') + r'\sqrt{\pi}', co.q)
        P = q.part(T('<p>Assume that the result in part (b) is also true for all $n\\geq 1$, $n\\in\\mathbb{R}$. Find the exact value of $I_{§}$.</p>', q.g('s', s)), 2, sub='ii').ans('value', v, vt)
        P.step('$' + r'\times '.join(reversed(fs)) + r'\times\frac{\sqrt{\pi}}{2}$', 'M1', (v, v)).step(f'$={vt}$', 'A1').note('Apply the rule from part (b) again and again until you reach one half.')
    elif route == 'sine_powers':
        fn = r.choice(['sin', 'cos'])
        g_ = sp.sin if fn == 'sin' else sp.cos
        F = '\\' + fn
        q.stem = (aim('a family of integrals of powers of a trigonometric function, and an approximation for these integrals')
                  + T(r'<p>For $n\in\mathbb{N}$, let $S_n=\displaystyle\int_0^{\frac{\pi}{2}}§\,\mathrm{d}x$.</p>', S(F + '^n x')))
        P = q.part(T('<p>Write down the value of $S_0$ and the value of $S_1$.</p>'), 2, sub='i').ans('value', sp.pi/2, r'\frac{\pi}{2}', names=('S₀',)).ans('value', sp.Integer(1), names=('S₁',)).step(r'$S_0=\frac{\pi}{2}$', 'A1').step('$S_1=1$', 'A1').note('A power of zero is 1, so the first integral is just the length of the interval.')
        P = q.part(T('<p>Show that $S_2=§$.</p>', q.g('S2', sp.pi/4, r'\dfrac{\pi}{4}')), 3, sub='ii').proof()
        sg = '-' if fn == 'sin' else '+'
        P.step(rf'${F}^2 x=\frac{{1}}{{2}}\left(1{sg}\cos 2x\right)$', 'M1', (g_(x)**2, R(1, 2)*(1 + (-1 if fn == 'sin' else 1)*sp.cos(2*x)))).step(rf'$\left[\frac{{x}}{{2}}{sg}\frac{{\sin 2x}}{{4}}\right]_0^{{\frac{{\pi}}{{2}}}}$', 'A1A1', (sp.diff(x/2 + (-1 if fn == 'sin' else 1)*sp.sin(2*x)/4, x), g_(x)**2)).step(r'$=\frac{\pi}{4}$', 'AG').note('Even powers need a double angle identity.')
        P = q.part(T(r'<p>By writing $§=§$, show that $S_n=\dfrac{n-1}{n}\,S_{n-2}$ for $n\geq 2$.</p>', S(F + '^n x'), S(F + '^{n-1} x\\,' + F + ' x')), 5).proof()
        if fn == 'sin':
            P.step(r'attempt to use integration by parts', 'M1').step(r'$S_n=\left[-\cos x\,\sin^{n-1}x\right]_0^{\frac{\pi}{2}}+\left(n-1\right)\int_0^{\frac{\pi}{2}}\sin^{n-2}x\,\cos^2 x\,\mathrm{d}x$', 'A1', (sp.diff(-sp.cos(x)*sp.sin(x)**4, x), sp.sin(x)**5 - 4*sp.sin(x)**3*sp.cos(x)**2)).step(r'the bracket is $0$, and $\cos^2 x=1-\sin^2 x$', 'M1')
        else:
            P.step(r'attempt to use integration by parts', 'M1').step(r'$S_n=\left[\sin x\,\cos^{n-1}x\right]_0^{\frac{\pi}{2}}+\left(n-1\right)\int_0^{\frac{\pi}{2}}\cos^{n-2}x\,\sin^2 x\,\mathrm{d}x$', 'A1', (sp.diff(sp.sin(x)*sp.cos(x)**4, x), sp.cos(x)**5 - 4*sp.cos(x)**3*sp.sin(x)**2)).step(r'the bracket is $0$, and $\sin^2 x=1-\cos^2 x$', 'M1')
        P.step(r'$S_n=\left(n-1\right)S_{n-2}-\left(n-1\right)S_n$', 'A1').step(r'$n\,S_n=\left(n-1\right)S_{n-2}$', 'A1').step('given result', 'AG').note('After the integration by parts, use sin²x + cos²x = 1. The original integral comes back, so collect it on one side.')
        even, odd = r.choice([4, 6, 8, 10]), r.choice([5, 7, 9])
        val = lambda j: sp.prod([R(i-1, i) for i in range(j, 1, -2)])*(sp.pi/2 if j % 2 == 0 else 1)
        fac = lambda j: r'\times '.join(fr(i-1, i) for i in range(j, 1, -2)) + (r'\times\frac{\pi}{2}' if j % 2 == 0 else '')
        pit = lambda v: fr((str(v.p) if v.p != 1 else '') + r'\pi', v.q)
        ve, vo = val(even), val(odd)
        P = q.part(T('<p>Hence find the exact value of $S_{§}$ and of $S_{§}$.</p>', q.g('even', even), q.g('odd', odd)), 4).ans('value', ve, pit(ve/sp.pi), names=('first integral',)).ans('value', vo, names=('second integral',))
        P.step(f'$S_{{{even}}}={fac(even)}$', 'M1', (ve, val(even))).step(f'$={pit(ve/sp.pi)}$', 'A1').step(f'$S_{{{odd}}}={fac(odd)}$', 'M1').step(f'$={tx(vo)}$', 'A1').note('Go down in steps of two. Even numbers end at the integral for n = 0, and odd numbers at the integral for n = 1.', 'Check with a numerical integral in Calculation → Toolbox.')
        P = q.part(T('<p>Explain why $S_{n+1}<S_n$ for all $n\\in\\mathbb{N}$.</p>'), 2, sub='i').proof()
        P.step(rf'for $0<x<\frac{{\pi}}{{2}}$, $0<{F} x<1$, so ${F}^{{n+1}}x<{F}^n x$', 'R1').step('the area under the lower curve is smaller, so $S_{n+1}<S_n$', 'R1').note('Compare the two functions first, then their integrals over the same interval.')
        P = q.part(T(r'<p>Hence show that $\dfrac{n+1}{n+2}<\dfrac{S_{n+1}}{S_n}<1$, and write down $\displaystyle\lim_{n\to\infty}\dfrac{S_{n+1}}{S_n}$.</p>'), 4, sub='ii').ans('value', sp.Integer(1), names=('limit',))
        P.step('$S_{n+2}<S_{n+1}<S_n$', 'M1').step(r'divides by $S_n$, which is positive', 'M1').step(r'$\frac{S_{n+2}}{S_n}=\frac{n+1}{n+2}$ from part (b), which gives the result', 'A1').step(r'the limit is $1$, because $\frac{n+1}{n+2}\to 1$', 'A1').note('Use the result of part (b) with n + 2 in place of n. The ratio is squeezed between two numbers.')
        P = q.part(T(r'<p>Let $P_n=n\,S_n\,S_{n-1}$, for $n\geq 1$. Show that $P_n=P_{n-1}$ for $n\geq 2$, and hence that $P_n=\dfrac{\pi}{2}$ for all $n\geq 1$.</p>'), 4, sub='i').proof()
        P.step(r'$P_n=n\times\frac{n-1}{n}\,S_{n-2}\,S_{n-1}$', 'M1').step(r'$=\left(n-1\right)S_{n-1}\,S_{n-2}=P_{n-1}$', 'A1').step(r'$P_1=1\times S_1\times S_0$', 'M1').step(r'$P_1=\frac{\pi}{2}$ and all the values are equal', 'A1').step('given result', 'AG').note('Replace only one of the two integrals with the result of part (b). Then find the first value.')
        P = q.part(T(r'<p>Use parts (d)(ii) and (e)(i) to explain why $S_n\approx\sqrt{\dfrac{\pi}{2n}}$ when $n$ is large.</p>'), 2, sub='ii').proof()
        P.step(r'when $n$ is large, $S_{n-1}\approx S_n$, so $n\,S_n^2\approx\frac{\pi}{2}$', 'M1A1').step('given result', 'AG').note('The ratio of neighbouring integrals is close to 1, so replace one of them by the other.')
        N = r.int(12, 60)
        ex_, es = F_(val(N)), mp.sqrt(mp.pi/(2*N))
        pc = 100*(es - ex_)/ex_
        P = q.part(T('<p>Find the error when this approximation is used for $S_{§}$. Give your answer as a percentage of the exact value.</p>', q.g('N', N)), 3, sub='iii').ans('value', pc, sf3(pc) + r'\%', sf=True)
        P.step(rf'$S_{{{N}}}={dots(ex_)}$', '(A1)').step(rf'$\frac{{{dots(es)}-{dots(ex_)}}}{{{dots(ex_)}}}\times 100$', 'M1').step(f'$={sf3(pc)}\\%$ &nbsp; $({dots(pc)}\\%)$', 'A1').note('Compare with the value from numerical integration, and divide by that value. Do not round either number.', 'Calculation → Toolbox → integral, in radians.')
    else:
        q.stem = (aim('a family of integrals with a symmetry, and use it to model a proportion')
                  + T(r'<p>For $m,\,n\in\mathbb{N}$, let $B(m,\,n)=\displaystyle\int_0^1 x^m\left(1-x\right)^n\,\mathrm{d}x$.</p>'))
        p = r.int(2, 12)
        v = R(1, p+1) - R(1, p+2)
        P = q.part(T('<p>Find the exact value of $B(§,\\,1)$.</p>', q.g('p', p)), 2).ans('value', v).step(rf'$\int_0^1\left(x^{{{p}}}-x^{{{p+1}}}\right)\mathrm{{d}}x$', 'M1').step(f'$={tx(v)}$', 'A1').note('Expand the bracket first. Then every term is a simple power.')
        P = q.part(T('<p>Use the substitution $u=1-x$ to show that $B(m,\\,n)=B(n,\\,m)$.</p>'), 2).proof().step(r'$\mathrm{d}x=-\mathrm{d}u$, and the limits $0$ and $1$ become $1$ and $0$', 'M1').step(r'$-\int_1^0\left(1-u\right)^m u^n\,\mathrm{d}u=\int_0^1 u^n\left(1-u\right)^m\,\mathrm{d}u$', 'A1').step('$B(m,\\,n)=B(n,\\,m)$', 'AG').note('The minus sign from the differential reverses the limits.')
        P = q.part(T(r'<p>Use integration by parts to show that $B(m,\,n)=\dfrac{n}{m+1}\,B(m+1,\,n-1)$, for $n\geq 1$.</p>'), 4, sub='i').proof()
        P.step(r'attempt to integrate $x^m$ and differentiate $\left(1-x\right)^n$', 'M1').step(r'$=\left[\frac{x^{m+1}}{m+1}\left(1-x\right)^n\right]_0^1+\frac{n}{m+1}\int_0^1 x^{m+1}\left(1-x\right)^{n-1}\,\mathrm{d}x$', 'A1A1', (sp.diff(x**4/4*(1-x)**3, x), x**3*(1-x)**3 - R(3, 4)*x**4*(1-x)**2)).step(r'the bracket is $0$ at both limits, since $n\geq 1$', 'R1').step('given result', 'AG').note('Choose the parts so that the power of x goes up and the other power goes down.')
        P = q.part(T(r'<p>Write down $B(m,\,0)$ in terms of $m$.</p>'), 1, sub='ii').ans('expr', 1/(m+1), r'\frac{1}{m+1}').step(r'$B(m,\,0)=\frac{1}{m+1}$', 'A1').note('With n = 0 the bracket disappears.')
        P = q.part(T(r'<p>Hence show that $B(m,\,n)=\dfrac{m!\,n!}{(m+n+1)!}$.</p>'), 4, sub='iii').proof()
        P.step(r'uses the result repeatedly until the second number is $0$', 'M1').step(r'$B(m,\,n)=\frac{n}{m+1}\times\frac{n-1}{m+2}\times\ldots\times\frac{1}{m+n}\,B(m+n,\,0)$', 'A1').step(r'$=\frac{n!}{\left(m+1\right)\left(m+2\right)\ldots\left(m+n\right)\left(m+n+1\right)}$', 'A1').step(r'multiplies the numerator and the denominator by $m!$', 'M1').step('given result', 'AG').note('Write out the first two factors and the last one, and look for factorials.')
        a, c = r.int(1, 6), r.int(1, 6)
        need(a != c)
        C = R(sp.factorial(a+c+1), sp.factorial(a)*sp.factorial(c))
        ctx = r.choice(['The proportion, $X$, of a surface that is covered by moss', 'The proportion, $X$, of a day during which a machine is in use', 'The proportion, $X$, of a field that is flooded after a storm', 'The proportion, $X$, of seeds in a packet that grow'])
        pw = lambda s, e: s if e == 1 else f'{s}^{e}'
        P = q.part(T(r'<p>§ is modelled by a continuous random variable with probability density function $f(x)=k\,§$, for $0\leq x\leq 1$, where $k$ is a constant.</p><p>Find the value of $k$.</p>', ctx, q.g('w', x**a*(1-x)**c, pw('x', a) + pw(r'\left(1-x\right)', c))), 2, sub='i').ans('value', C, f'k={C}')
        P.step(rf'$k\times\frac{{{a}!\,{c}!}}{{{a+c+1}!}}=1$', 'M1', (C*sp.factorial(a)*sp.factorial(c)/sp.factorial(a+c+1), 1)).step(f'$k={C}$', 'A1').note('The total probability is 1. Use the formula from part (c)(iii).')
        mean = R(a+1, a+c+2)
        P = q.part(T('<p>Find the exact value of $\\mathrm{E}(X)$.</p>'), 3, sub='ii').ans('value', mean).step(rf'$\mathrm{{E}}(X)={C}\,B({a+1},\,{c})$', 'M1').step(rf'$={C}\times\frac{{{a+1}!\,{c}!}}{{{a+c+2}!}}$', 'A1', (C*sp.factorial(a+1)*sp.factorial(c)/sp.factorial(a+c+2), mean)).step(f'$={tx(mean)}$', 'A1').note('Multiplying by x raises the first power by one, so you can use the same formula again.')
        mode = R(a, a+c)
        P = q.part(T('<p>Find the exact value of the mode of $X$.</p>'), 3, sub='iii').ans('value', mode)
        A_ = pw('x', a-1) if a > 1 else ''
        B_ = pw(r'\left(1-x\right)', c-1) if c > 1 else ''
        body = f'{A_}{B_}'
        P.step("attempt to solve $f'(x)=0$", 'M1').step(rf'${body}\left({a}\left(1-x\right)-{cf(c)}x\right)=0$', 'A1', (sp.diff(x**a*(1-x)**c, x), x**(a-1)*(1-x)**(c-1)*(a*(1-x) - c*x))).step(rf'$x={tx(mode)}$', 'A1').slip(mean, 'That is the mean. The mode is where the density is greatest.').note('The mode is the maximum point of the density. Factorize the derivative.')
        P = q.part(T(r'<p>Use the substitution $x=\sin^2\theta$ to show that $\displaystyle\int_0^{\frac{\pi}{2}}\sin^{2m+1}\theta\,\cos^{2n+1}\theta\,\mathrm{d}\theta=\dfrac{1}{2}\,B(m,\,n)$.</p>'), 4, sub='i').proof()
        P.step(r'$\mathrm{d}x=2\sin\theta\cos\theta\,\mathrm{d}\theta$', 'M1', (sp.diff(sp.sin(x)**2, x), 2*sp.sin(x)*sp.cos(x))).step(r'$1-x=\cos^2\theta$, and the limits are $0$ and $\frac{\pi}{2}$', 'A1').step(r'$B(m,\,n)=\int_0^{\frac{\pi}{2}}\sin^{2m}\theta\,\cos^{2n}\theta\times 2\sin\theta\cos\theta\,\mathrm{d}\theta$', 'M1A1').step('given result', 'AG').note('Start from the integral for B and change everything to θ. The extra sine and cosine come from the differential.')
        i, j = r.int(1, 4), r.int(1, 4)
        v = R(sp.factorial(i)*sp.factorial(j), 2*sp.factorial(i+j+1))
        P = q.part(T(r'<p>Hence find the exact value of $\displaystyle\int_0^{\frac{\pi}{2}}\sin^{§}\theta\,\cos^{§}\theta\,\mathrm{d}\theta$.</p>', q.g('i', 2*i+1), q.g('j', 2*j+1)), 2, sub='ii').ans('value', v).step(rf'$\frac{{1}}{{2}}\,B({i},\,{j})$', 'M1').step(f'$={tx(v)}$', 'A1').note('Match the powers with 2m + 1 and 2n + 1 to find m and n.', 'Check with a numerical integral in radians.')


@family('p3.curves_de', 'Curves from differential equations',
        {'right_angles': ['AHL5.18', 'SL5.4', 'AHL5.14', 'SL2.1'], 'step_by_step': ['AHL5.18', 'AHL5.13', 'AHL5.19', 'SL2.10'], 'tangent_lengths': ['AHL5.18', 'SL5.4', 'AHL5.15', 'SL5.6']},
        (3,), '3', {'right_angles': 5, 'step_by_step': 4, 'tangent_lengths': 5}, points='MNOPT')
def curves_de(q, r, route):
    dy = r'\dfrac{\mathrm{d}y}{\mathrm{d}x}'
    ds = r'\frac{\mathrm{d}y}{\mathrm{d}x}'
    if route == 'right_angles':
        e = r.int(2, 9)
        q.stem = (aim('families of curves that cross each other at right angles')
                  + T('<p>Two curves cross at right angles at a point if their tangents at that point are perpendicular. In parts (a), (b) and (c), $x>0$ and $y>0$.</p>'))
        P = q.part(T('<p>Consider the family of curves $y=k§$, where $k>0$ is a constant that is different for each curve. Show that every curve in the family satisfies $§=§$.</p>', q.g('fam', x**e, f'x^{e}'), dy, q.g('de', e*y/x, rf'\dfrac{{{e}y}}{{x}}')), 2, sub='i').proof()
        P.step(f'${ds}={e}k{"x" if e == 2 else f"x^{e-1}"}$', 'A1', (sp.diff(k*x**e, x), e*k*x**(e-1))).step(rf'$k=\frac{{y}}{{x^{e}}}$, so ${ds}={e}\times\frac{{y}}{{x^{e}}}\times {"x" if e == 2 else f"x^{e-1}"}$', 'M1').step('given result', 'AG').note('Differentiate, then use the equation of the curve to replace k.')
        P = q.part(T('<p>A second curve crosses every curve in this family at right angles. Explain why it satisfies $§=§$.</p>', dy, q.g('de2', -x/(e*y), rf'-\dfrac{{x}}{{{e}y}}')), 1, sub='ii').proof().step(rf'the product of perpendicular gradients is $-1$, so the gradient is $-\frac{{1}}{{\frac{{{e}y}}{{x}}}}$', 'R1').step('given result', 'AG').note('Perpendicular gradients multiply to give −1.')
        x1, y1 = r.int(1, 9), r.int(1, 9)
        C = x1**2 + e*y1**2
        P = q.part(T('<p>Solve this differential equation to find the equation of the second curve, given that it passes through the point $(§,\\,§)$. Give your answer in the form $x^2+ay^2=c$, where $a,\\,c\\in\\mathbb{Z}$.</p>', q.g('x1', x1), q.g('y1', y1)), 5, sub='iii').ans('eqn', x**2 + e*y**2 - C, f'x^2+{e}y^2={C}')
        P.step(rf'attempt to separate the variables: $\int {e}y\,\mathrm{{d}}y=\int -x\,\mathrm{{d}}x$', 'M1').step(rf'$\frac{{{e}y^2}}{{2}}=-\frac{{x^2}}{{2}}+K$', 'A1A1', (sp.diff(e*y**2/2, y), e*y), (sp.diff(-x**2/2, x), -x)).step(f'attempt to use $x={x1}$ and $y={y1}$', 'M1').step(f'$x^2+{e}y^2={C}$', 'A1').note('Separate the variables, integrate both sides with one constant, then use the point.')
        P = q.part(T('<p>Show that the curves which cross all the lines $y=kx$, where $k>0$, at right angles satisfy $x^2+y^2=c$, where $c$ is a constant, and describe these curves geometrically.</p>'), 3).proof()
        P.step(f'${ds}=-\\frac{{x}}{{y}}$', 'A1').step(r'$\int y\,\mathrm{d}y=\int -x\,\mathrm{d}x$, which gives $x^2+y^2=c$', 'M1').step('arcs of circles with centre at the origin (accept circles with centre at the origin)', 'R1').note('Use the method of part (a) with the power 1. Think of a radius and a tangent.')
        x2, y2 = r.int(2, 8), r.int(1, 8)
        D = x2**2 - y2**2
        need(D != 0 and (x2, y2) != (x1, y1))
        P = q.part(T('<p>Show that the curves $xy=k$, where $k>0$ is a constant, satisfy $§=-\\dfrac{y}{x}$.</p>', dy), 2, sub='i').proof().step(rf'attempt to differentiate implicitly: $y+x\,{ds}=0$', 'M1A1').step('given result', 'AG').note('Use the product rule on xy. The derivative of the constant is zero.')
        P = q.part(T('<p>Hence find the equation of the curve that passes through $(§,\\,§)$ and crosses all the curves $xy=k$ at right angles.</p>', q.g('x2', x2), q.g('y2', y2)), 3, sub='ii').ans('eqn', x**2 - y**2 - D, f'x^2-y^2={D}')
        P.step(rf'${ds}=\frac{{x}}{{y}}$', 'M1').step(r'$\frac{y^2}{2}=\frac{x^2}{2}+K$', 'A1').step(f'$x^2-y^2={D}$', 'A1', (x2**2 - y2**2, D)).note('Turn the gradient over and change its sign. Then separate the variables.')
        P = q.part(T('<p>Now consider all circles that pass through the origin and have their centres on the $x$-axis. They have equations $x^2+y^2=2ax$, where $a\\neq 0$.</p><p>Show that, where $x\\neq 0$ and $y\\neq 0$, these circles satisfy $§=\\dfrac{y^2-x^2}{2xy}$.</p>', dy), 4, sub='i').proof()
        P.step(rf'$2x+2y\,{ds}=2a$', 'M1A1').step(r'$2a=\frac{x^2+y^2}{x}$', 'M1').step(rf'$2y\,{ds}=\frac{{x^2+y^2}}{{x}}-2x=\frac{{y^2-x^2}}{{x}}$', 'A1', ((x**2+y**2)/x - 2*x, (y**2-x**2)/x)).step('given result', 'AG').note('Differentiate implicitly, then use the original equation to remove a.')
        P = q.part(T('<p>Show that all circles $x^2+y^2=2by$, where $b\\neq 0$, cross these circles at right angles at every point of intersection where $x\\neq 0$, $y\\neq 0$ and $x^2\\neq y^2$.</p>'), 4, sub='ii').proof()
        P.step(rf'$2x+2y\,{ds}=2b\,{ds}$, where $2b=\frac{{x^2+y^2}}{{y}}$', 'M1').step(rf'${ds}=\frac{{2x}}{{2b-2y}}=\frac{{2xy}}{{x^2-y^2}}$', 'A1A1', (2*x/((x**2+y**2)/y - 2*y), 2*x*y/(x**2-y**2))).step(r'$\frac{y^2-x^2}{2xy}\times\frac{2xy}{x^2-y^2}=-1$', 'R1', ((y**2-x**2)/(2*x*y)*(2*x*y)/(x**2-y**2), -1)).step('given result', 'AG').note('Find the gradient for the second family in terms of x and y only. Then multiply the two gradients.')
        a, b_ = r.int(1, 9), r.int(1, 9)
        need(a != b_)
        X, Y = R(2*a*b_*b_, a*a+b_*b_), R(2*a*a*b_, a*a+b_*b_)
        P = q.part(T('<p>Find the point, other than the origin, where the circles $x^2+y^2=§x$ and $x^2+y^2=§y$ meet.</p>', q.g('a2', 2*a), q.g('b2', 2*b_)), 3, sub='iii').ans('tuple', (X, Y), rf'\left({tx(X)},\,{tx(Y)}\right)')
        P.step(f'${2*a}x={2*b_}y$', 'M1', (2*a*X, 2*b_*Y)).step(rf'substitutes $y={cf(R(a, b_))}x$ into one equation: ${tx(1+R(a*a, b_*b_))}x^2={2*a}x$', 'A1', ((1+R(a*a, b_*b_))*X, 2*a)).step(rf'$\left({tx(X)},\,{tx(Y)}\right)$', 'A1').note('Subtract the equations first. This gives a line through the origin.')
    elif route == 'step_by_step':
        kk = r.choice(['0.5', '0.6', '0.8', '1.2', '1.4', '1.5', '1.6', '1.8', '2'])
        K = R(kk)
        A = r.int(2, 60)
        kF, N0 = F_(K), r.choice([4, 5, 8, 10])
        what = r.choice(['The mass, $y$ grams, of a culture of bacteria', 'The number, $y$ thousand, of members of a website', 'The area, $y$ cm⟦!¦$^2$⟧, covered by a mould'])
        what = what.replace('⟦!¦$^2$⟧', f'$^{S("2")}$')
        q.stem = (aim('how good the approximations from Euler’s method are, and how the method can be improved')
                  + T('<p>§ after $x$ weeks satisfies the differential equation $§=§y$. When $x=0$, $y=§$.</p>', what, dy, q.g('K', kk), q.g('A', A)))
        ktx = kk
        exact = A*mp.exp(kF)
        P = q.part(T('<p>Solve the differential equation, and find the exact value of $y$ when $x=1$.</p>'), 3).ans('value', A*sp.exp(K), rf'{A}\mathrm{{e}}^{{{ktx}}}')
        P.step(rf'$\int\frac{{1}}{{y}}\,\mathrm{{d}}y=\int {ktx}\,\mathrm{{d}}x$', 'M1').step(rf'$y={A}\mathrm{{e}}^{{{ktx if ktx != "1" else ""}x}}$', 'A1').step(rf'substitutes $1$ for $x$: $y={A}\mathrm{{e}}^{{{ktx}}}$', 'A1').note('Separate the variables and use the first value to find the constant.')
        P = q.part(T('<p>Euler’s method is used with $k$ equal steps, each of length $h=\\dfrac{1}{k}$, to find an approximate value of $y$ when $x=1$. Let $y_n$ be the approximation after $n$ steps, so that $y_0=§$.</p><p>Show that $y_{n+1}=y_n\\left(1+\\dfrac{§}{k}\\right)$, and hence write down $y_k$ in terms of $k$.</p>', q.g('A', A), q.g('K', kk)), 3, sub='i').ans('expr', A*(1 + K/sp.Symbol('k'))**sp.Symbol('k'), rf'{A}\left(1+\frac{{{ktx}}}{{k}}\right)^k')
        P.step(rf'$y_{{n+1}}=y_n+h\times {ktx}y_n$', 'M1').step(rf'$=y_n+\frac{{1}}{{k}}\times {ktx}y_n=y_n\left(1+\frac{{{ktx}}}{{k}}\right)$', 'A1').step(rf'$y_k={A}\left(1+\frac{{{ktx}}}{{k}}\right)^k$', 'A1').note('Use the formula for Euler’s method from the booklet. Each step multiplies by the same number.')
        eu = lambda j: A*(1 + kF/j)**j
        P = q.part(T('<p>Find the approximation when $k=§$.</p>', q.g('N0', N0)), 1, sub='ii').ans('value', eu(N0), sf=True).step(f'$y_{{{N0}}}={approx(eu(N0))}$', 'A1').note('Substitute into your expression for the final value.')
        P = q.part(T(r"<p>By considering $\ln\left(\left(1+\dfrac{§}{k}\right)^k\right)$ and using l’Hôpital’s rule, show that the approximation tends to the exact value as $k\to\infty$.</p>", q.g('K', kk)), 5, sub='iii').proof()
        P.step(rf'$k\ln\left(1+\frac{{{ktx}}}{{k}}\right)=\frac{{\ln\left(1+{ktx}h\right)}}{{h}}$, where $h=\frac{{1}}{{k}}\to 0$', 'M1').step(r'this has the form $\frac{0}{0}$', 'R1').step(rf'differentiates the numerator and the denominator: $\frac{{{ktx}}}{{1+{ktx}h}}$', 'M1', (sp.diff(sp.log(1 + K*h), h), K/(1 + K*h))).step(rf'the limit is ${ktx}$', 'A1').step(rf'so $y_k\to {A}\mathrm{{e}}^{{{ktx}}}$, which is the exact value', 'A1').note('Write the expression as a fraction before you use the rule. The variable that tends to zero is the step length.')
        n1 = r.choice([10, 20, 25, 40, 50])
        pe = lambda j: 100*(exact - eu(j))/exact
        P = q.part(T('<p>Find the error in the approximation, as a percentage of the exact value, when $k=§$ and when $k=§$. Suggest what happens to this percentage when the number of steps is doubled.</p>', q.g('n1', n1), q.g('n2', 2*n1)), 4, sub='i').ans('value', pe(n1), sf3(pe(n1)) + r'\%', sf=True, names=('smaller k (%)',)).ans('value', pe(2*n1), sf3(pe(2*n1)) + r'\%', sf=True, names=('larger k (%)',))
        P.step(rf'$\frac{{{dots(exact)}-{dots(eu(n1))}}}{{{dots(exact)}}}\times 100$', 'M1').step(f'$k={n1}$: ${sf3(pe(n1))}\\%$ &nbsp; $({dots(pe(n1))}\\%)$', 'A1').step(f'$k={2*n1}$: ${sf3(pe(2*n1))}\\%$ &nbsp; $({dots(pe(2*n1))}\\%)$', 'A1').step('the percentage is approximately halved', 'A1').note('Compare with the exact value and divide by it. Then look at the ratio of the two errors.')
        P = q.part(T('<p>Explain, by considering the shape of the graph of the solution, why Euler’s method gives values that are too small for this differential equation.</p>'), 2, sub='ii').proof().step('the gradient of the solution is increasing, so the curve is concave up', 'R1').step('each step follows a tangent, which lies below the curve', 'R1').note('Euler’s method moves along tangents. Ask whether a tangent is above or below this curve.')
        P = q.part(T('<p>An improved method uses, in each step, the mean of the gradient at the start of the step and the gradient at the end of the Euler step. Let $y_n$ now be the approximation from this method after $n$ steps, so that $y_{n+1}=y_n+\\dfrac{h}{2}\\left(§y_n+§(y_n+§hy_n)\\right)$.</p><p>Show that $y_{n+1}=y_n\\,§$.</p>', q.g('K', kk), q.g('K', kk), q.g('K', kk), q.g('im', 1 + K*h + K**2*h**2/2, rf'\left(1+{ktx}h+\dfrac{{({ktx}h)^2}}{{2}}\right)')), 2, sub='i').proof()
        P.step(rf'$y_n+\frac{{h}}{{2}}\left({cf(2*K) if (2*K).q == 1 else str(float(2*K))}y_n+{ktx}^2hy_n\right)$', 'M1A1', (1 + h/2*(2*K + K*K*h), 1 + K*h + K**2*h**2/2)).step('given result', 'AG').note('Expand the inner bracket, collect the terms, and take out the common factor.')
        im = lambda j: A*(1 + kF/j + (kF/j)**2/2)**j
        P = q.part(T('<p>Use the improved method with $k=§$ to find an approximate value of $y$ when $x=1$.</p>', q.g('N0', N0)), 2, sub='ii').ans('value', im(N0), sf=True).step(rf'${A}\left(1+\frac{{{ktx}}}{{{N0}}}+\frac{{1}}{{2}}\left(\frac{{{ktx}}}{{{N0}}}\right)^2\right)^{{{N0}}}$', '(M1)', (im(N0), im(N0))).step(f'$={approx(im(N0))}$', 'A1').note('Each step again multiplies by the same number, so raise it to the power k.')
        P = q.part(T('<p>In the exact solution, a step of length $h$ multiplies $y$ by $\\mathrm{e}^{§h}$. Use the Maclaurin series for $\\mathrm{e}^x$ to explain why the improved method is more accurate than Euler’s method when $h$ is small.</p>', q.g('K', kk)), 3, sub='iii').proof()
        P.step(rf'$\mathrm{{e}}^{{{ktx}h}}=1+{ktx}h+\frac{{({ktx}h)^2}}{{2}}+\frac{{({ktx}h)^3}}{{6}}+\ldots$', 'A1').step('Euler’s method agrees with this series up to the term in $h$, so its first missing term is in $h^2$', 'R1').step('the improved method also has the correct term in $h^2$, and when $h$ is small the missing term in $h^3$ is much smaller', 'R1').note('Compare the multipliers term by term and find the first term that is wrong in each.')
        pj = lambda j: 100*(exact - im(j))/exact
        P = q.part(T('<p>Find the least value of $k$ for which the error in the improved method is less than $§\\%$ of the exact value.</p>', q.g('lim', '0.01')), 3).ans('value', sp.Integer(next(j for j in range(2, 400) if pj(j) < .01)))
        j = int(P.answers[0].value)
        need(pj(j) < .0099 and pj(j-1) > .0101 and j > 3)
        P.answers[0].tex = f'k={j}'
        P.step(rf'attempt to find the percentage error for different values of $k$', 'M1').step(f'for ${j-1}$ steps the error is ${dots(pj(j-1))}\\%$, and for ${j}$ steps it is ${dots(pj(j))}\\%$', 'A1').step(f'$k={j}$', 'A1').note('Enter the percentage error as a function of k and use a table. Give the errors on both sides of the limit.', 'Grapher → Table with step 1.')
    else:
        q.stem = (aim('curves that are defined by a property of their tangents')
                  + T('<p>Let $P(x,\\,y)$ be a point on a curve, where $y>0$. The tangent to the curve at $P$ meets the $x$-axis at the point $T$. The point $N$ on the $x$-axis is vertically below $P$.</p>') + '{FIG}')
        c0 = lambda v: .8*math.exp(v/3)
        q.figure = (Axes(-.6, 4.6, -.5, 3.8, 300, 220).plot(c0).line(3.6, 0, 3.6, c0(3.6)).line(.1, c0(3.6)*(.1-.6)/3, 4.5, c0(3.6)*(4.5-.6)/3, dash=False)
                    .dot(3.6, c0(3.6), 'P', -8, -8, 'end').dot(.6, 0, 'T', 4, 16).dot(3.6, 0, 'N', 0, 17, 'middle').svg())
        c = r.int(2, 9)
        P = q.part(T('<p>Show that the $x$-coordinate of $T$ is $x-\\dfrac{y}{\\frac{\\mathrm{d}y}{\\mathrm{d}x}}$, where $\\frac{\\mathrm{d}y}{\\mathrm{d}x}\\neq 0$.</p>'), 2, sub='i').proof()
        P.step(rf'the gradient of $[TP]$ is $\frac{{y-0}}{{x-x_T}}={ds}$', 'M1').step(rf'$x-x_T=\frac{{y}}{{{ds}}}$', 'A1').step('given result', 'AG').note('Use the gradient of the line through T and P. It equals the derivative at P.')
        P = q.part(T('<p>Show that, for the curve $y=§$, the length $NT$ is the same for every point $P$, and state this length.</p>', q.g('f1', sp.exp(x/c), rf'\mathrm{{e}}^{{\frac{{x}}{{{c}}}}}')), 3, sub='ii').ans('value', sp.Integer(c), names=('NT',))
        P.step(rf'${ds}=\frac{{1}}{{{c}}}\mathrm{{e}}^{{\frac{{x}}{{{c}}}}}=\frac{{y}}{{{c}}}$', 'A1', (sp.diff(sp.exp(x/c), x), sp.exp(x/c)/c)).step(rf'$NT=\frac{{y}}{{{ds}}}$', 'M1').step(f'$NT={c}$, which does not depend on $x$', 'A1').note('NT is the second term in part (a)(i). Substitute the derivative and see what cancels.')
        d, A = r.int(2, 9), r.int(2, 12)
        need(d != c)
        P = q.part(T('<p>A curve has positive gradient, and $NT=§$ for every point $P$ on the curve. The curve passes through $(0,\\,§)$. By forming and solving a differential equation, find the equation of the curve.</p>', q.g('d', d), q.g('A', A)), 5).ans('expr', A*sp.exp(x/d), rf'{A}\mathrm{{e}}^{{\frac{{x}}{{{d}}}}}')
        P.step(rf'$\frac{{y}}{{{ds}}}={d}$, so ${ds}=\frac{{y}}{{{d}}}$', 'M1').step(rf'attempt to separate the variables: $\int\frac{{1}}{{y}}\,\mathrm{{d}}y=\int\frac{{1}}{{{d}}}\,\mathrm{{d}}x$', 'M1').step(rf'$\ln y=\frac{{x}}{{{d}}}+K$', 'A1').step(f'attempt to use the point $(0,\\,{A})$: $K=\\ln {A}$', 'M1').step(rf'$y={A}\mathrm{{e}}^{{\frac{{x}}{{{d}}}}}$', 'A1').note('Write the condition as an equation for the gradient. Then separate the variables.')
        e = r.int(2, 6)
        x1, y1 = r.int(2, 3), r.int(1, 9)
        a = R(y1, x1**e)
        P = q.part(T('<p>For $x>0$, another curve has the property that $NT=\\dfrac{ON}{§}$ for every point $P$, where $O$ is the origin and $T$ lies between $O$ and $N$. Show that $§=§$.</p>', q.g('e', e), dy, q.g('de', e*y/x, rf'\dfrac{{{e}y}}{{x}}')), 1, sub='i').proof().step(rf'$\frac{{y}}{{{ds}}}=\frac{{x}}{{{e}}}$', 'A1').step('given result', 'AG').note('ON is the x-coordinate of P. Use your expression for NT.')
        yt = f'{cf(a) if a.q == 1 else tx(a)}x^{e}'
        P = q.part(T('<p>Find the equation of this curve, given that it passes through the point $(§,\\,§)$.</p>', q.g('x1', x1), q.g('y1', y1)), 4, sub='ii').ans('expr', a*x**e, yt)
        P.step(rf'$\int\frac{{1}}{{y}}\,\mathrm{{d}}y=\int\frac{{{e}}}{{x}}\,\mathrm{{d}}x$', 'M1').step(rf'$\ln y={e}\ln x+K$', 'A1').step(rf'$y=Bx^{e}$, and $B=\frac{{{y1}}}{{{x1}^{e}}}$', 'M1', (a, R(y1, x1**e))).step(f'$y={yt}$', 'A1').note('Integrating gives two logarithms. Use the laws of logarithms to write y as a power of x.')
        P = q.part(T('<p>For $x>0$, a third curve has negative gradient. The tangent at $P$ also meets the $y$-axis, at the point $M$, and $P$ is the midpoint of $[TM]$ for every point $P$. Show that $§=-\\dfrac{y}{x}$.</p>', dy), 3, sub='i').proof()
        P.step('the $x$-coordinate of $M$ is $0$, so the $x$-coordinate of $T$ is $2x$', 'M1A1').step(rf'the gradient of $[PT]$ is $\frac{{0-y}}{{2x-x}}$', 'A1', ((0-y)/(2*x-x), -y/x)).step('given result', 'AG').note('P is halfway between M and T. Use this to write the x-coordinate of T in terms of x.')
        P = q.part(T('<p>Hence show that $xy$ is constant for this curve.</p>'), 3, sub='ii').proof()
        P.step(r'$\ln y=-\ln x+K$', 'M1A1').step(r'$\ln xy=K$, so $xy=\mathrm{e}^K$, which is constant', 'A1').step('given result', 'AG').note('Separate the variables, then combine the two logarithms. You could also differentiate xy.')
        L = r.int(2, 12)
        P = q.part(T('<p>A fourth curve starts at the point $(0,\\,§)$ and has negative gradient for $x>0$. The length $PT$ is $§$ for every point $P$ on this curve.</p><p>Show that, for $x>0$, $§=-\\dfrac{y}{§}$.</p>', q.g('L', L), q.g('L', L), dy, q.g('sq', sp.sqrt(L*L - y*y), rf'\sqrt{{{L*L}-y^2}}')), 2, sub='i').proof()
        P.step(rf'$NT=\sqrt{{{L}^2-y^2}}$', 'M1').step(rf'the gradient is negative, so it is $-\frac{{PN}}{{NT}}$, where $PN=y$', 'A1').step('given result', 'AG').note('Triangle PNT has a right angle at N. Use Pythagoras’ theorem.')
        G = L*sp.log((L + sp.sqrt(L*L-y*y))/y) - sp.sqrt(L*L-y*y)
        w = rf'\sqrt{{{L*L}-y^2}}'
        P = q.part(T('<p>It can be shown that this curve has equation $x=§\\ln\\left(\\dfrac{§+§}{y}\\right)-§$. Find the $x$-coordinate of the point on the curve where $y=§$.</p>', q.g('L', L), q.g('L', L), q.g('sq', sp.sqrt(L*L - y*y), w), q.g('sq', sp.sqrt(L*L - y*y), w), q.g('y0', r.int(1, L-1))), 2, sub='ii')
        y0 = int(q.given['y0'])
        xv = F_(G.subs(y, y0))
        need(xv > .05)
        P.ans('value', xv, sf=True).step(f'attempt to substitute $y={y0}$', '(M1)').step(f'$x={approx(xv)}$', 'A1').note('Enter the whole expression at once and check the brackets.')
        ang = mp.degrees(mp.asin(mp.mpf(y0)/L))
        P = q.part(T('<p>Find the acute angle, in degrees, between the tangent at this point and the $x$-axis.</p>'), 2, sub='iii').ans('value', ang, sf3(ang) + r'^\circ', sf=True).step(rf'$\sin\alpha=\frac{{{y0}}}{{{L}}}$', 'M1').step(rf'$\alpha={approx(ang, chr(94) + chr(92) + "circ")}$', 'A1').note('Draw the triangle PNT. You know its hypotenuse and its height.')
