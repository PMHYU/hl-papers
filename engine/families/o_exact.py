import math
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_geometry import V, co, col, plane
from .k_exact import R, pi, E, x, y, n, k, t, LT, GT, fr, br, L1, cf, EX, DASH, square, cn

Pr = r'\mathrm{P}'
z = sp.Symbol('z')
pol = lambda c, v='x': lin([(a, '' if i == 0 else v if i == 1 else f'{v}^{i}') for i, a in reversed(list(enumerate(c)))])
sm = lambda v: br(tx(v)) if v < 0 or R(v).q > 1 else tx(v)


@family('calc.integration_study', 'Integration in depth', {'by_parts': ['AHL5.16', 'SL5.8', 'AHL5.13', 'SL5.6'], 'trig_substitution': ['AHL5.16', 'AHL5.17', 'SL3.6'], 'fractions': ['AHL5.15', 'AHL1.11', 'AHL5.16', 'SL1.7']}, (1,), 'B', {'by_parts': 4, 'trig_substitution': 4, 'fractions': 4}, points='')
def integration_study(q, r, route):
    if route == 'by_parts':
        a, p, m = r.int(2, 12), r.choice([2, 3, 4]), r.int(1, 3)
        u = p-1
        q.stem = T(r'<p>Let $f(x)=§$, for $x>0$.</p>', q.g('f', a*sp.log(x)/x**p, rf'\frac{{{a}\ln x}}{{x^{p}}}'))
        d = rf'\frac{{{a}\left(1-{p}\ln x\right)}}{{x^{p+1}}}'
        P = q.part(f"<p>Show that $f'(x)=§$.</p>".replace('§', q.g('d', a*(1-p*sp.log(x))/x**(p+1), d)), 3).proof().step('attempt to use the quotient rule or the product rule', 'M1').step(rf'$\frac{{{fr(a, "x")}\times x^{p}-{a}\ln x\times {p}x^{{{p-1}}}}}{{x^{{{2*p}}}}}$'.replace('x^{1}', 'x'), 'A1').step(rf'attempt to take out the factor ${a}x^{{{p-1}}}$'.replace('x^{1}', 'x'), 'M1').step(f"$f'(x)={d}$", 'AG').note('Use the quotient rule. Then take out the common factor in the numerator and cancel.')
        xm = sp.exp(R(1, p))
        P = q.part('<p>Find the exact coordinates of the maximum point of the graph of $f$.</p>', 3).ans('tuple', (xm, R(a, p)/E), rf'\left({EX(tx(R(1, p)))},\,{fr(a // math.gcd(a, p), (str(p // math.gcd(a, p)) if p // math.gcd(a, p) > 1 else "") + chr(92) + "mathrm{e}")}\right)')
        P.step(rf'$1-{p}\ln x=0$', 'M1').step(rf'$x={EX(tx(R(1, p)))}$', 'A1').step(f'${P.answers[0].tex}$', 'A1').note('Put the numerator of the derivative equal to zero. Then put this value into f.')
        at = rf'-\frac{{{tx(R(a, u)) if R(a, u).q == 1 else a}\ln x}}{{{"" if R(a, u).q == 1 else u}x^{{{u}}}}}-\frac{{{tx(R(a, u*u)) if R(a, u*u).q == 1 else a}}}{{{"" if R(a, u*u).q == 1 else u*u}x^{{{u}}}}}'.replace('x^{1}', 'x')
        P = q.part(r'<p>Find $\displaystyle\int f(x)\,\mathrm{d}x$.</p>', 5).ans('antideriv', -R(a, u)*sp.log(x)/x**u - R(a, u*u)/x**u, at + '+c')
        P.step('attempt to use integration by parts', 'M1').step(rf'$u=\ln x$ and $\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}={fr(a, f"x^{p}")}$', 'A1').step(rf'$-\frac{{{a}\ln x}}{{{"" if u == 1 else u}x^{{{u}}}}}+\int\frac{{{a}}}{{{"" if u == 1 else u}x^{p}}}\,\mathrm{{d}}x$'.replace('x^{1}', 'x'), 'A1A1').step(f'${at}+c$', 'A1').note('Differentiate the logarithm and integrate the power of x.')
        ar = R(a, u*u)*(1-(m*u+1)*sp.exp(-m*u))
        P = q.part(T(rf'<p>The region $R$ is enclosed by the graph of $f$, the $x$-axis and the line $x=§$. Find the exact area of $R$.</p>', q.g('X', sp.exp(m), EX(m) if m > 1 else r'\mathrm{e}')), 3).ans('value', ar, rf'{tx(R(a, u*u)) if u*u != a else ""}\left(1-\frac{{{m*u+1}}}{{{EX(m*u) if m*u > 1 else chr(92)+"mathrm{e}"}}}\right)')
        P.step(rf'uses the limits $1$ and ${EX(m) if m > 1 else chr(92)+"mathrm{e}"}$', 'M1').step(rf'value of the integral at the lower limit: ${tx(-R(a, u*u))}$', 'A1').step(f'${P.answers[0].tex}$', 'A1').note('The graph crosses the x-axis at x = 1, because ln 1 = 0.')
        P = q.part(T(rf'<p>The line $x=§$ is now replaced by the line $x=b$, where $b>1$. Use l’Hôpital’s rule to find the limit of the area as $b\to\infty$.</p>', q.g('X', sp.exp(m), EX(m) if m > 1 else r'\mathrm{e}')), 3).ans('value', R(a, u*u))
        pu = 'b' if u == 1 else f'b^{u}'
        P.step(rf'$\lim_{{b\to\infty}}\frac{{\ln b}}{{{pu}}}=\lim_{{b\to\infty}}\frac{{\frac{{1}}{{b}}}}{{{"1" if u == 1 else (f"{u}b" if u == 2 else f"{u}b^{u-1}")}}}$', 'M1').step('this limit is $0$', 'A1').step(f'the area approaches ${tx(R(a, u*u))}$', 'A1').note('Only the terms with b change. Use the rule for the quotient of ln b and a power of b.')
    elif route == 'trig_substitution':
        c = r.int(2, 10)
        th, s_, w = r.choice([(pi/6, R(1, 2), sp.sqrt(3)/2), (pi/4, sp.sqrt(2)/2, sp.sqrt(2)/2), (pi/3, sp.sqrt(3)/2, R(1, 2))])
        X = c*s_
        rt = rf'\sqrt{{{c*c}-x^2}}'
        q.stem = T(rf'<p>Let $f(x)=§$, for $§\leq x\leq§$.</p>', q.g('f', sp.sqrt(c*c-x**2), rt), q.g('lo', -c), q.g('hi', c))
        P = q.part(T(rf'<p>Use the substitution $x=§\sin\theta$ to show that $\displaystyle\int f(x)\,\mathrm{{d}}x=§\int\left(1+\cos 2\theta\right)\,\mathrm{{d}}\theta$, for $-\dfrac{{\pi}}{{2}}\leq\theta\leq\dfrac{{\pi}}{{2}}$.</p>', q.g('c', c), q.g('hc', R(c*c, 2))), 4).proof().step(rf'$\frac{{\mathrm{{d}}x}}{{\mathrm{{d}}\theta}}={c}\cos\theta$', 'A1').step(rf'$\sqrt{{{c*c}-{c*c}\sin^2\theta}}={c}\cos\theta$, because $\cos\theta\geq0$', 'M1').step(rf'$\int{c*c}\cos^2\theta\,\mathrm{{d}}\theta$', 'A1').step(r'uses $\cos^2\theta=\frac{1}{2}\left(1+\cos 2\theta\right)$', 'M1').step(rf'${tx(R(c*c, 2))}\int\left(1+\cos 2\theta\right)\,\mathrm{{d}}\theta$', 'AG').note('Replace x, dx and the square root. Then use a double angle formula for the square of the cosine.')
        A = sp.expand(R(c*c, 2)*(th + s_*w))
        P = q.part(rf'<p>Hence show that $\displaystyle\int_{S("0")}^{{§}}f(x)\,\mathrm{{d}}x=¤$.</p>'.replace('§', q.g('X', X)).replace('¤', q.g('A', A)), 4).proof().step(rf'the limits for $\theta$ are $0$ and ${tx(th)}$', 'A1').step(rf'${tx(R(c*c, 2))}\left[\theta+\frac{{1}}{{2}}\sin 2\theta\right]_0^{{{tx(th)}}}$', 'A1').step(rf'${tx(R(c*c, 2))}\left({tx(th)}+\frac{{1}}{{2}}\times{tx(sp.sin(2*th))}\right)$', 'M1A1', (R(c*c, 2)*(th+sp.sin(2*th)/2), A)).step(f'$={tx(A)}$', 'AG').note('Change the limits as well, so that you do not have to go back to x.')
        B = sp.nsimplify(R(1, 3)*(c**3-(c*w)**3))
        P = q.part(T(r'<p>Find the exact value of $\displaystyle\int_0^{§}x\,f(x)\,\mathrm{d}x$.</p>', q.g('X', X)), 4).ans('value', B, tx(B)).step(rf'attempt to use the substitution $u={c*c}-x^2$, or inspection', 'M1').step(rf'$-\frac{{1}}{{3}}\left({c*c}-x^2\right)^{{\frac{{3}}{{2}}}}$', 'A1').step(f'attempt to use the limits: $-\\frac{{1}}{{3}}\\times{br(tx(c*w)) if c*w != int(c*w) else tx(c*w)}^3+\\frac{{1}}{{3}}\\times{c}^3$', 'M1', (B, B)).step(f'$={tx(B)}$', 'A1').note('The extra factor x is almost the derivative of the inside of the root, so a simple substitution works.')
        VV = sp.nsimplify(c*c*X - X**3/3)
        P = q.part(T(rf'<p>The region enclosed by the graph of $f$, the coordinate axes and the line $x=§$ is rotated through $2\pi$ about the $x$-axis. Find the exact volume of the solid formed.</p>', q.g('X', X)), 4).ans('value', pi*VV, tx(pi*VV)).step(rf'$\pi\int_0^{{{tx(X)}}}\left({c*c}-x^2\right)\,\mathrm{{d}}x$', 'M1').step(rf'$\pi\left[{c*c}x-\frac{{1}}{{3}}x^3\right]_0^{{{tx(X)}}}$', 'A1').step('attempt to use the limits', 'M1').step(f'$={tx(pi*VV)}$', 'A1').note('Square the function first. The square root disappears.')
    else:
        a, b = sorted(r.sample(range(1, 7), 2))
        A, B = r.int(1, 5), r.int(1, 5)
        p, s0 = A+B, A*b+B*a
        m = r.int(2, 5)
        f = (p*x+s0)/((x+a)*(x+b))
        dn = rf'\left(x+{a}\right)\left(x+{b}\right)'
        ft = rf'\frac{{{p}x+{s0}}}{{{dn}}}'
        q.stem = T(r'<p>Let $f(x)=§$, for $x\geq0$.</p>', q.g('f', f, ft))
        ab = rf'\frac{{{A}}}{{x+{a}}}+\frac{{{B}}}{{x+{b}}}'
        P = q.part('<p>Express $f(x)$ in partial fractions.</p>', 3).ans('expr', A/(x+a)+B/(x+b), ab).step(rf'${p}x+{s0}=A\left(x+{b}\right)+B\left(x+{a}\right)$', 'M1').step(f'${ab}$', 'A1A1').note('Put in the values of x that make each bracket zero.')
        q.part('<p>Hence show that $f$ is a decreasing function.</p>', 3).proof().step(rf"$f'(x)=-\frac{{{A}}}{{\left(x+{a}\right)^2}}-\frac{{{B}}}{{\left(x+{b}\right)^2}}$", 'M1A1').step(f"both squares are positive, so $f'(x){LT}0$ for all $x\\geq0$", 'R1').note('Differentiate the partial fractions. Every term is negative.')
        v = R(m+a, a)**A*R(m+b, b)**B
        P = q.part(T(r'<p>Find the exact value of $\displaystyle\int_0^{§}f(x)\,\mathrm{d}x$, giving your answer in the form $\ln q$, where $q\in\mathbb{Q}$.</p>', q.g('m', m)), 4).ans('value', sp.log(v), rf'\ln {br(tx(v))}' if v.q > 1 else rf'\ln {tx(v)}')
        ll = lambda c, d: rf'{cf(c)}\ln\left(x+{d}\right)'
        P.step(rf'$\left[{ll(A, a)}+{ll(B, b)}\right]_0^{{{m}}}$', 'M1A1').step(rf'${cf(A)}\ln {m+a}+{cf(B)}\ln {m+b}-{cf(A)}\ln {a}-{cf(B)}\ln {b}$', 'A1', (A*sp.log(m+a)+B*sp.log(m+b)-A*sp.log(a)-B*sp.log(b), sp.log(v))).step(f'${P.answers[0].tex}$', 'A1').note('Integrate each fraction to a logarithm and combine the logarithms.')
        need(v.p < 40000 and v.q < 4000)
        v2 = R(m+a, 1+a)**A*R(m+b, 1+b)**B
        need(v2.p < 40000)
        P = q.part(T(r'<p>Use the substitution $u=\mathrm{e}^x$ to find the exact value of $\displaystyle\int_0^{\ln §}§\,\mathrm{d}x$, giving your answer in the form $\ln q$, where $q\in\mathbb{Q}$.</p>', q.g('m', m), q.g('h', ((p*sp.exp(x)+s0)*sp.exp(x))/((sp.exp(x)+a)*(sp.exp(x)+b)), rf'\frac{{\mathrm{{e}}^x\left({p}\mathrm{{e}}^x+{s0}\right)}}{{\left(\mathrm{{e}}^x+{a}\right)\left(\mathrm{{e}}^x+{b}\right)}}')), 5).ans('value', sp.log(v2), rf'\ln {br(tx(v2))}' if v2.q > 1 else rf'\ln {tx(v2)}')
        P.step(r'$\mathrm{d}u=\mathrm{e}^x\,\mathrm{d}x$', 'M1').step(rf'the limits for $u$ are $1$ and ${m}$', 'A1').step(rf'$\int_1^{{{m}}}\frac{{{p}u+{s0}}}{{\left(u+{a}\right)\left(u+{b}\right)}}\,\mathrm{{d}}u$', 'A1').step(r'recognises the integral from part (c) with a different lower limit', 'M1').step(f'${P.answers[0].tex}$', 'A1').note('The factor e^x becomes part of du. What is left is the function f with u in place of x.')


@family('stat.continuous_study', 'Continuous random variables in depth', {'two_parts': ['AHL4.14', 'SL4.11', 'SL5.11', 'SL2.7'], 'cosine': ['AHL4.14', 'AHL5.16', 'SL5.10'], 'powers': ['AHL4.14', 'SL4.8', 'SL5.11', 'SL4.7']}, (1,), 'B', {'two_parts': 4, 'cosine': 5, 'powers': 4}, points='')
def continuous_study(q, r, route):
    if route == 'two_parts':
        a = r.int(1, 6)
        b = a + r.int(1, 7)
        kv = R(2, a*(2*b-a))
        need(kv*a*a/2 < R(1, 2) and kv.q < 200)
        cs = rf'\begin{{cases}}kx, & 0\leq x\leq {a}\\ {a if a > 1 else ""}k, & {a}{LT}x\leq {b}\\ 0, & \text{{otherwise}}\end{{cases}}'
        q.stem = '<p>A continuous random variable $X$ has the probability density function $f(x)=\\begin{cases}kx, & ' + S('0') + rf'\leq x\leq {q.g("a", a)}\\ {q.g("ka", a*k, (str(a) if a > 1 else "") + "k")}, & {q.g("a", a)}<x\leq {q.g("b", b)}\\ {S("0")}, & \text{{otherwise}}\end{{cases}}$, where $k$ is a positive constant.</p>'
        P = q.part('<p>Show that $k=§$.</p>'.replace('§', q.g('kv', kv)), 3).proof().step('recognises that the total area is $1$', 'M1').step(rf'area of the triangle: $\frac{{1}}{{2}}\times{a}\times {a if a > 1 else ""}k={tx(R(a*a, 2))}k$, area of the rectangle: ${b-a}\times {a if a > 1 else ""}k={a*(b-a) if a*(b-a) > 1 else ""}k$'.replace('$1k$', '$k$'), 'A1').step(rf'${tx(R(a*a, 2)+a*(b-a)) if R(a*a, 2)+a*(b-a) != 1 else ""}k=1$', 'A1', ((R(a*a, 2)+a*(b-a))*kv, 1)).step(f'$k={tx(kv)}$', 'AG').note('The graph makes a triangle and a rectangle. Their total area is 1.')
        mn = kv*(R(a**3, 3) + R(a, 2)*(b*b-a*a))
        P = q.part(r'<p>Find $\mathrm{E}(X)$.</p>', 4).ans('value', mn).step(rf'${tx(kv)}\int_0^{{{a}}}x^2\,\mathrm{{d}}x+{tx(a*kv)}\int_{{{a}}}^{{{b}}}x\,\mathrm{{d}}x$', 'M1A1').step(rf'$={tx(kv*R(a**3, 3))}+{tx(kv*R(a, 2)*(b*b-a*a))}$', 'A1', (mn, mn)).step(f'$={tx(mn)}$', 'A1').note('Multiply the density by x and integrate over each part separately.')
        md = b - 1/(2*a*kv)
        P = q.part('<p>Find the median of $X$.</p>', 3).ans('value', md).step(rf'the probability on the first part is ${tx(kv*R(a*a, 2))}{LT}\frac{{1}}{{2}}$, so the median is on the second part', 'R1').step(rf'${tx(a*kv)}\left({b}-m\right)=\frac{{1}}{{2}}$', 'M1', (a*kv*(b-md), R(1, 2))).step(f'$m={tx(md)}$', 'A1').note('First decide which part contains the median. The area on its right is one half.')
        c = a + R(b-a, 2)
        num, den = a*kv*(c-a), kv*R(a*a, 2) + a*kv*(c-a)
        P = q.part(T(rf'<p>Find ${Pr}\left(X>§\mid X<§\right)$.</p>', q.g('a', a), q.g('c', c)), 3).ans('value', num/den).step(rf'$\frac{{{Pr}\left({a}{LT}X{LT}{tx(c)}\right)}}{{{Pr}\left(X{LT}{tx(c)}\right)}}$', 'M1').step(rf'$\frac{{{tx(num)}}}{{{tx(den)}}}$', 'A1', (num/den, num/den)).step(f'$={tx(num/den)}$', 'A1').note('Divide the area between the two values by the whole area on the left of the second one.')
        pp = a*kv*(b-a)
        P = q.part(T('<p>Two independent observations of $X$ are made. Find the probability that exactly one of them is greater than $§$.</p>', q.g('a', a)), 3).ans('value', 2*pp*(1-pp)).step(rf'${Pr}(X{GT}{a})={tx(pp)}$', 'A1').step(rf'$2\times{tx(pp)}\times{tx(1-pp)}$', 'M1').step(f'$={tx(2*pp*(1-pp))}$', 'A1').note('The one that is greater can be the first or the second, so multiply by 2.')
    elif route == 'cosine':
        a, c = r.int(1, 6), r.int(1, 6)
        need(a*c > 1)
        ar = 'x' if c == 1 else rf'\frac{{x}}{{{c}}}'
        cs = rf'\cos {ar}' if c == 1 else rf'\cos\left({ar}\right)'
        sn = cs.replace('cos', 'sin')
        kv = 1/(a*c*pi)
        q.stem = T(r'<p>A continuous random variable $X$ has the probability density function $f(x)=§$, for $0\leq x\leq§$, and $f(x)=0$ otherwise, where $k$ is a constant.</p>', q.g('f', k*(a+sp.cos(x/c)), rf'k\left({a}+{cs}\right)'), q.g('hi', c*pi))
        P = q.part('<p>Show that $k=§$.</p>'.replace('§', q.g('kv', kv, rf'\frac{{1}}{{{a*c}\pi}}')), 3).proof().step(rf'$k\int_0^{{{tx(c*pi)}}}\left({a}+{cs}\right)\,\mathrm{{d}}x=1$', 'M1').step(rf'$k\left[{cf(a)}x+{cf(c)}{sn}\right]_0^{{{tx(c*pi)}}}=1$', 'A1').step(rf'${a*c}\pi k=1$', 'A1').step(rf'$k=\frac{{1}}{{{a*c}\pi}}$', 'AG').note('Integrate the density over the whole interval and put the result equal to 1.')
        p1 = kv*(a*c*pi/2+c)
        P = q.part(T(rf'<p>Find ${Pr}\left(X<§\right)$.</p>', q.g('h', c*pi/2)), 3).ans('value', p1, tx(sp.expand(p1))).step(rf'$\frac{{1}}{{{a*c}\pi}}\left[{cf(a)}x+{cf(c)}{sn}\right]_0^{{{tx(c*pi/2)}}}$', 'M1').step(rf'$\frac{{1}}{{{a*c}\pi}}\left({tx(a*c*pi/2)}+{c}\right)$', 'A1').step(f'$={tx(sp.expand(p1))}$', 'A1').note('Use the antiderivative from part (a) with the new upper limit.')
        P = q.part(T(rf'<p>Show that $\displaystyle\int_0^{{§}}x\,§\,\mathrm{{d}}x=§$.</p>', q.g('hi', c*pi), q.g('cs', sp.cos(x/c), cs), q.g('iv', -2*c*c)), 4).proof().step('attempt to use integration by parts', 'M1').step(rf'$\left[{cf(c)}x{sn}\right]_0^{{{tx(c*pi)}}}-\int_0^{{{tx(c*pi)}}}{cf(c)}{sn}\,\mathrm{{d}}x$', 'A1').step(rf'$\left[{cf(c)}x{sn}+{cf(c*c)}{cs}\right]_0^{{{tx(c*pi)}}}$', 'A1').step(rf'$-{c*c}-{c*c}$', 'A1').step(f'$={-2*c*c}$', 'AG').note('Differentiate x and integrate the cosine.')
        m = kv*(a*c*c*pi**2/2 - 2*c*c)
        P = q.part(r'<p>Hence find $\mathrm{E}(X)$.</p>', 3).ans('value', m, tx(sp.expand(m))).step(rf'$\frac{{1}}{{{a*c}\pi}}\int_0^{{{tx(c*pi)}}}x\left({a}+{cs}\right)\,\mathrm{{d}}x$', 'M1').step(rf'$\frac{{1}}{{{a*c}\pi}}\left({tx(R(a*c*c, 2)*pi**2)}-{2*c*c}\right)$', 'A1').step(f'$={tx(sp.expand(m))}$', 'A1').note('Split the integral into two parts. The second part is the result that you have just shown.')
        q.part(rf'<p>Explain why the median of $X$ is less than ${q.g("h", c*pi/2)}$.</p>', 2).proof().step(rf'from part (b), ${Pr}\left(X{LT}{tx(c*pi/2)}\right){GT}\frac{{1}}{{2}}$', 'M1').step('so half of the total probability is reached before this value', 'R1').note('Compare your answer to part (b) with one half.')
    else:
        a, m = r.int(1, 6), r.choice([1, 2, 3])
        xm = 'x' if m == 1 else f'x^{m}'
        kv = R(m+1, a**(m+1))
        q.stem = T(r'<p>A continuous random variable $X$ has the probability density function $f(x)=§$, for $0\leq x\leq§$, and $f(x)=0$ otherwise, where $k$ is a constant.</p>', q.g('f', k*x**m, 'k'+xm), q.g('a', a))
        P = q.part('<p>Find the value of $k$.</p>', 2).ans('value', kv, f'k={tx(kv)}').step(rf'$k\left[\frac{{x^{m+1}}}{{{m+1}}}\right]_0^{{{a}}}=1$', 'M1').step(f'$k={tx(kv)}$', 'A1').note('The total area is 1.')
        md = a/sp.Integer(2)**R(1, m+1)
        mt = rf'\frac{{{a}}}{{\sqrt{"" if m == 1 else f"[{m+1}]"}{{2}}}}'
        P = q.part('<p>Find the exact value of the median of $X$.</p>', 3).ans('value', md, mt).step(rf'${tx(R(1, a**(m+1))) if a > 1 else ""}m^{m+1}=\frac{{1}}{{2}}$', 'M1A1').step(f'$m={mt}$', 'A1').note('Integrate from 0 to m and put the result equal to one half.')
        e1, e2 = R(a*(m+1), m+2), R(a*a*(m+1), m+3)
        vr = e2-e1**2
        P = q.part(r'<p>Find $\mathrm{E}(X)$ and $\mathrm{Var}(X)$.</p>', 5).ans('tuple', (e1, vr), rf'\mathrm{{E}}(X)={tx(e1)},\;\mathrm{{Var}}(X)={tx(vr)}', names=('mean', 'variance'))
        P.step(rf'$\int_0^{{{a}}}{cf(kv)}x^{m+1}\,\mathrm{{d}}x$', 'M1').step(rf'$\mathrm{{E}}(X)={tx(e1)}$', 'A1').step(rf'$\mathrm{{E}}(X^2)=\int_0^{{{a}}}{cf(kv)}x^{m+2}\,\mathrm{{d}}x={tx(e2)}$', 'A1').step(rf'$\mathrm{{Var}}(X)={tx(e2)}-{sm(e1)}^2$', 'M1', (vr, vr)).step(rf'$\mathrm{{E}}(X)={tx(e1)},\;\mathrm{{Var}}(X)={tx(vr)}$', 'A1').note('Find the means of X and of X². Then subtract the square of the mean.')
        c, d = r.int(2, 6)*(m+2), r.nz(-9, 9)
        P = q.part(T(r'<p>Let $Y=§$. Find $\mathrm{E}(Y)$ and $\mathrm{Var}(Y)$.</p>', q.g('Y', c*sp.Symbol('X')+d, f'{c}X{signed(d)}')), 3).ans('tuple', (c*e1+d, c*c*vr), rf'\mathrm{{E}}(Y)={tx(c*e1+d)},\;\mathrm{{Var}}(Y)={tx(c*c*vr)}', names=('mean of Y', 'variance of Y')).step(rf'$\mathrm{{Var}}(Y)={c}^2\times{tx(vr)}$', 'M1', (c*c*vr, c*c*vr)).step(rf'$\mathrm{{E}}(Y)={tx(c*e1+d)},\;\mathrm{{Var}}(Y)={tx(c*c*vr)}$', 'A1A1').slip((c*e1+d, c*vr), 'The variance is multiplied by the square of the factor.').note('Adding a number does not change the variance. Multiplying changes it by the square of the factor.')
        w = 1-R(1, 2**(m+1))
        v = 3*w*w*(1-w)
        P = q.part(T('<p>Three independent observations of $X$ are made. Find the probability that exactly two of them are greater than $§$.</p>', q.g('h', R(a, 2))), 3).ans('value', v).step(rf'${Pr}\left(X{GT}{tx(R(a, 2))}\right)={tx(w)}$', 'A1').step(rf'$3\times{br(tx(w))}^2\times{tx(1-w)}$', 'M1').step(f'$={tx(v)}$', 'A1').note('Find the probability for one observation. Then use the binomial distribution with three trials.')


@family('alg.polynomial_study', 'Polynomials and their roots in depth', {'roots_in_sequence': ['AHL2.12', 'SL1.2', 'AHL2.15'], 'complex_quartic': ['AHL1.14', 'AHL2.12', 'AHL1.12'], 'powers_of_roots': ['AHL2.12', 'AHL1.15', 'SL2.7']}, (1,), 'B', {'roots_in_sequence': 4, 'complex_quartic': 4, 'powers_of_roots': 5}, points='')
def polynomial_study(q, r, route):
    if route == 'roots_in_sequence':
        a, m, d = r.choice([1, 1, 2]), r.nz(-4, 5), r.int(1, 6)
        rs = [m-d, m, m+d]
        need(0 not in rs)
        e1, e2, e3 = sum(rs), rs[0]*rs[1]+rs[0]*rs[2]+rs[1]*rs[2], rs[0]*rs[1]*rs[2]
        need(e2 != 0 and abs(a*e2) > 1)
        q.stem = T(r'<p>The equation $§+k=0$, where $k\in\mathbb{R}$, has three real roots that form an arithmetic sequence.</p>', q.g('p', a*x**3-a*e1*x**2+a*e2*x, lin([(a, 'x^3'), (-a*e1, 'x^2'), (a*e2, 'x')])))
        P = q.part(T('<p>By writing the roots as $u-d$, $u$ and $u+d$, show that $x=§$ is one of the roots.</p>', q.g('m', m)), 3).proof().step(f'the sum of the roots is $3u$', 'A1').step(rf'$3u={tx(R(e1))}$', 'M1').step(f'$u={m}$, and $u$ is one of the roots', 'R1', (3*m, e1)).step(f'$x={m}$ is a root', 'AG').note('The sum of the roots comes from the first two coefficients. The differences cancel.')
        P = q.part('<p>Find the value of $k$.</p>', 2).ans('value', sp.Integer(-a*e3), f'k={-a*e3}').step(f'substitutes $x={m}$ into the equation', 'M1').step(f'$k={-a*e3}$', 'A1').note('A root makes the expression zero.')
        o = [m-d, m+d]
        P = q.part('<p>Find the other two roots.</p>', 4).ans('set', [sp.Integer(v) for v in o], rf'x={o[0]},\;x={o[1]}')
        P.step(rf'attempt to divide by ${br(L1(1, -m))}$, or to use the product of the roots', 'M1').step(rf'${br(L1(1, -m))}{br(lin([(a, "x^2"), (-2*a*m, "x"), (a*(m*m-d*d), "")]))}=0$' if m*m != d*d else 'quadratic factor found', 'A1').step(rf'$x={o[0]},\;x={o[1]}$', 'A1A1').note('Divide by the known factor and solve the quadratic equation.')
        P = q.part(T('<p>Solve the inequality $§+k>0$, for this value of $k$.</p>', q.g('p', a*x**3-a*e1*x**2+a*e2*x, lin([(a, 'x^3'), (-a*e1, 'x^2'), (a*e2, 'x')]))), 3).ans('region', [(rs[0], rs[1]), (rs[2], sp.oo)], rf'{rs[0]}{LT}x{LT}{rs[1]}\;\text{{ or }}\;x{GT}{rs[2]}').step('attempt to use the graph or a table of signs', 'M1').step(rf'${rs[0]}{LT}x{LT}{rs[1]}\;\text{{ or }}\;x{GT}{rs[2]}$', 'A1A1').note('The cubic goes from bottom left to top right, and it changes sign at each root.')
        N = (-a*e3*x**3 + a*e2*x**2 - a*e1*x + a)
        s = 1 if e3 < 0 else -1
        N = sp.expand(N*s)
        P = q.part(r'<p>Find a cubic equation with integer coefficients whose roots are the reciprocals of these three roots.</p>', 3).ans('eqn', N, lin([(N.coeff(x, 3), 'x^3'), (N.coeff(x, 2), 'x^2'), (N.coeff(x, 1), 'x'), (N.subs(x, 0), '')]) + '=0').step(r'replaces $x$ with $\frac{1}{x}$, or finds the sums and the product of the new roots', 'M1').step(rf'attempt to multiply by $x^3$', 'M1').step(f'${lin([(N.coeff(x, 3), "x^3"), (N.coeff(x, 2), "x^2"), (N.coeff(x, 1), "x"), (N.subs(x, 0), "")])}=0$', 'A1').note('Replace x with 1/x and multiply by the highest power of x. The coefficients come out in the opposite order.')
    elif route == 'complex_quartic':
        p, s1 = r.nz(-3, 3), r.nz(-3, 3)
        u, v = r.int(1, 4), r.int(1, 4)
        need(p != s1 and p+s1 != 0 and u != v)
        q1, q2 = z**2-2*p*z+p*p+u*u, z**2-2*s1*z+s1*s1+v*v
        Q = sp.expand(q1*q2)
        co_ = [Q.coeff(z, i) if i else Q.subs(z, 0) for i in range(5)]
        need(all(abs(c) > 1 for c in co_[:4]))
        qt = lambda e, w='z': lin([(e.coeff(z, i) if i else e.subs(z, 0), '' if i == 0 else w if i == 1 else f'{w}^{i}') for i in range(4, -1, -1)])
        q.stem = T(r'<p>Consider the equation $§=0$, where $z\in\mathbb{C}$. One of its roots is $§$.</p>', q.g('Q', Q, qt(Q)), q.g('w', p+u*sp.I, cn(p+u*sp.I)))
        q.part('<p>Write down another complex root of the equation, and explain how you know that it is a root.</p>', 2).ans('value', p-u*sp.I, cn(p-u*sp.I)).step(f'${cn(p-u*sp.I)}$', 'A1').step('the coefficients are real, so the complex roots are in conjugate pairs', 'R1').note('Change the sign of the imaginary part.')
        P = q.part('<p>Find the quadratic factor with real coefficients that has these two roots.</p>', 2).ans('expr', q1, qt(q1)).step(rf'sum ${2*p}$ and product ${p*p+u*u}$', 'M1').step(f'${qt(q1)}$', 'A1').note('Use the sum and the product of the two conjugate roots.')
        P = q.part('<p>Find the other two roots.</p>', 5).ans('set', [s1+v*sp.I, s1-v*sp.I], rf'z={cn(s1+v*sp.I)},\;z={cn(s1-v*sp.I)}').step('attempt to find the other quadratic factor', 'M1').step(f'${qt(q2)}$', 'A1A1').step('attempt to solve the quadratic equation', 'M1').step(rf'$z={cn(s1+v*sp.I)},\;z={cn(s1-v*sp.I)}$', 'A1').note('Compare the highest and the lowest coefficients to find the other factor. Check with one more coefficient.')
        P = q.part('<p>The four roots are the vertices of a quadrilateral in the Argand diagram. Find its area.</p>', 3).ans('value', sp.Integer((u+v)*abs(p-s1))).step('recognises that the quadrilateral is a trapezoid with two vertical sides', 'M1').step(f'parallel sides ${2*u}$ and ${2*v}$, distance ${abs(p-s1)}$', 'A1').step(f'area ${(u+v)*abs(p-s1)}$', 'A1', (R(2*u+2*v, 2)*abs(p-s1), (u+v)*abs(p-s1))).note('Conjugate roots are above each other. Draw the four points first.')
        c = r.choice([2, 3])
        Q2 = sp.expand(c**4*Q.subs(z, z/c))
        P = q.part(T(r'<p>Find a quartic equation with integer coefficients whose roots are $§$ times the roots of this equation.</p>', q.g('c', c)), 3).ans('eqn', Q2, qt(Q2)+'=0').step(rf'replaces $z$ with $\frac{{z}}{{{c}}}$', 'M1').step(rf'attempt to multiply by ${c}^4$', 'M1').step(f'${qt(Q2)}=0$', 'A1').note('If w is a new root, then w divided by the factor is an old root. Put this into the equation.')
    else:
        s, p = r.nz(-5, 5), r.nz(-6, 6)
        need(s*s-4*p != 0 and abs(s) > 1 and abs(p) > 1 and not square(s*s-4*p))
        al, be = r'\alpha', r'\beta'
        q.stem = T(r'<p>The roots of the equation $§=0$ are $\alpha$ and $\beta$. Let $S_n=\alpha^n+\beta^n$, where $n\in\mathbb{N}$.</p>', q.g('p', x**2-s*x+p, lin([(1, 'x^2'), (-s, 'x'), (p, '')])))
        Sn = [2, s]
        while len(Sn) < 7:
            Sn.append(s*Sn[-1]-p*Sn[-2])
        need(Sn[2] != 0 and Sn[3] != 0)
        q.part(r'<p>Write down the value of $\alpha+\beta$ and the value of $\alpha\beta$.</p>', 2).ans('tuple', (s, p), rf'\alpha+\beta={s},\;\alpha\beta={p}', names=('sum', 'product')).step(rf'$\alpha+\beta={s},\;\alpha\beta={p}$', 'A1A1').note('Read them from the coefficients. The sum has the opposite sign.')
        q.part(T('<p>Show that $S_2=§$.</p>', q.g('S2', Sn[2])), 2).proof().step(r'$\alpha^2+\beta^2=\left(\alpha+\beta\right)^2-2\alpha\beta$', 'M1').step(rf'${sm(s)}^2-2\times{sm(p)}$', 'A1', (s*s-2*p, Sn[2])).step(f'$={Sn[2]}$', 'AG').note('Expand the square of the sum.')
        rc = lin([(s, 'S_{n+1}'), (-p, 'S_n')])
        q.part(T('<p>Show that $S_{n+2}=§S_{n+1}§S_n$ for all $n\\in\\mathbb{N}$.</p>', q.g('s', s), q.g('mp', -p, signed(-p))), 3).proof().step(rf'$\alpha^2={lin([(s, al), (-p, "")])}$ and $\beta^2={lin([(s, be), (-p, "")])}$', 'M1').step(rf'$\alpha^{{n+2}}={lin([(s, al+"^{n+1}"), (-p, al+"^n")])}$ and $\beta^{{n+2}}={lin([(s, be+"^{n+1}"), (-p, be+"^n")])}$', 'A1').step('attempt to add the two equations', 'M1').step(f'$S_{{n+2}}={rc}$', 'AG').note('Each root satisfies the equation. Multiply the equation by a power of the root, and add the two results.')
        P = q.part(T('<p>Hence find the value of $S_5$.</p>'), 3).ans('value', sp.Integer(Sn[5])).step(f'$S_3={Sn[3]}$', 'M1').step(f'$S_4={Sn[4]}$', 'A1').step(f'$S_5={Sn[5]}$', 'A1').note('Use the rule three times, starting with S₁ and S₂.')
        E_ = sp.expand(p*x**2 - Sn[3]*x + p*p)
        g_ = math.gcd(math.gcd(p, Sn[3]), p*p)
        E_ = sp.expand(E_/g_*(1 if p > 0 else -1))
        P = q.part(r'<p>Find a quadratic equation with integer coefficients whose roots are $\dfrac{\alpha^2}{\beta}$ and $\dfrac{\beta^2}{\alpha}$.</p>'.replace('^2', '^' + S('2')), 5).ans('eqn', E_, lin([(E_.coeff(x, 2), 'x^2'), (E_.coeff(x, 1), 'x'), (E_.subs(x, 0), '')]) + '=0')
        P.step(r'sum of the new roots: $\frac{\alpha^3+\beta^3}{\alpha\beta}$', 'M1').step(f'$={tx(R(Sn[3], p))}$', 'A1').step(rf'product of the new roots: $\alpha\beta={p}$', 'M1A1').step(f'${P.answers[0].tex}$', 'A1').note('Find the sum and the product of the new roots in terms of S₃ and the product αβ.')


@family('alg.proof_study', 'Proof in depth', {'sum_with_powers': ['AHL1.15', 'SL1.8', 'SL1.6'], 'divisibility': ['AHL1.15', 'SL1.6', 'SL1.7'], 'inequalities': ['AHL1.15', 'SL1.6', 'SL2.7']}, (1,), 'B', {'sum_with_powers': 4, 'divisibility': 4, 'inequalities': 5}, points='')
def proof_study(q, r, route):
    if route == 'sum_with_powers':
        a = r.choice([2, 3, 4, 5, 6, -2, -3, 7, 8, 9])
        d = (1-a)**2
        at = sm(a)
        N = r.int(4, 7)
        f = lambda m: sum(i*a**(i-1) for i in range(1, m+1))
        need(abs(f(N)) < 60000)
        ex = rf'\frac{{1+{br(f"{a-1}n-1") if a > 2 else br("n-1") if a == 2 else br(f"{a-1}n-1")}{at}^n}}{{{d}}}' if d > 1 else rf'1+\left(n-1\right){at}^n'
        fe = (1+((a-1)*n-1)*sp.Integer(a)**n)/sp.Integer(d)
        q.stem = T(r'<p>Consider the sum $S_n=\displaystyle\sum_{r=1}^{n}r\times §^{r-1}$, where $n\in\mathbb{Z}^+$.</p>', q.g('a', a, at))
        P = q.part(T('<p>Find the value of $S_3$.</p>'), 2).ans('value', sp.Integer(f(3))).step(f'$1+2\\times{at}+3\\times{at}^2$', 'M1', (1+2*a+3*a*a, f(3))).step(f'$={f(3)}$', 'A1').note('Write the three terms and add them.')
        P = q.part('<p>Use mathematical induction to prove that $S_n=§$ for all $n\\in\\mathbb{Z}^+$.</p>'.replace('§', q.g('F', fe, ex)), 7).proof()
        P.step(f'for $n=1$, the sum is $1$ and the formula gives ${"" if d == 1 else chr(92)+"frac{"}1+{br(str(a-2))}\\times{at}{"" if d == 1 else "}{"+str(d)+"}"}=1$', 'R1', ((1+(a-2)*a)/sp.Integer(d), 1)).step('assume that the formula is true for $n=k$', 'M1').step(rf'$S_{{k+1}}={ex.replace("n", "k")}+\left(k+1\right)\times{at}^k$', 'M1A1')
        P.step((rf'$=\frac{{1+{at}^k\left({lin([(a-1, "k"), (-1, "")])}+{d}k+{d}\right)}}{{{d}}}$' if d > 1 else rf'$=1+2k\times{at}^k$'), 'A1').step((rf'$=\frac{{1+\left({lin([(a-1, "(k+1)"), (-1, "")])}\right){at}^{{k+1}}}}{{{d}}}$' if d > 1 else rf'$=1+k\times{at}^{{k+1}}$'), 'A1').step('the formula is true for $n=1$, and if it is true for $n=k$ then it is true for $n=k+1$, so it is true for all $n\\in\\mathbb{Z}^+$', 'R1').note('Add the next term to the assumed formula. Then take out the power as a common factor and compare with the formula for k + 1.')
        P = q.part(T('<p>Hence find the value of $S_{§}$.</p>', q.g('N', N)), 2).ans('value', sp.Integer(f(N))).step(f'attempt to substitute $n={N}$ into the formula', 'M1').step(f'$={f(N)}$', 'A1').note('Put the number of terms into the formula.')
        b = R(1, r.int(2, 9))*r.choice([1, 1, -1])
        need(b != -R(1, 1))
        q.part(T(r'<p>Use the infinite geometric series for $\dfrac{1}{1-x}$ to show that $1+2x+3x^2+4x^3+\ldots=\dfrac{1}{(1-x)^2}$, for $-1<x<1$.</p>'), 2).proof().step(r'$1+x+x^2+x^3+\ldots=\frac{1}{1-x}$', 'M1').step(r'differentiating both sides gives $1+2x+3x^2+\ldots=\frac{1}{\left(1-x\right)^2}$', 'A1').note('Write the geometric series and differentiate every term.')
        P = q.part(T(r'<p>Hence find the exact value of $\displaystyle\sum_{r=1}^{\infty}r\times\left(§\right)^{r-1}$.</p>', q.g('b', b)), 2).ans('value', 1/(1-b)**2).step(rf'$\frac{{1}}{{\left(1-{sm(b) if b < 0 else tx(b)}\right)^2}}$', 'M1', (1/(1-b)**2, 1/(1-b)**2)).step(f'$={tx(1/(1-b)**2)}$', 'A1').note('This is the series in part (d) with a number in place of x.')
    elif route == 'divisibility':
        m = r.choice([3, 4, 5, 6, 7, 8, 9, 11, 12, 13])
        c = r.int(2, 9)
        a = c + m
        b = r.choice([v for v in range(2, 3*m) if (v+1) % m == 0] or [m-1])
        need(a <= 15 and a % m != 0 and b > 1)
        f = lambda i: a**i + b*c**i
        ft = rf'{a}^n+{b}\times{c}^n'
        q.stem = T(r'<p>Let $f(n)=§$, where $n\in\mathbb{N}$.</p>', q.g('f', sp.Integer(a)**n+b*sp.Integer(c)**n, ft))
        q.part(T('<p>Find the value of $f(0)$ and the value of $f(1)$.</p>'), 2).ans('tuple', (f(0), f(1)), f'f(0)={f(0)},\\;f(1)={f(1)}', names=('f(0)', 'f(1)')).step(f'$f(0)={f(0)},\\;f(1)={f(1)}$', 'A1A1').note('Any number to the power 0 is 1.')
        P = q.part(T('<p>Use mathematical induction to prove that $f(n)$ is divisible by $§$ for all $n\\in\\mathbb{N}$.</p>', q.g('m', m)), 7).proof()
        P.step(f'$f(0)={f(0)}={m}\\times{f(0)//m}$, so the statement is true for $n=0$', 'R1', (f(0), m*(f(0)//m))).step(rf'assume that ${a}^k+{b}\times{c}^k={m}A$, where $A\in\mathbb{{Z}}$', 'M1').step(rf'$f(k+1)={a}\times{a}^k+{b*c}\times{c}^k$', 'M1').step(rf'$={a}\left({m}A-{b}\times{c}^k\right)+{b*c}\times{c}^k$', 'A1').step(rf'$={a*m}A-{a*b-b*c}\times{c}^k$', 'A1').step(rf'$={m}\left({a}A-{b}\times{c}^k\right)$, which is divisible by ${m}$', 'A1').step('the statement is true for $n=0$, and if it is true for $n=k$ then it is true for $n=k+1$, so it is true for all $n\\in\\mathbb{N}$', 'R1').note('Use the assumption to replace one of the powers. Then take out the divisor as a factor.')
        u, v = r.choice([(2, 3), (2, 5), (3, 5), (2, 7), (3, 7), (5, 7), (2, 9), (3, 4), (3, 8), (5, 6), (2, 11), (3, 10), (5, 8)])
        P = q.part(T(r'<p>Use proof by contradiction to show that $\log_{§}§$ is irrational.</p>', q.g('u', u), q.g('v', v)), 5).proof()
        P.step(rf'assume that $\log_{{{u}}}{v}=\frac{{p}}{{q}}$, where $p,\,q\in\mathbb{{Z}}^+$', 'M1').step(rf'${u}^{{\frac{{p}}{{q}}}}={v}$', 'A1').step(rf'${u}^p={v}^q$', 'A1').step(f'the prime factors of the left side and of the right side are different, so the two sides cannot be equal', 'R1').step(rf'this is a contradiction, so $\log_{{{u}}}{v}$ is irrational', 'R1').note('Assume that it is a fraction, and change the logarithm into an equation with powers. Compare the prime factors.')
    else:
        a = r.int(2, 12)
        h = r.int(2, 9)
        q.stem = ''
        q.part(T(r'<p>By considering $\left(\sqrt{x}-\dfrac{§}{\sqrt{x}}\right)^2$, show that $x+\dfrac{§}{x}\geq§$ for all $x>0$.</p>', q.g('a', a), q.g('a2', a*a), q.g('ta', 2*a)), 3).proof().step(rf'$\left(\sqrt{{x}}-\frac{{{a}}}{{\sqrt{{x}}}}\right)^2=x-{2*a}+\frac{{{a*a}}}{{x}}$', 'M1A1').step('a square is never negative', 'R1').step(rf'$x+\frac{{{a*a}}}{{x}}\geq{2*a}$', 'AG').note('Expand the square. It is at least zero.')
        q.part(T(r'<p>Write down the value of $x$ for which $x+\dfrac{§}{x}=§$.</p>', q.g('a2', a*a), q.g('ta', 2*a)), 1).ans('value', sp.Integer(a), f'x={a}').step(f'$x={a}$', 'A1').note('The square is zero when its two terms are equal.')
        w = -r.int(1, 9)
        q.part(T(r'<p>A student says that $x+\dfrac{§}{x}\geq§$ for all $x\in\mathbb{R}$, $x\neq0$. Use a counterexample to show that this is false.</p>', q.g('a2', a*a), q.g('ta', 2*a)), 2).proof().step(f'uses a negative number, for example $x=-1$', 'M1').step(rf'the left side is $-1-{a*a}={-1-a*a}$, which is less than ${2*a}$', 'A1', (-1-a*a, -1-a*a)).note('Try a negative number.')
        q.part(T(r'<p>Use mathematical induction to prove that $§^n\geq1+§n$ for all $n\in\mathbb{Z}^+$.</p>', q.g('b', h+1), q.g('h', h)), 7).proof().step(f'for $n=1$, ${h+1}\\geq1+{h}$ is true', 'R1').step(rf'assume that ${h+1}^k\geq1+{h}k$', 'M1').step(rf'${h+1}^{{k+1}}={h+1}\times{h+1}^k\geq{h+1}\left(1+{h}k\right)$', 'M1A1').step(rf'${h+1}+{h*(h+1)}k=1+{h}\left(k+1\right)+{h*h}k$', 'A1').step(rf'${h*h}k>0$, so ${h+1}^{{k+1}}\geq1+{h}\left(k+1\right)$', 'R1').step('the statement is true for $n=1$, and if it is true for $n=k$ then it is true for $n=k+1$, so it is true for all $n\\in\\mathbb{Z}^+$', 'R1').note('Multiply the assumption by the base. Then show that what you get is at least the right side for k + 1.')
        c = r.int(2, 5)
        q.part(T(r'<p>The numbers $u$ and $v$ are positive and $uv=§$. Use a result from this question, or another method, to find the least possible value of $u+v$.</p>', q.g('uv', (a*c)**2)), 2).ans('value', sp.Integer(2*a*c)).step(rf'$v=\frac{{{(a*c)**2}}}{{u}}$, and the method of part (a) gives $u+\frac{{{(a*c)**2}}}{{u}}\geq2\times{a*c}$', 'M1').step(f'least value ${2*a*c}$', 'A1').note('Write v in terms of u. The sum has the same form as in part (a), with a different number.')


@family('vec.figure_study', 'Triangles and planes in space', {'triangle': ['AHL3.12', 'AHL3.13', 'AHL3.16', 'AHL3.17'], 'crossing_lines': ['AHL3.12', 'AHL3.13', 'SL1.6'], 'two_planes': ['AHL3.17', 'AHL3.18', 'AHL3.16', 'AHL3.14']}, (1,), 'B', {'triangle': 3, 'crossing_lines': 5, 'two_planes': 4}, points='ABCDPQOX')
def figure_study(q, r, route):
    if route == 'triangle':
        A = V(r.int(-4, 4), r.int(-4, 4), r.int(-4, 4))
        u, v = V(r.int(-3, 4), r.int(-3, 4), r.int(-3, 4)), V(r.int(-3, 4), r.int(-3, 4), r.int(-3, 4))
        N = u.cross(v)
        need(all(N) and u.dot(v) != 0 and u.dot(u) != v.dot(v) and all(sum(1 for c in w if c == 0) <= 1 for w in (u, v)))
        B, C = A+u, A+v
        nn = N.dot(N)
        need(nn <= 420 and max(map(abs, N)) <= 14)
        q.stem = T('<p>The points $A§$, $B§$ and $C§$ are the vertices of a triangle.</p>', q.g('A', tuple(A), co(A)), q.g('B', tuple(B), co(B)), q.g('C', tuple(C), co(C)))
        cs = sp.nsimplify(u.dot(v)/sp.sqrt(u.dot(u)*v.dot(v)))
        P = q.part(r'<p>Find $\cos B\hat{A}C$.</p>', 4).ans('value', cs, tx(cs)).step(rf'$\overrightarrow{{AB}}={col(u)}$ and $\overrightarrow{{AC}}={col(v)}$', 'A1').step('attempt to use the scalar product', 'M1').step(rf'scalar product ${u.dot(v)}$, magnitudes $\sqrt{{{u.dot(u)}}}$ and $\sqrt{{{v.dot(v)}}}$', 'A1').step(rf'${tx(cs)}$', 'A1').note('Both vectors must start at A.')
        P = q.part(r'<p>Find $\overrightarrow{AB}\times\overrightarrow{AC}$, and hence find the exact area of the triangle.</p>', 4).ans('value', sp.sqrt(nn)/2, tx(sp.sqrt(nn)/2)).step('attempt to find the vector product', 'M1').step(f'${col(N)}$', 'A1').step(rf'$\frac{{1}}{{2}}\sqrt{{{nn}}}$', 'M1').step(f'$={tx(sp.sqrt(nn)/2)}$', 'A1').note('The area of the triangle is half the length of the vector product.')
        D0 = A.dot(N)
        g_ = math.gcd(math.gcd(*[abs(int(c)) for c in N[:2]]), abs(int(N[2])))
        need(D0 % g_ == 0)
        M = N/g_
        D0 = D0/g_
        need(D0 != 0)
        pe = lin([(M[0], 'x'), (M[1], 'y'), (M[2], 'z')]) + f'={D0}'
        P = q.part('<p>Find a Cartesian equation of the plane that contains the triangle.</p>', 2).ans('eqn', M[0]*x+M[1]*y+M[2]*z-D0, pe).step('uses the vector product as the normal of the plane', 'M1').step(f'${pe}$', 'A1').note('The vector product gives the coefficients. Put in one point to find the constant.')
        D = B+v
        P = q.part('<p>The point $D$ is such that $ABDC$ is a parallelogram. Find the coordinates of $D$.</p>', 2).ans('tuple', tuple(D), co(D)).step(r'$\overrightarrow{BD}=\overrightarrow{AC}$', 'M1').step(f'${co(D)}$', 'A1').note('Opposite sides of a parallelogram are equal vectors. Follow the order of the letters.')
        h = sp.sqrt(R(nn, u.dot(u)))
        P = q.part('<p>Find the exact distance from $C$ to the line $(AB)$.</p>', 3).ans('value', h, tx(h)).step(rf'area $=\frac{{1}}{{2}}\times\sqrt{{{u.dot(u)}}}\times h$', 'M1').step(rf'$h=\frac{{\sqrt{{{nn}}}}}{{\sqrt{{{u.dot(u)}}}}}$', 'A1', (h, h)).step(f'$={tx(h)}$', 'A1').note('This distance is the height of the triangle when AB is the base. Use the area that you have found.')
    elif route == 'crossing_lines':
        p, s = r.choice([(1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2), (1, 4), (3, 4)])
        c, d = r.choice([(1, 1), (1, 2), (2, 1), (3, 1), (1, 3)])
        f1, f2 = R(p, p+s), R(c, c+d)
        l = f1/((1-f2)+f1*f2)
        m = l*(1-f2)/f1
        ca, cb = l*(1-f2), l*f2
        va, vb = r'\boldsymbol{a}', r'\boldsymbol{b}'
        q.stem = T(rf'<p>In triangle $OAB$, $\overrightarrow{{OA}}={va}$ and $\overrightarrow{{OB}}={vb}$. The point $P$ lies on $[OA]$ such that $OP:PA=§:§$. The point $Q$ lies on $[AB]$ such that $AQ:QB=§:§$. The lines $(OQ)$ and $(BP)$ meet at the point $X$.</p>', q.g('p', p), q.g('s', s), q.g('c', c), q.g('d', d))
        O_, A_, B_ = (0, 0), (6, 0), (2, 4)
        Pp = (6*float(f1), 0)
        Qp = (6-4*float(f2), 4*float(f2))
        X_ = (6*float(ca)+2*float(cb), 4*float(cb))
        q.figure = Plane(280, 190).seg(O_, A_).seg(A_, B_).seg(B_, O_).seg(O_, Qp).seg(B_, Pp).dot(Pp).dot(Qp).dot(X_).text(O_, 'O', -9, 6).text(A_, 'A', 10, 6).text(B_, 'B', 0, -9).text(Pp, 'P', 0, 14).text(Qp, 'Q', 10, -5).text(X_, 'X', -9, -7).svg()
        q.stem += '{FIG}'
        ab = lambda i, j: lin([(i, va), (j, vb)])
        nm = ('coefficient of a', 'coefficient of b')
        q.part(rf'<p>Find $\overrightarrow{{OQ}}$ and $\overrightarrow{{BP}}$ in terms of ${va}$ and ${vb}$.</p>', 4).ans('tuple', (1-f2, f2, f1, -1), rf'\overrightarrow{{OQ}}={ab(1-f2, f2)},\;\overrightarrow{{BP}}={ab(f1, -1)}', names=('a in OQ', 'b in OQ', 'a in BP', 'b in BP')).step(rf'$\overrightarrow{{OQ}}={va}+{tx(f2)}\left({vb}-{va}\right)$', 'M1').step(rf'$\overrightarrow{{BP}}=-{vb}+{tx(f1)}{va}$', 'M1').step(rf'$\overrightarrow{{OQ}}={ab(1-f2, f2)},\;\overrightarrow{{BP}}={ab(f1, -1)}$', 'A1A1').note('Go along the sides of the triangle. Use the ratios to find the fractions of the sides.')
        P = q.part(rf'<p>Hence find $\overrightarrow{{OX}}$ in terms of ${va}$ and ${vb}$.</p>', 6).ans('tuple', (ca, cb), rf'\overrightarrow{{OX}}={ab(ca, cb)}', names=nm)
        P.step(r'$\overrightarrow{OX}=\lambda\,\overrightarrow{OQ}$ and $\overrightarrow{OX}=\overrightarrow{OB}+\mu\,\overrightarrow{BP}$', 'M1').step(rf'attempt to compare the coefficients of ${va}$ and ${vb}$', 'M1').step(rf'${cf(1-f2)}\lambda={cf(f1)}\mu$ and ${cf(f2)}\lambda=1-\mu$', 'A1').step(rf'$\lambda={tx(l)}$', 'A1', (l*(1-f2), f1*m), (l*f2, 1-m)).step(rf'$\overrightarrow{{OX}}={ab(ca, cb)}$', 'A2').note('Write OX in two ways, along each line. The vectors a and b are not parallel, so their coefficients must be equal.')
        need(l != 1)
        q.part('<p>Write down the value of $\\dfrac{OX}{XQ}$.</p>', 1).ans('value', l/(1-l)).step(f'${tx(l/(1-l))}$', 'A1').note('The number λ tells you what fraction of OQ is covered by OX.')
        la, lb = r.int(1, 6), r.int(1, 6)
        need(la != lb)
        W = l.q
        n2 = (ca*la)**2 + (cb*lb)**2 + ca*cb*la*lb
        P = q.part(T(rf'<p>It is given that $OA=§$, $OB=§$ and $A\hat{{O}}B=§^\circ$. Find the exact length of $[OX]$.</p>', q.g('la', la), q.g('lb', lb), q.g('an', 60)), 4).ans('value', sp.sqrt(n2), tx(sp.sqrt(n2))).step(rf'$\left|\overrightarrow{{OX}}\right|^2=\overrightarrow{{OX}}\cdot\overrightarrow{{OX}}$', 'M1').step(rf'${va}\cdot{vb}={tx(R(la*lb, 2))}$', 'A1').step(rf'${tx(ca)}^2\times{la**2}+{tx(cb)}^2\times{lb**2}+2\times{tx(ca)}\times{tx(cb)}\times{tx(R(la*lb, 2))}$'.replace(tx(ca)+'^2', br(tx(ca))+'^2').replace(tx(cb)+'^2', br(tx(cb))+'^2') if ca != cb else rf'${br(tx(ca))}^2\left({la**2}+{lb**2}+2\times{tx(R(la*lb, 2))}\right)$', 'A1', (n2, n2)).step(f'$OX={tx(sp.sqrt(n2))}$', 'A1').note('The square of a length is the scalar product of the vector with itself. Expand it with a·a, b·b and a·b.')
    else:
        N1, N2 = V(r.int(-3, 3), r.int(-3, 3), r.int(-3, 3)), V(r.int(-3, 3), r.int(-3, 3), r.int(-3, 3))
        d = N1.cross(N2)
        need(all(N1) and all(N2) and all(d) and N1.dot(N2) != 0)
        g_ = math.gcd(math.gcd(abs(int(d[0])), abs(int(d[1]))), abs(int(d[2])))
        d0 = d/g_
        P0 = V(r.int(-3, 4), r.int(-3, 4), 0)
        D1, D2 = N1.dot(P0), N2.dot(P0)
        need(D1 != 0 and D2 != 0)
        pt_ = lambda N, D: lin([(N[0], 'x'), (N[1], 'y'), (N[2], 'z')])
        ee = lambda N: N[0]*x+N[1]*y+N[2]*z
        q.stem = T(r'<p>The planes $\mathit{\Pi}_1$ and $\mathit{\Pi}_2$ have equations $§=§$ and $§=§$.</p>', q.g('Pa', ee(N1), pt_(N1, D1)), q.g('Pad', D1), q.g('Pb', ee(N2), pt_(N2, D2)), q.g('Pbd', D2))
        cs = abs(N1.dot(N2))/sp.sqrt(N1.dot(N1)*N2.dot(N2))
        cs = sp.nsimplify(cs)
        need(cs != 1)
        P = q.part(r'<p>The acute angle between the planes is $\theta$. Find the exact value of $\cos\theta$.</p>', 3).ans('value', cs, tx(cs)).step('attempt to use the scalar product of the two normal vectors', 'M1').step(rf'scalar product ${N1.dot(N2)}$, magnitudes $\sqrt{{{N1.dot(N1)}}}$ and $\sqrt{{{N2.dot(N2)}}}$', 'A1').step(rf'$\cos\theta={tx(cs)}$', 'A1').note('The angle between two planes is the angle between their normals. For the acute angle the cosine is positive.')
        P = q.part(T(r'<p>Show that the point $A§$ lies on both planes.</p>', q.g('A', tuple(P0), co(P0))), 2).proof().step('substitutes the coordinates into both equations', 'M1').step(f'the left sides are ${D1}$ and ${D2}$, so the point lies on both planes', 'A1').note('Put the coordinates into each equation.')
        P = q.part(r'<p>Find a vector equation of the line $L$ in which the two planes meet.</p>', 4).ans('line', (tuple(P0), tuple(d0)), rf'\boldsymbol{{r}}={col(P0)}+\lambda{col(d0)}').step('attempt to find the vector product of the two normal vectors', 'M1').step(f'direction ${col(d0)}$', 'A1A1').step(rf'$\boldsymbol{{r}}={col(P0)}+\lambda{col(d0)}$', 'A1').note('The line is perpendicular to both normals, so the vector product of the normals gives its direction. You already have a point on it.')
        P1 = V(r.int(-4, 5), r.int(-4, 5), r.int(-4, 5))
        e = P1.dot(d0)
        need(e != 0 and max(abs(c) for c in d0) < 13)
        pe = lin([(d0[0], 'x'), (d0[1], 'y'), (d0[2], 'z')]) + f'={e}'
        P = q.part(T(r'<p>The plane $\mathit{\Pi}_3$ is perpendicular to both $\mathit{\Pi}_1$ and $\mathit{\Pi}_2$ and contains the point $B§$. Find a Cartesian equation of $\mathit{\Pi}_3$.</p>', q.g('B', tuple(P1), co(P1))), 3).ans('eqn', ee(d0)-e, pe).step('recognises that the direction of $L$ is normal to the third plane', 'M1').step('attempt to use the coordinates of $B$ to find the constant', 'M1').step(f'${pe}$', 'A1').note('A plane that is perpendicular to both planes is perpendicular to their common line.')
        l0 = R(e - P0.dot(d0), d0.dot(d0))
        ds = abs(e-P0.dot(d0))/sp.sqrt(d0.dot(d0))
        need(l0 != 0)
        P = q.part(r'<p>Find the exact distance from $A$ to $\mathit{\Pi}_3$.</p>'.replace('_3', '_{' + S('3') + '}'), 3).ans('value', sp.nsimplify(ds), tx(sp.nsimplify(ds))).step(rf'attempt to find where $L$ meets the third plane: $\lambda={tx(l0)}$', 'M1A1').step(f'distance ${tx(sp.nsimplify(ds))}$', 'A1').note('L passes through A and is perpendicular to the third plane. Move along L until you reach the plane.')
