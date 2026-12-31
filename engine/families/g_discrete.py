import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots
from ..tex import tx, signed, lin
from ..fig import Axes
from .g_analysis import T, aim, sci, F_, fr, cf

R = sp.Rational
x, z, n, k, m, p_, s_, t_ = sp.symbols('x z n k m p s t')
al, be, ga = sp.symbols('alpha beta gamma')
dec = lambda v: str(float(v)) if sp.Rational(str(v)).q != 1 else str(v)
AG = 'given result'


def poly(cs, v='x'):
    d = len(cs) - 1
    return lin([(c, '' if d-i == 0 else v if d-i == 1 else f'{v}^{{{d-i}}}' if d-i > 9 else f'{v}^{d-i}') for i, c in enumerate(cs)])


@family('p3.polynomial_roots', 'Roots, coefficients and graphs',
        {'cubic_graphs': ['AHL2.12', 'SL5.7', 'SL5.4', 'AHL2.14'], 'power_sums': ['AHL2.12', 'AHL1.15', 'SL1.7', 'SL1.5'], 'complex_triangle': ['AHL1.14', 'AHL1.13', 'AHL2.12', 'AHL3.8']},
        (3,), '3', {'cubic_graphs': 4, 'power_sums': 5, 'complex_triangle': 5}, points='ABCMP')
def polynomial_roots(q, r, route):
    if route == 'cubic_graphs':
        a, c = r.int(-6, 3), r.int(1, 4)
        b = a + 2*c
        g = r.int(-7, 9)
        need(g not in (a, b, a + c) and 0 not in (a + c,))
        f = sp.expand((x-a)*(x-b)*(x-g))
        fac = lambda w: rf'\left(x{signed(-w)}\right)' if w else 'x'
        ft = ('x' if 0 in (a, b, g) else '') + ''.join(fac(w) for w in (a, b, g) if w)
        cs = [int(v) for v in sp.Poly(f, x).all_coeffs()]
        q.stem = aim('how the roots of a cubic function are connected with the shape of its graph') + T(r'<p>In parts (a), (b) and (c), $f(x)=(x-\alpha)(x-\beta)(x-\gamma)$, where $\alpha,\,\beta,\,\gamma\in\mathbb{R}$.</p>')
        P = q.part(T('<p>Consider $f(x)=§$. Find the $x$-coordinate of the point of inflexion on the graph of $f$.</p>', q.g('f', f, ft)), 3, sub='i').ans('value', R(a+b+g, 3), f'x={tx(R(a+b+g, 3))}')
        P.step(f'$f(x)={poly(cs)}$', 'A1', (f, sum(v*x**(3-i) for i, v in enumerate(cs)))).step(f"$f''(x)={poly([6, 2*cs[1]])}=0$", 'M1', (sp.diff(f, x, 2), 6*x + 2*cs[1])).step(f'$x={tx(R(a+b+g, 3))}$', 'A1').note('Expand the brackets, differentiate twice and solve.')
        P = q.part(T(r'<p>Show that the $x$-coordinate of the point of inflexion on the graph of $f(x)=(x-\alpha)(x-\beta)(x-\gamma)$ is $\dfrac{\alpha+\beta+\gamma}{3}$.</p>'), 3, sub='ii').proof()
        P.step(r'the coefficient of $x^2$ in the expansion is $-\left(\alpha+\beta+\gamma\right)$', 'A1').step(r"$f''(x)=6x-2\left(\alpha+\beta+\gamma\right)$", 'M1', (sp.diff((x-al)*(x-be)*(x-ga), x, 2), 6*x - 2*(al+be+ga))).step(r"$f''(x)=0$ when $x=\frac{\alpha+\beta+\gamma}{3}$, and $f''$ is linear, so its sign changes there", 'R1').step(AG, 'AG').note('Only the first two terms of the expansion matter after two differentiations.')
        M, d2 = a + c, c*c
        yM = -d2*(M-g)
        L = -d2*(x-g)
        lt = lin([(-d2, 'x'), (d2*g, '')])
        P = q.part(T('<p>For the function in part (a)(i), let $M$ be the point on the graph of $f$ whose $x$-coordinate is halfway between $x=§$ and $x=§$. Find the equation of the tangent to the graph at $M$, in the form $y=ax+b$.</p>', q.g('a', a), q.g('b', b)), 4, sub='i').ans('expr', L, lt)
        P.step(f'$x={M}$ and $f({M})={yM}$', 'A1', (f.subs(x, M), yM)).step(f"attempt to find the gradient: $f'(x)={poly([3, 2*cs[1], cs[2]])}$", 'M1', (sp.diff(f, x), 3*x**2 + 2*cs[1]*x + cs[2])).step(f"$f'({M})={-d2}$", 'A1', (sp.diff(f, x).subs(x, M), -d2)).step(f'$y={lt}$', 'A1').note('Find the point, then the gradient, then the line.', 'Grapher → Calculate → Tangent can be used to check the line.')
        P = q.part(T('<p>Show that this tangent meets the $x$-axis at a point where the graph of $f$ also meets the $x$-axis.</p>'), 1, sub='ii').proof().step(f'${lt}=0$ gives $x={g}$, and $f({g})=0$', 'A1', (L.subs(x, g), 0), (f.subs(x, g), 0)).note('Put y = 0 in the tangent and compare with the three roots.')
        w, D = sp.symbols('m d')
        P = q.part(T(r'<p>Let $m=\dfrac{\alpha+\beta}{2}$ and $d=\dfrac{\beta-\alpha}{2}$, where $\alpha\neq\beta$.</p><p>Show that $f(x)=\left((x-m)^2-d^2\right)(x-\gamma)$.</p>'), 2, sub='i').proof()
        P.step(r'$\alpha=m-d$ and $\beta=m+d$', 'M1').step(r'$\left(x-m+d\right)\left(x-m-d\right)=\left(x-m\right)^2-d^2$', 'A1', ((x-w+D)*(x-w-D), (x-w)**2 - D**2)).step(AG, 'AG').note('Write the two roots in terms of m and d and look for a difference of two squares.')
        P = q.part(T(r'<p>Hence prove that the tangent to the graph of $f$ at the point where $x=m$ always meets the $x$-axis at $x=\gamma$.</p>'), 5, sub='ii').proof()
        ff = ((x-w)**2 - D**2)*(x-ga)
        P.step(r'$f(m)=-d^2\left(m-\gamma\right)$', 'A1', (ff.subs(x, w), -D**2*(w-ga))).step(r"attempt to use the product rule: $f'(x)=2\left(x-m\right)\left(x-\gamma\right)+\left(x-m\right)^2-d^2$", 'M1', (sp.diff(ff, x), 2*(x-w)*(x-ga) + (x-w)**2 - D**2)).step(r"$f'(m)=-d^2$", 'A1').step(r'tangent: $y=-d^2\left(m-\gamma\right)-d^2\left(x-m\right)$', 'M1').step(r'$=-d^2\left(x-\gamma\right)$, which is zero only when $x=\gamma$, since $d\neq 0$', 'A1', (-D**2*(w-ga) - D**2*(x-w), -D**2*(x-ga))).step(AG, 'AG').note('Use the form in part (c)(i). Most terms vanish when x = m.')
        B, C_, E = sp.symbols('b c e')
        P = q.part(T(r'<p>Now let $g(x)=x^3+bx^2+cx+e$, where $b,\,c,\,e\in\mathbb{R}$. Show that $g\left(x-\dfrac{b}{3}\right)-g\left(-\dfrac{b}{3}\right)=x^3+\left(c-\dfrac{b^2}{3}\right)x$.</p>'), 4, sub='i').proof()
        G = lambda v: v**3 + B*v**2 + C_*v + E
        P.step(r'$\left(x-\frac{b}{3}\right)^3=x^3-bx^2+\frac{b^2}{3}x-\frac{b^3}{27}$', 'M1A1', ((x-B/3)**3, x**3 - B*x**2 + B**2/3*x - B**3/27)).step(r'$b\left(x-\frac{b}{3}\right)^2=bx^2-\frac{2b^2}{3}x+\frac{b^3}{9}$', 'A1', (B*(x-B/3)**2, B*x**2 - 2*B**2/3*x + B**3/9)).step(r'the terms in $x^2$ cancel, the constant terms are removed by subtracting $g\left(-\frac{b}{3}\right)$, and the coefficient of $x$ is $\frac{b^2}{3}-\frac{2b^2}{3}+c$', 'A1', (sp.expand(G(x-B/3) - G(-B/3)), x**3 + (C_-B**2/3)*x)).step(AG, 'AG').note('Expand one term at a time and collect powers of x.')
        P = q.part(T('<p>Show that $h(x)=x^3+kx$, where $k\\in\\mathbb{R}$, is an odd function, and hence explain what symmetry the graph of every function $g$ of this form has.</p>'), 4, sub='ii').proof()
        P.step(r'$h(-x)=-x^3-kx$', 'M1', ((-x)**3 + k*(-x), -x**3 - k*x)).step('$=-h(x)$, so $h$ is odd', 'A1').step('the graph of $h$ has rotational symmetry of $180^\\circ$ about the origin', 'A1').step('the graph of $g$ is a translation of the graph of $h$, so it has the same symmetry about its point of inflexion', 'R1').note('An odd function has rotational symmetry about the origin. Part (d)(i) describes a translation.')
        u, dd = r.int(-6, 8, avoid=(0,)), r.int(1, 7)
        need(u*u != dd*dd)
        e0 = -u*(u*u - dd*dd)
        P = q.part(T('<p>The roots of $x^3+bx^2+cx+e=0$ are in arithmetic sequence. Show that $-\\dfrac{b}{3}$ is a root.</p>'), 2, sub='i').proof().step('the roots are $u-d$, $u$ and $u+d$, with sum $3u$', 'M1').step(r'$3u=-b$, so $u=-\frac{b}{3}$', 'A1').step(AG, 'AG').note('Name the middle root and write the others on either side of it.')
        P = q.part(T('<p>The equation $x^3§x^2+cx§=0$ has three roots in arithmetic sequence. Find the three roots.</p>', q.g('b0', -3*u, signed(-3*u)), q.g('e0', e0, signed(e0))), 4, sub='ii').ans('set', [u-dd, u, u+dd], rf'{u-dd},\,{u},\,{u+dd}')
        P.step(f'the middle root is ${u}$', 'A1').step(f'attempt to use the product of the roots: ${u}\\left({u*u}-d^2\\right)={-e0}$' if u != 1 else f'attempt to use the product of the roots: $1-d^2={-e0}$', 'M1', (u*(u*u-dd*dd), -e0)).step(f'$d^2={dd*dd}$', 'A1').step(rf'the roots are ${u-dd},\,{u},\,{u+dd}$', 'A1').note('The coefficient of x² gives the middle root. The constant term gives minus the product of the roots.')
    elif route == 'power_sums':
        s, p = r.int(-6, 7, avoid=(0,)), r.int(-6, 7, avoid=(0,))
        need(s*s != 4*p and abs(s) + abs(p) > 3)
        seq = [2, s]
        while len(seq) < 8:
            seq.append(s*seq[-1] - p*seq[-2])
        N = r.choice([4, 5, 6])
        eq = f'{poly([1, -s, p])}=0'
        q.stem = aim('sums of powers of the roots of a polynomial equation') + T(r'<p>Let $\alpha$ and $\beta$ be the roots of the equation $x^2-sx+p=0$, where $s,\,p\in\mathbb{Z}$ and $p\neq 0$. The roots may be real or complex. For $n\in\mathbb{N}$, let $S_n=\alpha^n+\beta^n$, so that $S_0=2$.</p>')
        P = q.part(T('<p>Consider the equation $§=0$. Write down the value of $S_1$ and find the value of $S_2$.</p>', q.g('f', x**2 - s*x + p, poly([1, -s, p]))), 3, sub='i').ans('value', sp.Integer(s), names=('S₁',)).ans('value', sp.Integer(seq[2]), names=('S₂',))
        P.step(f'$S_1={s}$', 'A1').step(r'$S_2=\left(\alpha+\beta\right)^2-2\alpha\beta$', 'M1', (al**2 + be**2, (al+be)**2 - 2*al*be)).step(f'$S_2={seq[2]}$', 'A1').note('Use the sum and the product of the roots. You do not need the roots themselves.')
        P = q.part(T(r'<p>Consider again the general equation $x^2-sx+p=0$. Explain why $\alpha^{n+2}=s\,\alpha^{n+1}-p\,\alpha^n$, and hence show that $S_{n+2}=s\,S_{n+1}-p\,S_n$.</p>'), 3, sub='ii').proof()
        P.step(r'$\alpha$ is a root, so $\alpha^2=s\alpha-p$', 'M1').step(r'multiplying by $\alpha^n$ gives $\alpha^{n+2}=s\,\alpha^{n+1}-p\,\alpha^n$', 'A1').step(r'the same is true for $\beta$, and adding the two equations gives the result', 'A1').step(AG, 'AG').note('A root satisfies its equation. Multiply the whole equation by a power of the root.')
        P = q.part(T('<p>Hence find the value of $S_{§}$ for the equation in part (a)(i).</p>', q.g('N', N)), 3, sub='iii').ans('value', sp.Integer(seq[N]))
        br = lambda v: rf'\left({v}\right)' if v < 0 else str(v)
        rec = lambda j: f'{"" if s == 1 else "-" if s == -1 else str(s) + chr(92) + "times "}{br(seq[j-1])}{"-" if p > 0 else "+"}{"" if abs(p) == 1 else str(abs(p)) + chr(92) + "times "}{br(seq[j-2])}'
        P.step(f'$S_3={rec(3)}={seq[3]}$', 'M1A1', (s*seq[2] - p*seq[1], seq[3]))
        P.step((', '.join(f'$S_{j}={seq[j]}$' for j in range(4, N)) + ' and ' if N > 4 else '') + f'$S_{N}={seq[N]}$', 'A1').note('Use the rule again and again. Be careful with negative terms.', 'Sequences can be used with a two-term recurrence.')
        P = q.part(T(r'<p>Prove by mathematical induction that $S_n$ and $S_{n+1}$ are both integers for all $n\in\mathbb{N}$.</p>'), 5).proof()
        P.step('for $n=0$: $S_0=2$ and $S_1=s$ are integers, so the statement is true for $n=0$', 'A1').step(r'assumes that $S_k$ and $S_{k+1}$ are integers for some $k\in\mathbb{N}$', 'M1').step(r'$S_{k+2}=s\,S_{k+1}-p\,S_k$', 'M1').step('$s$ and $p$ are integers, so $S_{k+2}$ is an integer, and the statement is true for $n=k+1$', 'A1').step(r'true for $n=0$, and true for $n=k$ implies true for $n=k+1$, so true for all $n\in\mathbb{N}$', 'R1').note('The rule uses two earlier terms, so the assumption must contain two terms.')
        t, w = r.choice([(t, -1) for t in range(1, 9)] + [(t, 1) for t in range(3, 10)])
        D = t*t - 4*w
        sq = sp.sqrt(D)
        A1, A2 = (t + sq)/2, (t - sq)/2
        out, inn = sp.sqrt(D).as_coeff_Mul()
        rtx = lambda sg: tx(sp.expand((t + sg*sq)/2)) if t % 2 == 0 else fr(f'{t}{"+" if sg > 0 else "-"}{"" if out == 1 else out}{tx(inn)}', 2)
        P = q.part(T('<p>Consider the equation $§=0$. Find the exact values of its two roots.</p>', q.g('f2', x**2 - t*x + w, poly([1, -t, w]))), 2, sub='i').ans('set', [A1, A2], f'{rtx(1)},\\,{rtx(-1)}')
        P.step(rf'$x=\frac{{{t}\pm\sqrt{{{D}}}}}{{2}}$', 'M1').step(f'${rtx(1)},\\,{rtx(-1)}$', 'A1').note('Use the quadratic formula and simplify the square root.')
        ks = r.choice([4, 5, 6, 7, 8])
        ab2 = abs(F_(A2))
        nn = -ks*mp.log(10)/mp.log(ab2)
        K = int(mp.ceil(nn))
        need(.05 < nn - mp.floor(nn) < .95)
        P = q.part(T(r'<p>Let $\alpha$ be the larger of these two roots. Explain why the distance between $\alpha^n$ and the nearest integer tends to $0$ as $n$ increases.</p>'), 3, sub='ii').proof()
        P.step(r'$\alpha^n=S_n-\beta^n$, where $S_n$ is an integer by part (b)', 'R1').step(rf'$\beta={dots(F_(A2))}$, so $|\beta|<1$', 'A1').step(r'$\beta^n\to 0$ as $n\to\infty$, so $\alpha^n$ approaches the integers $S_n$', 'R1').note('Compare the nth power with the nth sum. What is the difference between them?')
        P = q.part(T(r'<p>Find the least value of $n$ for which the distance between $\alpha^n$ and the integer $S_n$ is less than $10^{§}$.</p>', q.g('ks', -ks)), 3, sub='iii').ans('value', sp.Integer(K), f'n={K}')
        P.step(rf'$\left({dots(ab2)}\right)^n<10^{{-{ks}}}$', 'M1').step(f'$n>{dots(nn)}$', 'A1', (ab2**nn, mp.mpf(10)**-ks)).step(f'$n={K}$', 'A1').note('The distance is the size of the smaller root to the power n. Solve the inequality with logarithms and round up.')
        rs = r.sample(range(-4, 7), 3) if r.choice([0, 1]) else None
        if rs:
            u = sum(rs)
            v = rs[0]*rs[1] + rs[0]*rs[2] + rs[1]*rs[2]
            wv = rs[0]*rs[1]*rs[2]
        else:
            u, v, wv = r.int(-4, 5), r.int(-6, 7), r.int(-6, 7)
        need(u != 0 and v != 0 and wv != 0)
        U2 = u*u - 2*v
        U3 = u*U2 - v*u + 3*wv
        U4 = u*U3 - v*U2 + wv*u
        P = q.part(T(r'<p>Let $\alpha,\,\beta$ and $\gamma$ now be the roots of $x^3-ux^2+vx-w=0$, where $u,\,v,\,w\in\mathbb{R}$. For $n\in\mathbb{N}$, let $T_n=\alpha^n+\beta^n+\gamma^n$.</p><p>Show that $T_2=u^2-2v$.</p>'), 3, sub='i').proof()
        P.step(r'$u=\alpha+\beta+\gamma$ and $v=\alpha\beta+\beta\gamma+\gamma\alpha$', 'A1').step(r'$\left(\alpha+\beta+\gamma\right)^2=\alpha^2+\beta^2+\gamma^2+2\left(\alpha\beta+\beta\gamma+\gamma\alpha\right)$', 'M1A1', ((al+be+ga)**2, al**2+be**2+ga**2+2*(al*be+be*ga+ga*al))).step(AG, 'AG').note('Square the sum of the roots and compare it with the sum you want.')
        P = q.part(T(r'<p>Write down a rule for $T_{n+3}$ in terms of $T_{n+2}$, $T_{n+1}$ and $T_n$.</p>'), 2, sub='ii').proof().step(r'$T_{n+3}=u\,T_{n+2}-v\,T_{n+1}+w\,T_n$', 'A1A1').step('<i>Award <b>A1</b> for the correct terms and <b>A1</b> for the correct signs.</i>').note('Follow part (a)(ii), using x³ = ux² − vx + w.')
        P = q.part(T('<p>Given that $T_1=§$, $T_2=§$ and $T_3=§$, find the value of $\\alpha\\beta\\gamma$ and the value of $T_4$.</p>', q.g('U1', u), q.g('U2', U2), q.g('U3', U3)), 5, sub='iii').ans('value', sp.Integer(wv), names=('αβγ',)).ans('value', sp.Integer(U4), names=('T₄',))
        P.step(rf'$v=\frac{{{br(u)}^2-{br(U2)}}}{{2}}={v}$', 'A1', (R(u*u-U2, 2), v)).step(rf'uses $T_0=3$: ${U3}={br(u)}\times{br(U2)}-{br(v)}\times{br(u)}+3w$', 'M1', (u*U2 - v*u + 3*wv, U3)).step(rf'$\alpha\beta\gamma=w={wv}$', 'A1').step(rf'$T_4={br(u)}\times{br(U3)}-{br(v)}\times{br(U2)}+{br(wv)}\times{br(u)}$', 'M1', (u*U3 - v*U2 + wv*u, U4)).step(f'$T_4={U4}$', 'A1').note('Find v from part (d)(i). Then use your rule with n = 0 and with n = 1.')
    else:
        I = sp.I
        def cz(re_, im_):
            it = r'\mathrm{i}' if abs(im_) == 1 else tx(abs(im_)) + r'\mathrm{i}'
            if im_ == 0:
                return tx(re_)
            return (tx(re_) if re_ != 0 else '') + ('-' if sp.sympify(im_).is_negative else '+' if re_ != 0 else '') + it
        q.stem = aim('polynomial equations whose roots form an equilateral triangle in the complex plane') + T(r'<p>Let $\omega=\cos\dfrac{2\pi}{3}+\mathrm{i}\sin\dfrac{2\pi}{3}$.</p>')
        P = q.part(T(r'<p>Show that $\omega^3=1$, and hence that $1+\omega+\omega^2=0$.</p>'), 3, sub='i').proof()
        P.step(r'by De Moivre’s theorem, $\omega^3=\cos 2\pi+\mathrm{i}\sin 2\pi=1$', 'A1').step(r'$\omega^3-1=\left(\omega-1\right)\left(\omega^2+\omega+1\right)=0$', 'M1', ((x-1)*(x**2+x+1), x**3-1)).step(r'$\omega\neq 1$, so $1+\omega+\omega^2=0$', 'R1').step(AG, 'AG').note('Factorize the difference of two cubes. Give a reason for dividing by a factor.')
        P = q.part(T(r'<p>Write down $\omega^2$ in the form $a+b\mathrm{i}$, where $a,\,b\in\mathbb{R}$.</p>'), 1, sub='ii').ans('value', -R(1, 2) - sp.sqrt(3)/2*I, r'-\frac{1}{2}-\frac{\sqrt{3}}{2}\mathrm{i}').step(r'$\omega^2=-\frac{1}{2}-\frac{\sqrt{3}}{2}\mathrm{i}$', 'A1').note('Its argument is 4π/3. It is also the conjugate of ω.')
        a, b, rr = r.int(-5, 6), r.int(-5, 6, avoid=(0,)), r.int(2, 6)
        rr2 = R(rr, 2)
        c = a + b*I
        zs = [c + rr, c - rr2 + rr2*sp.sqrt(3)*I, c - rr2 - rr2*sp.sqrt(3)*I]
        rad = rf'{cf(rr2) if rr2.q == 1 else tx(rr2)}\sqrt{{3}}'
        def rt3(sg):
            re_ = tx(a - rr2)
            return (re_ if a != rr2 else '') + rf'+\left({b}{"+" if sg > 0 else "-"}{rad}\right)\mathrm{{i}}'
        zt = [cz(a+rr, b), rt3(1).lstrip('+') if a == rr2 else rt3(1), rt3(-1).lstrip('+') if a == rr2 else rt3(-1)]
        P = q.part(T(r'<p>Find the three roots of the equation $\left(z-(§)\right)^3=§$. Give your answers in the form $a+b\mathrm{i}$.</p>', q.g('c', c, cz(a, b)), q.g('K', rr**3)), 4, sub='i').ans('set', zs, r',\;'.join(zt))
        P.step(rf'$z-\left({cz(a, b)}\right)={rr},\;{rr}\omega,\;{rr}\omega^2$', 'M1A1').step(rf'$z={zt[0]},\;{zt[1]},\;{zt[2]}$', 'A2').step('<i>Award <b>A1</b> for two correct roots.</i>').note('The cube roots of a real number are one real number times 1, ω and ω². Then add the constant.')
        P = q.part(T('<p>Explain why the points that represent these three roots are the vertices of an equilateral triangle.</p>'), 2, sub='ii').proof().step(rf'the points are all at distance ${rr}$ from the point that represents ${cz(a, b)}$', 'R1').step(r'the angles between neighbouring points, measured at this centre, are all $\frac{2\pi}{3}$', 'R1').note('Describe where the roots are, starting from the centre: equal distances and equal angles.')
        area = R(3, 4)*rr*rr*sp.sqrt(3)
        P = q.part(T('<p>Find the exact area of this triangle.</p>'), 3, sub='iii').ans('value', area)
        P.step(rf'area $=3\times\frac{{1}}{{2}}\times {rr}^2\times\sin\frac{{2\pi}}{{3}}$', 'M1A1', (R(3, 2)*rr**2*sp.sqrt(3)/2, area)).step(f'$={tx(area)}$', 'A1').note('Join the centre to the vertices. This makes three equal triangles with a known angle.')
        c_, K_, pv, qv, rv = sp.symbols('c K p q r')
        P = q.part(T(r'<p>The equation $(z-c)^3=k$, where $c,\,k\in\mathbb{C}$, is written in the form $z^3+pz^2+qz+r=0$. Show that $p^2=3q$.</p>'), 3).proof()
        P.step(r'$z^3-3cz^2+3c^2z-c^3-k=0$', 'M1', ((z-c_)**3 - K_, z**3 - 3*c_*z**2 + 3*c_**2*z - c_**3 - K_)).step('$p=-3c$ and $q=3c^2$', 'A1').step('$p^2=9c^2=3q$', 'A1', ((3*c_)**2, 3*(3*c_**2))).step(AG, 'AG').note('Expand and compare the coefficients.')
        P = q.part(T(r'<p>Now suppose that $p^2=3q$. Show that $z^3+pz^2+qz+r=0$ can be written as $\left(z+\dfrac{p}{3}\right)^3=\dfrac{p^3}{27}-r$.</p>'), 3, sub='i').proof()
        P.step(r'$\left(z+\frac{p}{3}\right)^3=z^3+pz^2+\frac{p^2}{3}z+\frac{p^3}{27}$', 'M1A1', ((z+pv/3)**3, z**3 + pv*z**2 + pv**2/3*z + pv**3/27)).step(r'$\frac{p^2}{3}=q$, so $z^3+pz^2+qz=\left(z+\frac{p}{3}\right)^3-\frac{p^3}{27}$', 'A1').step(AG, 'AG').note('Start from the cube, expand it, and use the condition to recognize q.')
        P = q.part(T('<p>Hence state what the condition $p^2=3q$ tells you about the three roots in the complex plane, and explain what happens when $r=\\dfrac{p^3}{27}$.</p>'), 2, sub='ii').proof().step('the roots are the vertices of an equilateral triangle', 'A1').step(r'when $r=\frac{p^3}{27}$, the right-hand side is zero, so the three roots are equal and there is no triangle', 'R1').note('Compare the form with part (b). A cube that equals zero has only one root.')
        a1, b1, a2, b2 = [r.int(-5, 6) for _ in range(4)]
        p1, q1 = a1 + b1*I, a2 + b2*I
        dx, dy_ = a2-a1, b2-b1
        need((dx or dy_) and dx != 0 and dy_ != 0 and (a1 or b1) and (a2 or b2) and b1 and b2 and b1 + b2 != 0)
        P = q.part(T(r'<p>The points $A,\,B$ and $C$ represent the complex numbers $\alpha,\,\beta$ and $\gamma$, and triangle $ABC$ is equilateral. Explain why $\gamma-\alpha=(\beta-\alpha)\left(\cos\dfrac{\pi}{3}\pm\mathrm{i}\sin\dfrac{\pi}{3}\right)$.</p>'), 2, sub='i').proof().step('$AC$ and $AB$ have the same length', 'R1').step(r'$[AC]$ is the image of $[AB]$ after a rotation of $\frac{\pi}{3}$ about $A$, in one direction or the other', 'R1').note('Multiplying by a complex number with modulus 1 is a rotation. The sign gives the direction.')
        g1 = sp.expand(p1 + (q1-p1)*(R(1, 2) + sp.sqrt(3)/2*I))
        g2 = sp.expand(p1 + (q1-p1)*(R(1, 2) - sp.sqrt(3)/2*I))
        def gen(sg):
            re0, im0 = R(a1+a2, 2), R(b1+b2, 2)
            half = lambda v: '' if abs(v) == 2 else tx(R(abs(v), 2))
            def term(v):
                return rf'{half(v)}\sqrt{{3}}' if v % 2 == 0 else rf'\frac{{{"" if abs(v) == 1 else abs(v)}\sqrt{{3}}}}{{2}}'
            sr, si = -sg*dy_, sg*dx
            A_ = (tx(re0) if re0 != 0 else '') + ('-' if sr < 0 else '+' if re0 != 0 else '') + term(sr)
            B_ = (tx(im0) if im0 != 0 else '') + ('-' if si < 0 else '+' if im0 != 0 else '') + term(si)
            return rf'{A_}+\left({B_}\right)\mathrm{{i}}'
        P = q.part(T(r'<p>Given that $\alpha=§$ and $\beta=§$, find the two possible values of $\gamma$, giving your answers in exact form.</p>', q.g('A', p1, cz(a1, b1)), q.g('B', q1, cz(a2, b2))), 4, sub='ii').ans('set', [g1, g2], gen(1) + r',\;' + gen(-1))
        P.step(rf'$\beta-\alpha={cz(dx, dy_)}$', 'A1').step(rf'$\gamma={cz(a1, b1)}+\left({cz(dx, dy_)}\right)\left(\frac{{1}}{{2}}\pm\frac{{\sqrt{{3}}}}{{2}}\mathrm{{i}}\right)$', 'M1').step(rf'$\gamma={gen(1)},\;{gen(-1)}$', 'A1A1').note('Multiply out for each sign and collect the real and imaginary parts.')
        P = q.part(T(r'<p>Use part (c) and the sums and products of roots to show that $\alpha^2+\beta^2+\gamma^2=\alpha\beta+\beta\gamma+\gamma\alpha$ for every equilateral triangle $ABC$. You may assume that $\alpha,\,\beta$ and $\gamma$ are then the roots of an equation of the form $(z-c)^3=k$.</p>'), 3).proof()
        P.step(r'$p=-\left(\alpha+\beta+\gamma\right)$ and $q=\alpha\beta+\beta\gamma+\gamma\alpha$', 'A1').step(r'$\left(\alpha+\beta+\gamma\right)^2=3\left(\alpha\beta+\beta\gamma+\gamma\alpha\right)$', 'M1').step(r'$\left(\alpha+\beta+\gamma\right)^2=\alpha^2+\beta^2+\gamma^2+2\left(\alpha\beta+\beta\gamma+\gamma\alpha\right)$, and subtracting gives the result', 'A1', ((al+be+ga)**2, al**2+be**2+ga**2+2*(al*be+be*ga+ga*al))).step(AG, 'AG').note('Write the condition on p and q in terms of the roots, then expand the square.')


@family('p3.sum_patterns', 'Patterns in sums',
        {'polygonal_numbers': ['SL1.2', 'SL1.6', 'SL2.7', 'AHL1.15'], 'differences': ['SL1.6', 'SL1.2', 'AHL1.11', 'SL1.8'], 'binomial_sums': ['SL1.9', 'SL5.6', 'SL5.10', 'SL4.8']},
        (3,), '3', {'polygonal_numbers': 4, 'differences': 4, 'binomial_sums': 5}, points='')
def sum_patterns(q, r, route):
    if route == 'polygonal_numbers':
        P_ = lambda kk, nn: nn*((kk-2)*nn - (kk-4))/sp.Integer(2)
        q.stem = (aim('numbers that come from patterns of dots in the shape of polygons')
                  + T('<p>Let $k\\in\\mathbb{Z}$, $k\\geq 3$. An arithmetic sequence has first term $1$ and common difference $k-2$. The sum of its first $n$ terms, where $n\\in\\mathbb{Z}^+$, is called the $n$th <b>$k$-gonal number</b> and is written $P_k(n)$.</p><p>For example, $P_3(n)=1+2+3+\\ldots+n$ gives the triangular numbers $1,\\,3,\\,6,\\,10,\\,\\ldots$ and $P_4(n)$ gives the square numbers.</p>'))
        k0, n0 = r.int(5, 12), r.int(6, 30)
        v = P_(k0, n0)
        P = q.part(T('<p>Find the value of $P_{§}(§)$.</p>', q.g('k0', k0), q.g('n0', n0)), 2, sub='i').ans('value', v)
        P.step(rf'$\frac{{{n0}}}{{2}}\left(2+{n0-1}\times {k0-2}\right)$', 'M1', (R(n0, 2)*(2 + (n0-1)*(k0-2)), v)).step(f'$={v}$', 'A1').note('This is the sum of an arithmetic sequence with first term 1.')
        P = q.part(T(r'<p>Show that $P_k(n)=\dfrac{n}{2}\left((k-2)n-(k-4)\right)$.</p>'), 2, sub='ii').proof()
        P.step(r'$P_k(n)=\frac{n}{2}\left(2+\left(n-1\right)\left(k-2\right)\right)$', 'M1').step(r'$2-\left(k-2\right)=-\left(k-4\right)$, so the bracket is $\left(k-2\right)n-\left(k-4\right)$', 'A1', (2 + (n-1)*(k-2), (k-2)*n - (k-4))).step(AG, 'AG').note('Use the formula for an arithmetic series and collect the terms in n.')
        k1, n1 = r.int(5, 14), r.int(11, 60)
        need(k1 != k0)
        V = P_(k1, n1)
        other = R(k1-4, k1-2) - n1
        P = q.part(T('<p>Given that $P_{§}(n)=§$, find the value of $n$.</p>', q.g('k1', k1), q.g('V', V)), 3, sub='iii').ans('value', sp.Integer(n1), f'n={n1}')
        P.step(rf'$\frac{{n}}{{2}}\left({k1-2}n-{cf(k1-4) if k1 > 5 else 1}\right)={V}$', 'M1', (P_(k1, n1), V)).step(f'the solutions of this equation are ${n1}$ and ${dots(F_(other))}$', 'A1').step(f'$n={n1}$', 'A1').note('Solve the quadratic equation and keep only the positive integer.', 'Equations → polynomial of degree 2.')
        P = q.part(T('<p>Show that $P_k(n)=(k-2)P_3(n-1)+n$ for $n\\geq 2$.</p>'), 3, sub='i').proof()
        P.step(r'$P_3(n-1)=\frac{\left(n-1\right)n}{2}$', 'A1').step(r'$\left(k-2\right)\frac{n\left(n-1\right)}{2}+n=\frac{n}{2}\left(\left(k-2\right)\left(n-1\right)+2\right)$', 'M1', ((k-2)*n*(n-1)/2 + n, n/2*((k-2)*(n-1) + 2))).step(r'$=\frac{n}{2}\left(\left(k-2\right)n-\left(k-4\right)\right)$', 'A1', (n/2*((k-2)*(n-1) + 2), n/2*((k-2)*n - (k-4)))).step(AG, 'AG').note('Work from the right-hand side and take out the common factor n/2.')
        P = q.part(T('<p>Show that every hexagonal number, $P_6(n)$, is also a triangular number.</p>'), 3, sub='ii').proof()
        P.step(r'$P_6(n)=n\left(2n-1\right)$', 'A1', (P_(6, n), n*(2*n-1))).step(r'$=\frac{\left(2n-1\right)\left(2n\right)}{2}$', 'M1', (n*(2*n-1), (2*n-1)*2*n/2)).step('$=P_3(2n-1)$', 'A1').note('Try to write the number as half the product of two consecutive integers.')
        a = r.int(1, 7)
        D, X = a*(a+1)//2, 2*a+1
        Dt = '' if D == 1 else str(D)
        what = 'square numbers' if D == 1 else rf'${S(D)}$ times a square number'
        P = q.part(T('<p>Some triangular numbers satisfy $P_3(n)=§$, where $m,\\,n\\in\\mathbb{Z}^+$.</p><p>Show that this equation can be written as $x^2-§y^2=1$, where $x=2n+1$ and $y=2m$.</p>', q.g('Dm', D*m**2, f'{Dt}m^2'), q.g('D2', 2*D)), 3, sub='i').proof()
        P.step(rf'$\frac{{n\left(n+1\right)}}{{2}}={Dt}m^2$, so $4n^2+4n={8*D}m^2$', 'M1').step(rf'$\left(2n+1\right)^2-1={8*D}m^2$', 'A1', ((2*n+1)**2 - 1, 4*n**2 + 4*n)).step(rf'${8*D}m^2={2*D}\left(2m\right)^2$, so $x^2-1={2*D}y^2$', 'A1', (8*D*m**2, 2*D*(2*m)**2)).step(AG, 'AG').note('Multiply so that you can complete the square in n.')
        y = sp.Symbol('y')
        P = q.part(T('<p>Show that, if $(x,\\,y)$ is a solution of the equation in part (c)(i), then $(§,\\,§)$ is also a solution.</p>', q.g('nx', X*x + 4*D*y, f'{X}x+{4*D}y'), q.g('ny', 2*x + X*y, f'2x+{X}y')), 4, sub='ii').proof()
        P.step(rf'$\left({X}x+{4*D}y\right)^2-{2*D}\left(2x+{X}y\right)^2$', 'M1').step(rf'$={X*X}x^2+{8*D*X}xy+{16*D*D}y^2-{2*D}\left(4x^2+{4*X}xy+{X*X}y^2\right)$', 'A1', ((X*x + 4*D*y)**2 - 2*D*(2*x + X*y)**2, X*X*x**2 + 8*D*X*x*y + 16*D*D*y**2 - 2*D*(4*x**2 + 4*X*x*y + X*X*y**2))).step(f'$=x^2-{2*D}y^2$', 'A1', ((X*x + 4*D*y)**2 - 2*D*(2*x + X*y)**2, x**2 - 2*D*y**2)).step('$=1$, because $(x,\\,y)$ is a solution', 'R1').step(AG, 'AG').note('Substitute the new pair and expand. The terms in xy should cancel.')
        pts = [(X, 2)]
        for _ in range(2):
            u, w = pts[-1]
            pts.append((X*u + 4*D*w, 2*u + X*w))
        tri = [(u-1)//2 for u, _ in pts]
        N2, N3 = [t*(t+1)//2 for t in tri[1:]]
        P = q.part(T('<p>Verify that $x=§$, $y=2$ is a solution, and hence find the next two triangular numbers after $§$ that this method gives.</p>', q.g('X', X), q.g('D', D)), 5, sub='iii').ans('value', sp.Integer(N2), names=('next number',)).ans('value', sp.Integer(N3), names=('number after that',))
        P.step(rf'${X}^2-{2*D}\times 2^2=1$', 'A1', (X*X - 8*D, 1)).step(f'attempt to use part (c)(ii): $x={pts[1][0]}$ and $y={pts[1][1]}$, then $x={pts[2][0]}$ and $y={pts[2][1]}$', 'M1A1').step(rf'$\frac{{{tri[1]}\times {tri[1]+1}}}{{2}}={N2}$', 'A1', (R(tri[1]*(tri[1]+1), 2), N2)).step(rf'$\frac{{{tri[2]}\times {tri[2]+1}}}{{2}}={N3}$', 'A1', (R(tri[2]*(tri[2]+1), 2), N3)).note('Each new solution gives n = (x − 1)/2. Then find the triangular number for this n.')
        P = q.part(T('<p>Explain why there are infinitely many triangular numbers of the form $§$, where $m\\in\\mathbb{Z}^+$.</p>', q.g('Dm', D*m**2, f'{Dt}m^2')), 3, sub='iv').proof().step('part (c)(ii) can be used again and again', 'R1').step('each new value of $x$ is larger than the one before, so the numbers are all different', 'R1').step('$x$ stays odd and $y$ stays even, so $m$ and $n$ are always integers', 'R1').note('Say that the process never stops, never repeats, and always gives whole numbers.')
    elif route == 'differences':
        a, b, c = r.int(2, 9), r.int(-9, 9, avoid=(0,)), r.int(1, 9)
        q.stem = aim('how differences can be used to find sums') + T('<p>For a function $F$, let $\\Delta F(n)=F(n+1)-F(n)$, where $n\\in\\mathbb{Z}^+$. This is called the <b>difference</b> of $F$.</p>')
        ft = poly([a, b, c], 'n')
        res = 2*a*n + a + b
        P = q.part(T('<p>Find $\\Delta F(n)$ when $F(n)=§$. Give your answer in its simplest form.</p>', q.g('F', a*n**2 + b*n + c, ft)), 2, sub='i').ans('expr', res, lin([(2*a, 'n'), (a+b, '')]))
        P.step(rf'${a}\left(n+1\right)^2{signed(b) if abs(b) != 1 else "+" if b > 0 else "-"}\left(n+1\right)+{c}-\left({ft}\right)$', 'M1', (a*(n+1)**2 + b*(n+1) + c - (a*n**2 + b*n + c), res)).step(f'$={lin([(2*a, "n"), (a+b, "")])}$', 'A1').note('Replace every n by n + 1, then subtract the original function.')
        P = q.part(T(r'<p>Show that $\displaystyle\sum_{r=1}^{n}\Delta F(r)=F(n+1)-F(1)$ for any function $F$.</p>'), 2, sub='ii').proof()
        P.step(r'$\left(F(2)-F(1)\right)+\left(F(3)-F(2)\right)+\ldots+\left(F(n+1)-F(n)\right)$', 'M1').step('every term except $F(n+1)$ and $-F(1)$ cancels', 'A1').step(AG, 'AG').note('Write out the first two brackets and the last one. Then cancel.')
        P = q.part(T(r'<p>By using $F(n)=n^2$, show that $\displaystyle\sum_{r=1}^{n}r=\dfrac{n(n+1)}{2}$.</p>'), 3, sub='i').proof()
        P.step(r'$\Delta F(n)=2n+1$', 'A1', ((n+1)**2 - n**2, 2*n+1)).step(r'$2\sum_{r=1}^{n}r+n=\left(n+1\right)^2-1$', 'M1').step(r'$2\sum_{r=1}^{n}r=n^2+n$', 'A1', ((n+1)**2 - 1 - n, n**2 + n)).step(AG, 'AG').note('Add the difference from 1 to n in two ways. Remember that the constant 1 is added n times.')
        P = q.part(T(r'<p>By using $F(n)=n^3$, show that $\displaystyle\sum_{r=1}^{n}r^2=\dfrac{n(n+1)(2n+1)}{6}$.</p>'), 5, sub='ii').proof()
        P.step(r'$\Delta F(n)=3n^2+3n+1$', 'A1', ((n+1)**3 - n**3, 3*n**2 + 3*n + 1)).step(r'$3\sum_{r=1}^{n}r^2+3\sum_{r=1}^{n}r+n=\left(n+1\right)^3-1$', 'M1').step(r'$3\sum_{r=1}^{n}r^2=\left(n+1\right)^3-\left(n+1\right)-\frac{3n\left(n+1\right)}{2}$', 'A1').step(r'$=\left(n+1\right)\left(\left(n+1\right)^2-1-\frac{3n}{2}\right)$', 'M1', ((n+1)**3 - (n+1) - 3*n*(n+1)/2, (n+1)*((n+1)**2 - 1 - 3*n/2))).step(r'$=\frac{n\left(n+1\right)\left(2n+1\right)}{2}$', 'A1', ((n+1)*((n+1)**2 - 1 - 3*n/2), n*(n+1)*(2*n+1)/2)).step(AG, 'AG').note('Use the same method and the result of part (b)(i). Take out the factor n + 1 early.')
        P = q.part(T(r'<p>Let $F(n)=n(n-1)(n-2)$. Show that $\Delta F(n)=3n(n-1)$.</p>'), 2, sub='i').proof()
        P.step(r'$\left(n+1\right)n\left(n-1\right)-n\left(n-1\right)\left(n-2\right)$', 'M1').step(r'$=n\left(n-1\right)\left(\left(n+1\right)-\left(n-2\right)\right)$', 'A1', ((n+1)*n*(n-1) - n*(n-1)*(n-2), 3*n*(n-1))).step(AG, 'AG').note('Two factors are common to both products. Take them out before you expand.')
        P = q.part(T(r'<p>Hence write down $\displaystyle\sum_{r=1}^{n}r(r-1)$ in terms of $n$, and suggest an expression for $\displaystyle\sum_{r=1}^{n}r(r-1)(r-2)$.</p>'), 3, sub='ii').ans('expr', (n+1)*n*(n-1)/3, r'\frac{(n+1)n(n-1)}{3}', names=('first sum',)).ans('expr', (n+1)*n*(n-1)*(n-2)/4, r'\frac{(n+1)n(n-1)(n-2)}{4}', names=('second sum',))
        P.step(r'$\frac{F(n+1)-F(1)}{3}$, where $F(1)=0$', 'M1').step(r'$\sum_{r=1}^{n}r(r-1)=\frac{(n+1)n(n-1)}{3}$', 'A1').step(r'$\sum_{r=1}^{n}r(r-1)(r-2)=\frac{(n+1)n(n-1)(n-2)}{4}$', 'A1').note('Divide by the constant 3. Then look at how the number of factors and the denominator change.')
        d = r.int(1, 9)
        P = q.part(T(r'<p>Find the value of the constant $A$ for which $\dfrac{1}{(n+§)(n+§)}=A\left(\dfrac{1}{n+§}-\dfrac{1}{n+§}\right)$.</p>'.replace('§)(n+§', '§)(n+§'), *[q.g(*w) for w in ((('d', d), ('e', d+2), ('d', d), ('e', d+2)))]), 2, sub='i').ans('value', R(1, 2), r'A=\frac{1}{2}')
        P.step(rf'$\frac{{1}}{{n+{d}}}-\frac{{1}}{{n+{d+2}}}=\frac{{2}}{{\left(n+{d}\right)\left(n+{d+2}\right)}}$', 'M1', (1/(n+d) - 1/(n+d+2), 2/((n+d)*(n+d+2)))).step(r'$A=\frac{1}{2}$', 'A1').note('Combine the two fractions and compare the numerators.')
        tot = R(1, 2)*(R(1, d+1) + R(1, d+2))
        P = q.part(T(r'<p>Hence find the exact value of $\displaystyle\lim_{n\to\infty}\sum_{r=1}^{n}\dfrac{1}{(r+§)(r+§)}$.</p>', q.g('d', d), q.g('e', d+2)), 4, sub='ii').ans('value', tot)
        P.step(rf'attempt to write out several terms: $\frac{{1}}{{2}}\left(\frac{{1}}{{{d+1}}}-\frac{{1}}{{{d+3}}}+\frac{{1}}{{{d+2}}}-\frac{{1}}{{{d+4}}}+\ldots\right)$', 'M1').step(rf'the sum is $\frac{{1}}{{2}}\left(\frac{{1}}{{{d+1}}}+\frac{{1}}{{{d+2}}}-\frac{{1}}{{n+{d+1}}}-\frac{{1}}{{n+{d+2}}}\right)$', 'A1').step('the last two fractions tend to $0$', 'R1').step(f'${tx(tot)}$', 'A1').slip(R(1, 2)*R(1, d+1), 'Two fractions at the start do not cancel, not just one.').note('The fractions cancel two terms later, so two of them are left at the start.')
        g = r.int(2, 6)
        cc = R(g, g-1)
        P = q.part(T('<p>Let $F(n)=(n-c)\\,§$, where $c$ is a constant. Find the value of $c$ for which $\\Delta F(n)=§$.</p>', q.g('gp', sp.Integer(g)**n, f'{g}^n'), q.g('dF', (g-1)*n*sp.Integer(g)**n, (rf'{g-1}n\times {g}^n' if g > 2 else r'n\times 2^n'))), 3, sub='i').ans('value', cc, f'c={tx(cc)}')
        cs = sp.Symbol('c')
        P.step(rf'${g}^{{n+1}}\left(n+1-c\right)-{g}^n\left(n-c\right)$', 'M1').step(rf'$={g}^n\left({cf(g-1)}n+{g}-{cf(g-1)}c\right)$', 'A1', (g*(n+1-cs) - (n-cs), (g-1)*n + g - (g-1)*cs)).step(f'$c={tx(cc)}$', 'A1').note('Take out the common power. The constant terms in the bracket must add up to zero.')
        N = r.int(6, 12)
        SS = sum(j*g**j for j in range(1, N+1))
        P = q.part(T(r'<p>Hence find an expression for $\displaystyle\sum_{r=1}^{n}r\times §$ in terms of $n$.</p>', q.g('gr', sp.Integer(g)**sp.Symbol('r'), f'{g}^r')), 3, sub='ii')
        val = sp.expand(((n+1-cc)*g**(n+1) - (1-cc)*g)/(g-1))
        inside = lin([(g-1, 'n'), (-1, '')])
        vt = rf'\frac{{{g}\left(\left({inside}\right){g}^n+1\right)}}{{{(g-1)**2}}}' if g > 2 else r'2\left(\left(n-1\right)2^n+1\right)'
        P.ans('expr', g*(((g-1)*n - 1)*sp.Integer(g)**n + 1)/sp.Integer((g-1)**2), vt)
        P.step('$' + (rf'\frac{{F(n+1)-F(1)}}{{{g-1}}}' if g > 2 else 'F(n+1)-F(1)') + '$', 'M1').step(rf'$F(n+1)=\left(n+1-{tx(cc)}\right){g}^{{n+1}}$ and $F(1)={tx((1-cc)*g)}$', 'A1', ((1-cc)*g, (1-cc)*g)).step(f'${vt}$', 'A1', lambda: SS == g*(((g-1)*N - 1)*g**N + 1)/sp.Integer((g-1)**2)).note('Use part (a)(ii) with the value of c that you found. Check your expression with n = 1.')
    else:
        Cn = lambda s: rf'\dbinom{{n}}{{{s}}}'
        sm = r'\displaystyle\sum_{r=0}^{n}'
        si = r'\sum_{r=0}^{n}'
        cn = r'\binom{n}{r}'
        q.stem = aim('sums that contain binomial coefficients, and use them to study the binomial distribution') + T(rf'<p>For $n\in\mathbb{{Z}}^+$, the binomial theorem gives $(1+x)^n={sm}{Cn("r")}x^r$.</p>')
        N = r.int(6, 15)
        P = q.part(T(rf'<p>Show that ${sm}{Cn("r")}=2^n$, and that ${sm}(-1)^r{Cn("r")}=0$.</p>'), 2, sub='i').proof().step('$x=1$ gives the first result', 'A1').step('$x=-1$ gives the second result, since $0^n=0$', 'A1').step(AG, 'AG').note('Choose a value of x that removes the powers of x.')
        ctx, th = r.choice([('a set of § different books', 'books'), ('a group of § students', 'students'), ('a list of § different songs', 'songs'), ('a box of § different tools', 'tools')])
        ev = r.choice(['even', 'odd'])
        P = q.part(T(f'<p>Hence find the number of ways to choose an {ev} number of {th} from {ctx}{"" if ev == "odd" else f", where choosing no {th} is allowed"}.</p>', q.g('N', N)), 3, sub='ii').ans('value', sp.Integer(2**(N-1)))
        P.step('the sums over even values of $r$ and over odd values of $r$ are equal', 'R1').step(rf'$\frac{{2^{{{N}}}}}{{2}}$', 'M1', (R(2**N, 2), 2**(N-1))).step(f'$={2**(N-1)}$', 'A1').slip(sp.Integer(2**N), 'That counts all the choices, both even and odd.').note('The second result in part (a)(i) says that the even terms and the odd terms have the same total.')
        P = q.part(T(rf'<p>By differentiating, show that ${sm}r\,{Cn("r")}=n\,2^{{n-1}}$.</p>'), 3, sub='i').proof()
        P.step(rf'$n\left(1+x\right)^{{n-1}}={si}r\,{cn}\,x^{{r-1}}$', 'M1A1').step('$x=1$', 'M1').step(AG, 'AG').note('Differentiate both sides with respect to x before you choose a value of x.')
        P = q.part(T(rf'<p>Show that ${sm}r(r-1)\,{Cn("r")}=n(n-1)\,2^{{n-2}}$, and hence that ${sm}r^2\,{Cn("r")}=n(n+1)\,2^{{n-2}}$, for $n\geq 2$.</p>'), 4, sub='ii').proof()
        P.step(rf'$n\left(n-1\right)\left(1+x\right)^{{n-2}}={si}r\left(r-1\right){cn}\,x^{{r-2}}$, and $x=1$', 'M1A1').step(r'adds the result of part (b)(i): $n\left(n-1\right)2^{n-2}+n\,2^{n-1}$', 'M1').step(r'$=2^{n-2}\left(n^2-n+2n\right)$', 'A1', (sp.expand(n*(n-1) + 2*n), n*(n+1))).step(AG, 'AG').note('Differentiate again. Then use r² = r(r − 1) + r.')
        a, b, c = r.int(1, 5), r.int(-6, 9, avoid=(0,)), r.int(1, 9)
        M = r.int(5, 12)
        need(M != N)
        SV = sum(sp.binomial(M, j)*(a*j*j + b*j + c) for j in range(M+1))
        rt = poly([a, b, c], 'r')
        P = q.part(T(r'<p>Hence find the value of $\displaystyle\sum_{r=0}^{§}\left(§\right)\dbinom{§}{r}$.</p>', q.g('M', M), q.g('w', a*sp.Symbol('r')**2 + b*sp.Symbol('r') + c, rt), q.g('M', M)), 3, sub='iii').ans('value', sp.Integer(SV))
        P.step('attempt to use the three sums', 'M1').step(rf'${"" if a == 1 else str(a)+chr(92)+"times "}{M}\times {M+1}\times 2^{{{M-2}}}{"+" if b > 0 else "-"}{"" if abs(b) == 1 else str(abs(b))+chr(92)+"times "}{M}\times 2^{{{M-1}}}+{"" if c == 1 else str(c)+chr(92)+"times "}2^{{{M}}}$', 'A1', (a*M*(M+1)*2**(M-2) + b*M*2**(M-1) + c*2**M, SV)).step(f'$={SV}$', 'A1').note('Split the sum into three parts and use one result for each.', 'Check with the sum tool: Toolbox → Calculation → sum, with binomial(n,r).')
        P = q.part(T(rf'<p>By integrating, show that ${sm}\dfrac{{1}}{{r+1}}{Cn("r")}=\dfrac{{2^{{n+1}}-1}}{{n+1}}$.</p>'), 4).proof()
        P.step(rf'$\int_0^1\left(1+x\right)^n\,\mathrm{{d}}x={si}{cn}\int_0^1 x^r\,\mathrm{{d}}x$', 'M1').step(r'left-hand side: $\left[\frac{\left(1+x\right)^{n+1}}{n+1}\right]_0^1$', 'A1', (sp.diff((1+x)**6/6, x), (1+x)**5)).step(r'$=\frac{2^{n+1}-1}{n+1}$', 'A1').step(rf'right-hand side: $\int_0^1 x^r\,\mathrm{{d}}x=\frac{{1}}{{r+1}}$', 'A1').step(AG, 'AG').note('Integrate both sides between two limits. The limits 0 and 1 remove all the powers of x.')
        P = q.part(T(r"<p>Let $X\sim\mathrm{B}(n,\,p)$, where $0<p<1$, and let $G(x)=(1-p+px)^n$. Explain why $G(x)=\displaystyle\sum_{r=0}^{n}\mathrm{P}(X=r)\,x^r$, and why $G'(1)=\mathrm{E}(X)$.</p>"), 3, sub='i').proof()
        P.step(rf'the general term of the expansion is ${cn}\left(px\right)^r\left(1-p\right)^{{n-r}}=\mathrm{{P}}(X=r)\,x^r$', 'A1').step(rf"$G'(x)={si}r\,\mathrm{{P}}(X=r)\,x^{{r-1}}$", 'M1').step(rf"$G'(1)={si}r\,\mathrm{{P}}(X=r)$, which is the definition of $\mathrm{{E}}(X)$", 'A1').note('Write the general term of the binomial expansion and compare it with the binomial probability.')
        P = q.part(T('<p>Hence show that $\\mathrm{E}(X)=np$.</p>'), 2, sub='ii').proof().step(r"$G'(x)=np\left(1-p+px\right)^{n-1}$", 'M1A1', (sp.diff((1-p_+p_*x)**5, x), 5*p_*(1-p_+p_*x)**4)).step('$\\mathrm{E}(X)=np$', 'AG').note('Use the chain rule, then put x = 1. The bracket becomes 1.')
        pr = r.choice([R(1, 2), R(1, 3), R(1, 4), R(1, 5), R(2, 5), R(3, 10), R(1, 10), R(3, 5)])
        W = r.int(5, 24)
        amt = r.choice([60, 100, 120, 200, 240, 500])
        ev_ = amt*(1 - (1-pr)**(W+1))/((W+1)*pr)
        P = q.part(T(r'<p>It can be shown that $\mathrm{E}\left(\dfrac{1}{X+1}\right)=\displaystyle\int_0^1 G(x)\,\mathrm{d}x$. Use this result to show that $\mathrm{E}\left(\dfrac{1}{X+1}\right)=\dfrac{1-(1-p)^{n+1}}{(n+1)p}$.</p>'), 3, sub='i').proof()
        P.step(r'$\int_0^1\left(1-p+px\right)^n\,\mathrm{d}x=\left[\frac{\left(1-p+px\right)^{n+1}}{\left(n+1\right)p}\right]_0^1$', 'M1A1', (sp.diff((1-p_+p_*x)**6/(6*p_), x), (1-p_+p_*x)**5)).step(r'when $x=1$ the bracket is $1$, and when $x=0$ it is $1-p$', 'A1').step(AG, 'AG').note('This is a linear expression to a power. Divide by the new power and by the coefficient of x.')
        P = q.part(T('<p>In a game, a prize of § is shared equally between all the winners. Ana is one of the winners. There are § other players, and each of them wins with probability $§$, independently of the others. Find the expected amount that Ana receives.</p>', f'${q.g("amt", amt)}$ euros', f'${q.g("W", W)}$', q.g('pr', pr)), 3, sub='ii').ans('value', F_(ev_), sf3(F_(ev_)), sf=True)
        P.step(f'recognises that Ana receives $\\frac{{{amt}}}{{X+1}}$, where $X$ is the number of other winners', 'M1').step(rf'${amt}\times\frac{{1-\left({tx(1-pr)}\right)^{{{W+1}}}}}{{{W+1}\times {tx(pr)}}}$', 'A1', (ev_, amt*(1-(1-pr)**(W+1))/((W+1)*pr))).step(f'$={approx(F_(ev_))}$ euros', 'A1').note('Ana always wins, so the prize is divided by one more than the number of other winners.')


@family('p3.waiting', 'Waiting for something to happen',
        {'first_success': ['SL1.8', 'SL4.7', 'AHL4.14', 'SL5.6', 'SL4.6'], 'full_collection': ['SL1.8', 'SL4.7', 'SL5.11', 'SL4.6', 'SL1.6'], 'two_ahead': ['SL4.6', 'SL1.8', 'SL4.7', 'SL5.6', 'SL5.8']},
        (3,), '3', {'first_success': 4, 'full_collection': 5, 'two_ahead': 4}, points='')
def waiting(q, r, route):
    if route == 'first_success':
        pr = R(r.choice(['0.05', '0.08', '0.12', '0.15', '0.2', '0.25', '0.3', '0.35', '0.4']))
        pt, qr = dec(pr), 1 - pr
        qt = dec(qr)
        ctx = r.choice(['A machine makes parts, and each part is faulty with probability $§$, independently of the other parts. Parts are tested one at a time until a faulty part is found. Let $X$ be the number of parts tested.',
                        'A player throws a dart at a target again and again until the target is hit. Each throw hits the target with probability $§$, independently of the other throws. Let $X$ be the number of throws.',
                        'A caller phones people one at a time until someone agrees to take part in a survey. Each person agrees with probability $§$, independently of the others. Let $X$ be the number of calls.',
                        'A biologist opens shells one at a time until a pearl is found. Each shell contains a pearl with probability $§$, independently of the others. Let $X$ be the number of shells opened.'])
        q.stem = aim('how long we have to wait until something happens for the first time') + '<p>' + ctx.replace('§', q.g('p', pt)) + '</p>'
        k0 = r.int(3, 8)
        v = F_(pr*qr**(k0-1))
        P = q.part(T('<p>Find $\\mathrm{P}(X=§)$.</p>', q.g('k0', k0)), 2, sub='i').ans('value', v, sf=True).step(rf'${qt}^{{{k0-1}}}\times {pt}$', 'M1', (v, pr*qr**(k0-1))).step(f'$={approx(v)}$', 'A1').slip(F_(sp.binomial(k0, 1)*pr*qr**(k0-1)), 'The binomial coefficient is not needed: the success must come last.').note('The first trials all fail and the last one succeeds. There is only one order.')
        lv = r.choice([('0.9', 90), ('0.95', 95), ('0.99', 99), ('0.8', 80)])[0]
        nn = mp.log(1 - F_(R(lv)))/mp.log(F_(qr))
        K = int(mp.ceil(nn))
        need(.04 < nn - mp.floor(nn) < .96)
        P = q.part(T('<p>Show that $\\mathrm{P}(X>k)=§^k$ for $k\\in\\mathbb{N}$, and hence find the least value of $k$ for which $\\mathrm{P}(X\\leq k)$ is greater than $§$.</p>', q.g('q', qt), q.g('lv', lv)), 4, sub='ii').ans('value', sp.Integer(K), f'k={K}')
        P.step(f'$X>k$ means that the first $k$ trials all fail, so the probability is ${qt}^k$', 'R1').step(f'$1-{qt}^k>{lv}$', 'M1').step(f'$k>{dots(nn)}$', 'A1', (F_(qr)**nn, 1 - F_(R(lv)))).step(f'$k={K}$', 'A1').note('Use the complement, then solve the inequality with logarithms or a table.')
        P = q.part(T(r'<p>In the rest of this question, the probability of success in each trial is $p$, where $0<p<1$, and $X$ is the number of trials up to and including the first success, so that $\mathrm{P}(X=k)=p(1-p)^{k-1}$ for $k\in\mathbb{Z}^+$.</p><p>Show that $\displaystyle\sum_{k=1}^{\infty}\mathrm{P}(X=k)=1$.</p>'), 2, sub='i').proof()
        P.step('infinite geometric series with first term $p$ and common ratio $1-p$, where $0<1-p<1$', 'M1').step(r'$\frac{p}{1-\left(1-p\right)}=1$', 'A1', (p_/(1-(1-p_)), 1)).step(AG, 'AG').note('Name the series, check that it converges, and use the sum to infinity.')
        P = q.part(T(r'<p>Show that $\mathrm{P}(X>m+k\mid X>m)=\mathrm{P}(X>k)$, where $m,\,k\in\mathbb{N}$, and interpret this result.</p>'), 4, sub='ii').proof()
        P.step(r'$\frac{\mathrm{P}(X>m+k)}{\mathrm{P}(X>m)}$', 'M1').step(r'$=\frac{\left(1-p\right)^{m+k}}{\left(1-p\right)^m}$', 'A1').step(r'$=\left(1-p\right)^k=\mathrm{P}(X>k)$', 'A1').step('after any number of failures, the probability of waiting for more than $k$ further trials is the same as at the start', 'R1').note('If X is greater than m + k then it is also greater than m. For the interpretation, talk about what has already happened.')
        P = q.part(T(r'<p>For $-1<x<1$, $1+x+x^2+x^3+\ldots=\dfrac{1}{1-x}$. You may assume that this series can be differentiated term by term.</p><p>Show that $1+2x+3x^2+4x^3+\ldots=\dfrac{1}{(1-x)^2}$.</p>'), 2, sub='i').proof()
        P.step('differentiates the left-hand side term by term', 'M1').step(r'$\frac{\mathrm{d}}{\mathrm{d}x}\left(1-x\right)^{-1}=\left(1-x\right)^{-2}$', 'A1', (sp.diff(1/(1-x), x), (1-x)**-2)).step(AG, 'AG').note('Differentiate both sides. The two minus signs on the right cancel.')
        P = q.part(T(r'<p>Hence show that $\mathrm{E}(X)=\dfrac{1}{p}$.</p>'), 3, sub='ii').proof()
        P.step(r'$\mathrm{E}(X)=p+2p\left(1-p\right)+3p\left(1-p\right)^2+\ldots$', 'M1').step(r'$=p\times\frac{1}{\left(1-\left(1-p\right)\right)^2}$', 'A1').step(r'$=\frac{p}{p^2}$', 'A1', (p_/(1-(1-p_))**2, 1/p_)).step(AG, 'AG').note('Write out the definition of the mean, take out p, and use the series with x = 1 − p.')
        P = q.part(T(r'<p>It can be shown that $\mathrm{E}(X(X-1))=\dfrac{2(1-p)}{p^2}$. Use this to show that $\mathrm{Var}(X)=\dfrac{1-p}{p^2}$.</p>'), 3, sub='iii').proof()
        P.step(r'$\mathrm{E}\left(X^2\right)=\frac{2\left(1-p\right)}{p^2}+\frac{1}{p}$', 'M1').step(r'$\mathrm{Var}(X)=\frac{2\left(1-p\right)}{p^2}+\frac{1}{p}-\frac{1}{p^2}$', 'M1').step(r'$=\frac{2-2p+p-1}{p^2}$', 'A1', (2*(1-p_)/p_**2 + 1/p_ - 1/p_**2, (1-p_)/p_**2)).step(AG, 'AG').note('X² = X(X − 1) + X. Then subtract the square of the mean.')
        sd = mp.sqrt(F_(qr))/F_(pr)
        P = q.part(T('<p>Find the mean and the standard deviation of the number of trials when $p=§$.</p>', q.g('p', pt)), 2, sub='iv').ans('value', F_(1/pr), sf=True, names=('mean',)).ans('value', sd, sf=True, names=('standard deviation',)) if (1/pr).q != 1 else q.part(T('<p>Find the mean and the standard deviation of the number of trials when $p=§$.</p>', q.g('p', pt)), 2, sub='iv').ans('value', 1/pr, names=('mean',)).ans('value', sd, sf=True, names=('standard deviation',))
        P.step(f'mean $={approx(F_(1/pr)) if (1/pr).q != 1 else 1/pr}$', 'A1').step(rf'standard deviation $=\frac{{\sqrt{{{qt}}}}}{{{pt}}}={approx(sd)}$', 'A1', (sd, sp.sqrt(qr)/pr)).note('Use the results for the mean and the variance. Take the square root of the variance.')
        a = R(r.choice(['0.1', '0.15', '0.2', '0.24', '0.25', '0.3', '0.32', '0.36', '0.4', '0.45']))
        need(a != pr)
        fair = a/(1-a)
        nm = r.choice([('Ben', 'Carla'), ('Dan', 'Eva'), ('Finn', 'Grace'), ('Hugo', 'Iris')])
        P = q.part(T(f'<p>{nm[0]} and {nm[1]} take turns to throw at a target, and {nm[0]} throws first. The first person to hit the target wins. In each throw, {nm[0]} hits the target with probability $a$ and {nm[1]} hits it with probability $b$, where $0<a<1$ and $0<b<1$. All the throws are independent.</p>' + '<p>Show that the probability that ' + nm[0] + r' wins is $\dfrac{a}{1-(1-a)(1-b)}$.</p>'), 3, sub='i').proof()
        P.step(r'$a+\left(1-a\right)\left(1-b\right)a+\left(1-a\right)^2\left(1-b\right)^2a+\ldots$', 'M1A1').step(r'infinite geometric series with first term $a$ and common ratio $\left(1-a\right)\left(1-b\right)$, which is between $0$ and $1$', 'A1').step(AG, 'AG').note(f'{nm[0]} can win only on the first, third, fifth, … throw. Write the probabilities of the first three cases.')
        ft = F_(fair)
        P = q.part(T(f'<p>Given that $a=§$, find the value of $b$ for which {nm[0]} and {nm[1]} are equally likely to win.</p>', q.g('a', dec(a))), 3, sub='ii').ans('value', fair, f'b={tx(fair)}')
        at = dec(a)
        P.step(rf'$\frac{{{at}}}{{1-{dec(1-a)}\left(1-b\right)}}=\frac{{1}}{{2}}$', 'M1', (a/(1-(1-a)*(1-fair)), R(1, 2))).step(rf'$1-b=\frac{{{dec(1-2*a)}}}{{{dec(1-a)}}}$', 'A1', (1-fair, (1-2*a)/(1-a))).step(f'$b={tx(fair)}$ &nbsp; $({dots(ft) if len(str(float(fair))) > 5 else dec(fair)})$', 'A1').note('Someone must win in the end, so each probability is one half.')
    elif route == 'full_collection':
        cx = r.choice([('box of cereal', 'boxes', 'toy', 'toys', 'buys'), ('packet of sweets', 'packets', 'card', 'cards', 'opens'), ('chocolate egg', 'eggs', 'figure', 'figures', 'opens'), ('packet of stickers', 'packets', 'sticker', 'stickers', 'buys')])
        it, its, ty, tys, vb = cx
        one = its[:-1] if its != 'boxes' else 'box'
        q.stem = (aim('how many times we must try before we have a complete collection')
                  + T(f'<p>Each {it} contains one {ty}. There are $n$ different {tys} to collect, and each {one} is equally likely to contain any of them, independently of the other {its}. A collector {vb} {its} one at a time.</p>'))
        n0 = r.int(4, 8)
        v = R(sp.factorial(n0), n0**n0)
        P = q.part(T(f'<p>Consider $n=§$. Find the probability that the first $§$ {its} contain $§$ different {tys}.</p>', q.g('n0', n0), q.g('n0', n0), q.g('n0', n0)), 2, sub='i').ans('value', F_(v), sf=True).step(rf'$\frac{{{n0}!}}{{{n0}^{{{n0}}}}}$', 'M1', (R(sp.factorial(n0), n0**n0), v)).step(f'$={approx(F_(v))}$', 'A1').note('Count the orders in which all the types appear, and divide by the number of equally likely results.')
        P = q.part(T(f'<p>The collector already has $j$ different {tys}, where $0\\leq j<n$. Write down the probability that the next {one} contains a new {ty}.</p>'), 1, sub='ii').ans('expr', (n-sp.Symbol('j'))/n, r'\frac{n-j}{n}').step(r'$\frac{n-j}{n}$', 'A1').note('Count the types that are still missing.')
        P = q.part(T(r'<p>In a sequence of independent trials, the probability of success in each trial is $p$, where $0<p\leq 1$. Let $X$ be the number of trials up to and including the first success. Given that $\displaystyle\sum_{k=1}^{\infty}k\,x^{k-1}=\dfrac{1}{(1-x)^2}$ for $-1<x<1$, show that $\mathrm{E}(X)=\dfrac{1}{p}$.</p>'), 3, sub='i').proof()
        P.step(r'$\mathrm{P}(X=k)=p\left(1-p\right)^{k-1}$', 'A1').step(r'$\mathrm{E}(X)=p\sum_{k=1}^{\infty}k\left(1-p\right)^{k-1}=\frac{p}{\left(1-\left(1-p\right)\right)^2}$', 'M1').step(r'$=\frac{p}{p^2}$', 'A1', (p_/(1-(1-p_))**2, 1/p_)).step(AG, 'AG').note('Write the probability for k first. Then use the given series with x = 1 − p.')
        P = q.part(T(f'<p>Let $E_n$ be the expected number of {its} needed to collect all $n$ {tys}. You may use the fact that the expected value of a sum is the sum of the expected values.</p><p>Explain why $E_n=n\\left(1+\\dfrac{{1}}{{2}}+\\dfrac{{1}}{{3}}+\\ldots+\\dfrac{{1}}{{n}}\\right)$.</p>'), 3, sub='ii').proof()
        P.step(f'when the collector has $j$ different {tys}, the expected number of {its} needed to get a new one is $\\frac{{n}}{{n-j}}$', 'R1').step(r'the expected values are added for $j=0,\,1,\,\ldots,\,n-1$: $E_n=\frac{n}{n}+\frac{n}{n-1}+\ldots+\frac{n}{1}$', 'M1A1').step(AG, 'AG').note('Split the wait into stages. Each stage ends when a new type appears.')
        H = lambda j: sum((R(1, i) for i in range(1, j+1)), R(0))
        n1 = r.int(6, 24)
        need(n1 != n0)
        e1 = F_(n1*H(n1))
        P = q.part(T(f'<p>Find the expected number of {its} needed when $n=§$.</p>', q.g('n1', n1)), 2, sub='iii').ans('value', e1, sf=True).step(rf'${n1}\left(1+\frac{{1}}{{2}}+\ldots+\frac{{1}}{{{n1}}}\right)$', '(M1)').step(f'$={approx(e1)}$', 'A1').note('Use the sum tool on the calculator. Do not round this up, because it is a mean.', 'Toolbox → Calculation → sum of 1/k, then multiply by n.')
        P = q.part(T(r'<p>Let $H_n=1+\dfrac{1}{2}+\dfrac{1}{3}+\ldots+\dfrac{1}{n}$. By comparing areas under the graph of $y=\dfrac{1}{x}$ with rectangles of width $1$, show that $\ln(n+1)<H_n<1+\ln n$ for $n\geq 2$.</p>'), 6, sub='i').proof()
        ax = Axes(-.3, 5.6, -.15, 1.35, 320, 200).plot(lambda v: 1/v, .74, 5.5)
        for i in range(1, 5):
            ax.line(i, 0, i, 1/i, False).line(i, 1/i, i+1, 1/i, False).line(i+1, 0, i+1, 1/i, False).line(i, 1/(i+1), i+1, 1/(i+1))
        P.step('{FIG}').figure = ax.xtick(1, '1').xtick(2, '2').xtick(3, '3').xtick(4, '4').xtick(5, '5').ytick(1, '1').svg()
        P.step(r'$y=\frac{1}{x}$ is decreasing for $x>0$', 'R1').step(r'rectangles with heights $1,\,\frac{1}{2},\,\ldots,\,\frac{1}{n}$ on $1\leq x\leq n+1$ lie above the curve', 'M1').step(r'$H_n>\int_1^{n+1}\frac{1}{x}\,\mathrm{d}x=\ln\left(n+1\right)$', 'A1').step(r'rectangles with heights $\frac{1}{2},\,\ldots,\,\frac{1}{n}$ on $1\leq x\leq n$ lie below the curve', 'M1').step(r'$H_n-1<\int_1^n\frac{1}{x}\,\mathrm{d}x=\ln n$', 'A1A1').step(AG, 'AG').note('Draw two sets of rectangles: one with the left end of each strip touching the curve, and one with the right end.')
        n2 = r.choice([40, 50, 60, 80, 100, 120, 150, 200, 250, 300])
        ap = n2*(mp.log(n2) + mp.mpf('0.577'))
        tr = F_(n2*H(n2))
        pe = 100*(tr - ap)/tr
        P = q.part(T(r'<p>When $n$ is large, $H_n\approx\ln n+0.577$. Use this to estimate $E_{§}$, and find the error in your estimate as a percentage of the exact value.</p>'.replace('0.577', '§'), q.g('eg', '0.577'), q.g('n2', n2)), 4, sub='ii').ans('value', ap, sf=True, names=('estimate',)).ans('value', pe, sf3(pe) + r'\%', sf=True, names=('error (%)',))
        P.step(rf'${n2}\left(\ln {n2}+0.577\right)={approx(ap)}$', 'A1', (ap, n2*(mp.log(n2) + mp.mpf('.577')))).step(rf'exact value $={dots(tr)}$', 'A1').step(rf'$\frac{{{dots(tr)}-{dots(ap)}}}{{{dots(tr)}}}\times 100$', 'M1').step(f'$={sf3(pe)}\\%$ &nbsp; $({dots(pe)}\\%)$', 'A1').note('Find the exact value with a sum, and keep all the digits: the two numbers are very close.', 'Toolbox → sum for the exact value.')
        P = q.part(T(f'<p>Now consider $n=3$. Show that the probability that the collector has all three {tys} after $k$ {its} is $1-3\\left(\\dfrac{{2}}{{3}}\\right)^k+3\\left(\\dfrac{{1}}{{3}}\\right)^k$, for $k\\geq 1$.</p>'), 4, sub='i').proof()
        P.step(f'the probability that one particular {ty} is missing is $\\left(\\frac{{2}}{{3}}\\right)^k$', 'A1').step(r'adding this for the three types gives $3\left(\frac{2}{3}\right)^k$', 'M1').step(f'results in which two {tys} are missing are counted twice, and their total probability is $3\\left(\\frac{{1}}{{3}}\\right)^k$', 'R1').step(r'P(at least one missing) $=3\left(\frac{2}{3}\right)^k-3\left(\frac{1}{3}\right)^k$', 'A1').step(AG, 'AG').note('Find the probability that something is missing. Take care with results that you count more than once.')
        lv = r.choice(['0.8', '0.85', '0.9', '0.95', '0.98', '0.99', '0.995'])
        pk = lambda j: 1 - 3*mp.mpf(2)**j/mp.mpf(3)**j + 3/mp.mpf(3)**j
        K = next(j for j in range(1, 60) if pk(j) > mp.mpf(lv))
        need(abs(pk(K) - mp.mpf(lv)) > .0005 and abs(pk(K-1) - mp.mpf(lv)) > .0005)
        P = q.part(T('<p>Hence find the least value of $k$ for which this probability is greater than $§$.</p>', q.g('lv', lv)), 3, sub='ii').ans('value', sp.Integer(K), f'k={K}')
        P.step('attempt to find the probability for different values of $k$', 'M1').step(f'after ${K-1}$ {its} the probability is ${dots(pk(K-1))}$, and after ${K}$ {its} it is ${dots(pk(K))}$', 'A1').step(f'$k={K}$', 'A1').note('Use a table and give the values on both sides of the limit.', 'Grapher → Table with step 1.')
    else:
        pr = R(r.choice(['0.4', '0.45', '0.52', '0.54', '0.55', '0.56', '0.58', '0.6', '0.62', '0.64', '0.65', '0.7']))
        pt, qr = dec(pr), 1 - pr
        A, B = r.choice([('Ana', 'Ben'), ('Carla', 'Dan'), ('Eva', 'Finn'), ('Grace', 'Hugo'), ('Iris', 'Jack'), ('Kira', 'Leo')])
        gm = r.choice(['a game of table tennis', 'a game of badminton', 'a video game', 'a card game', 'a quiz'])
        q.stem = (aim('games that end when one player is two points ahead')
                  + T(f'<p>{A} and {B} play {gm}. They play a series of points. {A} wins each point with probability $p$, where $0<p<1$, and {B} wins it with probability $q=1-p$. The points are independent. Each player starts with $0$ points, and the game ends when one player is two points ahead of the other. That player wins the game.</p>'))
        P = q.part(T('<p>Explain why the total number of points played is always even.</p>'), 2, sub='i').proof().step('the difference between the scores changes by $1$ with every point, so it is even only after an even number of points', 'R1').step('the game ends when the difference is $2$, which is even', 'R1').note('Think about the difference between the two scores after each point.')
        four = F_(2*pr*qr*(pr**2 + qr**2))
        P = q.part(T('<p>Given that $p=§$, find the probability that the game ends after exactly $4$ points.</p>', q.g('p', pt)), 3, sub='ii').ans('value', four, sf=True)
        P.step('the first two points must be shared, and the same player must win the next two points', 'M1').step(rf'$2\times {pt}\times {dec(qr)}\times\left({pt}^2+{dec(qr)}^2\right)$', 'A1', (2*pr*qr*(pr**2+qr**2), four)).step(f'$={approx(four)}$', 'A1').note('After two points the score must be level. This can happen in two ways.')
        W = lambda v: v**2/(v**2 + (1-v)**2)
        P = q.part(T(f'<p>Show that the probability that {A} wins the game is $W=\\dfrac{{p^2}}{{p^2+q^2}}$.</p>'), 4, sub='i').proof()
        P.step(r'$W=p^2+2pq\times p^2+\left(2pq\right)^2p^2+\ldots$', 'M1A1').step(r'$=\frac{p^2}{1-2pq}$', 'A1').step(r'$1-2pq=\left(p+q\right)^2-2pq=p^2+q^2$', 'A1', ((s_+t_)**2 - 2*s_*t_, s_**2 + t_**2)).step(AG, 'AG').note('After every two shared points the game is back where it began. Add an infinite geometric series and use p + q = 1.')
        lv = R(r.choice(['0.6', '0.65', '0.7', '0.75', '0.8', '0.85', '0.9', '0.95']))
        rt = mp.sqrt(F_(lv/(1-lv)))
        pv = rt/(1+rt)
        P = q.part(T(f'<p>Find the value of $p$ for which {A} wins the game with probability $§$.</p>', q.g('lv', dec(lv))), 3, sub='ii').ans('value', pv, f'p={sf3(pv)}', sf=True)
        P.step(rf'$\frac{{p^2}}{{p^2+\left(1-p\right)^2}}={dec(lv)}$', 'M1', (W(pv), F_(lv))).step(rf'$\frac{{p}}{{1-p}}={dots(rt)}$, or a correct graph with the point of intersection', '(A1)', (pv/(1-pv), rt)).step(f'$p={approx(pv)}$', 'A1').note('Solve graphically for 0 < p < 1, or divide the numerator and denominator by (1 − p)².', 'Grapher: plot W and the horizontal line, then find the intersection.')
        w = p_**2/(p_**2 + (1-p_)**2)
        P = q.part(T(r"<p>By writing $W$ in terms of $p$ only, show that $\dfrac{\mathrm{d}W}{\mathrm{d}p}=\dfrac{2p(1-p)}{\left(p^2+(1-p)^2\right)^2}$.</p>"), 4, sub='i').proof()
        P.step(r'attempt to use the quotient rule with $W=\frac{p^2}{2p^2-2p+1}$', 'M1', (w, p_**2/(2*p_**2 - 2*p_ + 1))).step(r'$\frac{2p\left(2p^2-2p+1\right)-p^2\left(4p-2\right)}{\left(2p^2-2p+1\right)^2}$', 'A1A1', (sp.diff(w, p_), (2*p_*(2*p_**2-2*p_+1) - p_**2*(4*p_-2))/(2*p_**2-2*p_+1)**2)).step(r'the numerator is $2p-2p^2=2p\left(1-p\right)$', 'A1', (sp.expand(2*p_*(2*p_**2-2*p_+1) - p_**2*(4*p_-2)), 2*p_*(1-p_))).step(AG, 'AG').note('Expand the denominator first. The cubic terms in the numerator cancel.')
        hh = r.choice(['0.01', '0.02', '0.03', '0.04'])
        P = q.part(T(r'<p>Find the value of $\dfrac{\mathrm{d}W}{\mathrm{d}p}$ when $p=0.5$, and hence estimate $W$ when $p=§$.</p>'.replace('0.5', '§', 1), q.g('hf', '0.5'), q.g('ph', dec(R(1, 2) + R(hh)))), 3, sub='ii').ans('value', sp.Integer(2), names=('derivative',)).ans('value', R(1, 2) + 2*R(hh), dec(R(1, 2) + 2*R(hh)), names=('estimate of W',))
        P.step(r'$\frac{\mathrm{d}W}{\mathrm{d}p}=2$', 'A1').step(rf'$W\approx 0.5+2\times {hh}$', 'M1', (R(1, 2) + 2*R(hh), R(1, 2) + 2*R(hh))).step(f'$={dec(R(1, 2) + 2*R(hh))}$', 'A1').note('Near p = 0.5, use the tangent: the change in W is about the gradient times the change in p.')
        P = q.part(T(r'<p>Consider the points in pairs. The probability that the game ends with any pair that is played is $p^2+q^2$. You may use the fact that, when independent trials each succeed with probability $c$, the expected number of trials up to and including the first success is $\dfrac{1}{c}$.</p><p>Show that the expected number of points played is $\dfrac{2}{2p^2-2p+1}$, and find its greatest possible value.</p>'), 5).ans('value', sp.Integer(4), names=('greatest value',))
        P.step(r'the expected number of pairs is $\frac{1}{p^2+q^2}$, so the expected number of points is $\frac{2}{p^2+\left(1-p\right)^2}$', 'M1A1').step(r'$=\frac{2}{2p^2-2p+1}$', 'AG', (p_**2 + (1-p_)**2, 2*p_**2 - 2*p_ + 1)).step(r'the value is greatest when $2p^2-2p+1$ is least', 'M1').step(r'this is when $p=\frac{1}{2}$', 'A1').step('the greatest value is $4$', 'A1').note('Each pair contains two points. A fraction with a fixed numerator is greatest when its denominator is least.')
        P = q.part(T(f'<p>In a shorter game, the winner is the first player to win two points. Show that the probability that {A} wins the shorter game is $S=p^2(3-2p)$.</p>'), 3, sub='i').proof()
        P.step(r'$p^2+2p\left(1-p\right)p$', 'M1A1').step(r'$=p^2\left(1+2-2p\right)$', 'A1', (p_**2 + 2*p_**2*(1-p_), p_**2*(3-2*p_))).step(AG, 'AG').note('The game lasts two or three points. If it lasts three points, the first two are shared.')
        Bv = p_**2*(3-2*p_)
        P = q.part(T(r'<p>It can be shown that $W-S=\dfrac{2p^2(1-p)^2(2p-1)}{2p^2-2p+1}$. Use this to determine which of the two games gives the better player the greater probability of winning.</p>'), 3, sub='ii').proof()
        P.step(r'$2p^2-2p+1=p^2+\left(1-p\right)^2>0$, so $W-S$ has the same sign as $2p-1$', 'M1', (w - Bv, 2*p_**2*(1-p_)**2*(2*p_-1)/(2*p_**2-2*p_+1))).step(f'if {A} is the better player, then $p>\\frac{{1}}{{2}}$ and $W>S$', 'A1').step(f'by symmetry the same is true if {B} is the better player, so the game that needs a lead of two points is better for the better player', 'R1').note('Decide which factor can change sign. Then say what this means when p is greater than one half.')
