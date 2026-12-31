import math
import mpmath as mp
import sympy as sp
from ..core import family, need, sf3, approx, dots
from ..tex import tx, signed, lin
from ..fig import Plane
from .g_analysis import T, aim, F_, fr
from .e_complex import cart, argand
from .e_geometry import V, co, col, plane, norm, prim

R, I = sp.Rational, sp.I
x, y, z, n_, a_, b_ = sp.symbols('x y z n a b')
i_ = r'\mathrm{i}'
AG = 'given result'
bo = lambda s: rf'\boldsymbol{{{s}}}'
dec = lambda v: str(float(v)) if R(str(v)).q != 1 else str(v)
br = lambda w: rf'\left({cart(w)}\right)'


@family('p3.complex_geometry', 'Geometry with complex numbers',
        {'spirals': ['AHL1.12', 'AHL1.13', 'SL1.8', 'SL1.3', 'SL3.2'], 'rotations': ['AHL1.13', 'AHL1.14', 'AHL1.12', 'AHL1.15'], 'shapes_on_sides': ['AHL1.12', 'AHL1.13', 'AHL1.14', 'SL3.1']},
        (3,), '3', {'spirals': 4, 'rotations': 5, 'shapes_on_sides': 5}, points='ABCDOPQRS')
def complex_geometry(q, r, route):
    if route == 'spirals':
        c = r.int(5, 9)
        a, b = r.int(1, c-1), r.int(2, c-1)
        m2 = a*a + b*b
        need(R(m2, c*c) < R(4, 5) and R(m2, c*c) > R(1, 5) and sp.gcd_list([a, b, c]) == 1)
        zz = (a + b*I)/c
        rho, rf = sp.sqrt(m2)/c, mp.sqrt(m2)/c
        th = mp.atan2(b, a)
        zt = rf'\frac{{{cart(a+b*I)}}}{{{c}}}'
        q.stem = (aim('spirals formed by the powers of a complex number')
                  + T(r'<p>Let $z=\rho\,\mathrm{e}^{\mathrm{i}\theta}$, where $0<\rho<1$ and $0<\theta<\pi$. For $n=0,\,1,\,2,\,\ldots$, the point $P_n$ in the Argand diagram represents $z^n$, and $O$ is the origin. The diagram shows the first few points for one value of $z$.</p>') + '{FIG}')
        w = complex(.62, .6)
        pts = [(w**k).real for k in range(8)], [(w**k).imag for k in range(8)]
        pl = Plane(270, 190)
        for k in range(7):
            pl.seg((pts[0][k], pts[1][k]), (pts[0][k+1], pts[1][k+1]))
        pl.seg((-.75, 0), (1.15, 0)).seg((0, -.35), (0, .95))
        for k in range(4):
            pl.dot((pts[0][k], pts[1][k]))
            pl.text((pts[0][k], pts[1][k]), f'P{"₀₁₂₃"[k]}', [6, 12, 14, -14][k], [16, -4, -6, 0][k])
        q.figure = pl.text((0, 0), 'O', -10, 14).svg()
        P = q.part(T('<p>Consider $z=§$. Find the exact value of $|z|$, and find $\\arg z$ in radians.</p>', q.g('z', zz, zt)), 3, sub='i').ans('value', rho, names=('|z|',)).ans('value', th, sf=True, names=('arg z',))
        P.step(rf'$|z|=\frac{{\sqrt{{{a}^2+{b}^2}}}}{{{c}}}={tx(rho)}$', 'M1A1', (sp.sqrt(a*a+b*b)/c, rho)).step(rf'$\arg z=\arctan\frac{{{b}}}{{{a}}}={approx(th)}$', 'A1').note('Find the modulus of the numerator first. Dividing by a positive number does not change the argument.')
        P = q.part(T('<p>Show that, for all $z$ of the form given above, $P_{n}P_{n+1}=\\rho^n\\,|z-1|$.</p>'), 2, sub='ii').proof().step(r'$P_{n}P_{n+1}=|z^{n+1}-z^n|=|z^n(z-1)|$', 'M1').step(r'$=|z|^n\,|z-1|$ and $|z|=\rho$', 'A1').step(AG, 'AG').note('The distance between two points is the modulus of the difference. Then take out a common factor.')
        ln_ = abs(mp.mpc(a, b)/c - 1)/(1-rf)
        P = q.part(T('<p>For $z=§$, find the total length $P_0P_1+P_1P_2+P_2P_3+\\ldots$ of the infinite path.</p>', q.g('z', zz, zt)), 4, sub='iii').ans('value', ln_, sf=True)
        P.step(rf'this is an infinite geometric series with first term $|z-1|$ and common ratio ${tx(rho)}$', 'M1').step(rf'$|z-1|={tx(sp.sqrt((a-c)**2+b*b)/c)}$', 'A1', (sp.sqrt((a-c)**2+b*b)/c, abs(mp.mpc(a, b)/c - 1))).step(r'$\frac{|z-1|}{1-\rho}$', 'M1').step(f'$={approx(ln_)}$', 'A1').note('Each length is the one before multiplied by the modulus, so use the sum to infinity.')
        P = q.part(T(r'<p>Show that the area of triangle $OP_{n}P_{n+1}$ is $\dfrac{1}{2}\rho^{2n+1}\sin\theta$.</p>'), 3, sub='i').proof().step(r'$OP_n=\rho^n$ and $OP_{n+1}=\rho^{n+1}$', 'A1').step(r'multiplication by $z$ is a rotation through $\theta$ about $O$ with an enlargement, so the angle at $O$ is $\theta$', 'R1').step(r'area $=\frac{1}{2}\times\rho^n\times\rho^{n+1}\times\sin\theta$', 'A1').step(AG, 'AG').note('Use the formula for the area of a triangle with two sides and the angle between them.')
        A = R(b*c, 2*(c*c-m2))
        P = q.part(T('<p>For $z=§$, find the exact sum of the areas of all the triangles $OP_{n}P_{n+1}$.</p>', q.g('z', zz, zt)), 4, sub='ii').ans('value', A)
        P.step(rf'the first area is $\frac{{1}}{{2}}\rho\sin\theta=\frac{{1}}{{2}}\,\mathrm{{Im}}(z)={tx(R(b, 2*c))}$', 'M1A1', (R(b, c)/2, R(b, 2*c))).step(rf'the common ratio is $\rho^2={tx(R(m2, c*c))}$', 'A1').step(rf'$\frac{{{tx(R(b, 2*c))}}}{{1-{tx(R(m2, c*c))}}}={tx(A)}$', 'A1', (R(b, 2*c)/(1-R(m2, c*c)), A)).note('The areas also form a geometric sequence. The common ratio is the square of the modulus.')
        P = q.part(T(r'<p>An ant starts at $O$ and walks $1$ unit in the direction of the positive real axis. Then, again and again, it turns through an angle $\theta$ anticlockwise and walks $\rho$ times the distance it walked before. Let $s_n$ be the complex number that represents its position after $n$ straight walks.</p><p>Explain why $s_n=1+z+z^2+\ldots+z^{n-1}$.</p>'), 2, sub='i').proof().step('each walk is the walk before it, turned through $\\theta$ and multiplied in length by $\\rho$, which is multiplication by $z$', 'R1').step(r'the walks are represented by $1,\,z,\,z^2,\,\ldots$, and the position is their sum', 'R1').note('Think of each walk as a vector. What does multiplying by z do to a vector?')
        P = q.part(T(r'<p>Show that $s_n\to\dfrac{1}{1-z}$ as $n\to\infty$.</p>'), 3, sub='ii').proof().step(r'$s_n=\frac{1-z^n}{1-z}$', 'A1').step(r'$|z^n|=\rho^n$', 'M1').step(r'$0<\rho<1$, so $\rho^n\to 0$ and $z^n\to 0$', 'R1').step(AG, 'AG').note('Use the formula for the sum of a geometric series. It is also true for complex numbers.')
        L = sp.nsimplify(sp.simplify(sp.expand_complex(1/(1-zz))))
        P = q.part(T('<p>For $z=§$, find the point that the ant approaches, giving your answer in the form $x+y\\mathrm{i}$.</p>', q.g('z', zz, zt)), 3, sub='iii').ans('value', L, cart(L))
        P.step(rf'$\frac{{1}}{{1-z}}=\frac{{{c}}}{{{cart(c-a-b*I)}}}$', 'M1', (c/(c-a-b*I), L)).step(rf'multiplies the numerator and denominator by ${cart(c-a+b*I)}$', 'M1').step(rf'$\frac{{{c}\left({cart(c-a+b*I)}\right)}}{{{(c-a)**2+b*b}}}={cart(L)}$', 'A1', (c*(c-a+b*I)/sp.Integer((c-a)**2+b*b), L)).note('Simplify the denominator first. Then use its conjugate.')
        tol = r.choice(['0.01', '0.001', '0.02', '0.005', '0.05', '0.002'])
        lf = 1/abs(1-mp.mpc(a, b)/c)
        nn = mp.log(mp.mpf(tol)/lf)/mp.log(rf)
        N = int(mp.ceil(nn))
        need(3 <= N <= 80 and .01 < nn - mp.floor(nn) < .99)
        P = q.part(T('<p>For this value of $z$, find the least number of walks after which the ant is less than $§$ units from this point.</p>', q.g('tol', tol)), 4, sub='iv').ans('value', sp.Integer(N), str(N))
        P.step(r'the distance is $\left|\frac{1}{1-z}-s_n\right|=\frac{\rho^n}{|1-z|}$', 'M1A1').step(rf'attempt to solve $\frac{{\rho^n}}{{|1-z|}}<{tol}$, giving $n>{dots(nn)}$', 'M1', (rf**nn*lf, mp.mpf(tol))).step(f'${N}$ walks', 'A1').note('Subtract the two fractions. The difference has modulus ρⁿ divided by |1 − z|.', 'Equations → solver, or a table of values.')
        u, v = r.int(1, 4), r.int(1, 4)
        W = u + v*I
        zw = sp.expand_complex(1-1/W)
        need(abs(complex(zw)) < .97 and u != v)
        P = q.part(T('<p>Find the value of $z$ for which the ant approaches the point $§$.</p>', q.g('W', W, cart(W))), 3).ans('value', zw, cart(zw)).step(rf'$\frac{{1}}{{1-z}}={cart(W)}$, so $z=1-\frac{{1}}{{{cart(W)}}}$', 'M1A1', (1/(1-zw), W)).step(f'$z={cart(zw)}$', 'A1').note('Set the limit equal to the given point and make z the subject.')
    elif route == 'rotations':
        q.stem = aim('transformations of the Argand diagram of the form $z\\mapsto az+b$') + T('<p>In this question, $f(z)=az+b$, where $a,\\,b\\in\\mathbb{C}$, $a\\neq 0$ and $a\\neq 1$. The complex number $p$ is a <b>fixed point</b> of $f$ if $f(p)=p$.</p>')
        a0 = r.choice([I, -I])
        b0 = r.int(-6, 6, avoid=(0,)) + r.int(-6, 6, avoid=(0,))*I
        p0 = sp.expand_complex(b0/(1-a0))
        need(sp.re(p0) != 0 and sp.im(p0) != 0)
        at = i_ if a0 == I else '-' + i_
        P = q.part(T('<p>Consider $f(z)=§$. Find the fixed point $p$ of $f$, giving your answer in the form $x+y\\mathrm{i}$.</p>', q.g('f0', a0*z+b0, rf'{at} z{signed(sp.re(b0))}{signed(sp.im(b0)) if abs(sp.im(b0)) != 1 else ("+" if sp.im(b0) > 0 else "-")}{i_}')), 3, sub='i').ans('value', p0, cart(p0))
        P.step(rf'$p={at} p{signed(sp.re(b0))}{signed(sp.im(b0)) if abs(sp.im(b0)) != 1 else ("+" if sp.im(b0) > 0 else "-")}{i_}$, so $p=\frac{{{cart(b0)}}}{{{cart(1-a0)}}}$', 'M1A1', (a0*p0+b0, p0)).step(f'$p={cart(p0)}$', 'A1').note('Replace both z and f(z) by p and solve. Use the conjugate of the denominator.')
        P = q.part(T('<p>Show that, for this function, $f(z)-p=§(z-p)$. Hence describe the transformation fully.</p>', q.g('a0', a0, at)), 4, sub='ii').proof()
        P.step(r'$f(z)-p=f(z)-f(p)$', 'M1').step(rf'$={at} z-({at} p)={at}(z-p)$', 'A1').step(r'a rotation about the point that represents $p$', 'A1').step(('through $90^\\circ$ anticlockwise' if a0 == I else 'through $90^\\circ$ clockwise'), 'A1').note('Subtract the equation p = f(p) from f(z). Multiplying by i or −i turns a vector through a right angle.')
        P = q.part(T('<p>Now consider any $a\\neq 1$. Find the fixed point $p$ in terms of $a$ and $b$.</p>'), 2, sub='i').ans('expr', b_/(1-a_), r'\frac{b}{1-a}').step('$p=ap+b$', 'M1').step(r'$p=\frac{b}{1-a}$', 'A1').note('Collect the terms in p on one side.')
        P = q.part(T('<p>Let $z_0$ be any complex number and let $z_{n+1}=f(z_n)$ for $n\\geq 0$. Use mathematical induction to prove that $z_n=p+a^n\\left(z_0-p\\right)$ for all $n\\in\\mathbb{N}$.</p>'), 6, sub='ii').proof()
        P.step('$n=0$: $p+a^0\\left(z_0-p\\right)=z_0$, so the statement is true', 'A1').step('assume that $z_k=p+a^k\\left(z_0-p\\right)$ for some $k\\in\\mathbb{N}$', 'M1').step('$z_{k+1}=a\\left(p+a^k\\left(z_0-p\\right)\\right)+b$', 'M1').step('$=ap+b+a^{k+1}\\left(z_0-p\\right)$', 'A1').step('$=p+a^{k+1}\\left(z_0-p\\right)$, because $ap+b=p$', 'A1').step('true for $n=0$, and if it is true for $n=k$ then it is true for $n=k+1$, so it is true for all $n\\in\\mathbb{N}$', 'R1').note('The natural numbers start at 0 in IB notation. In the last step, use the equation of the fixed point.')
        P = q.part(T('<p>Given that $|a|=1$ and $z_0\\neq p$, explain why all the points that represent $z_0,\\,z_1,\\,z_2,\\,\\ldots$ lie on one circle, and state its centre.</p>'), 2, sub='iii').proof().step(r'$|z_n-p|=|a|^n\,|z_0-p|=|z_0-p|$, which is constant', 'R1').step('the centre is the point that represents $p$', 'A1').note('Find the distance of each point from p.')
        N = r.choice([v for v in range(8, 31) if not sp.isprime(v)])
        kk = r.choice([v for v in range(2, N//2) if 1 < sp.igcd(v, N)])
        fq = R(2*kk, N)
        an = rf'\cos{tx(fq*sp.pi)}+{i_}\sin{tx(fq*sp.pi)}'
        M = N//int(sp.igcd(kk, N))
        need(M > 3)
        P = q.part(T('<p>Given that $a=§$, find the least positive integer $n$ for which $z_n=z_0$ for every value of $z_0$.</p>', q.g('a1', sp.cos(fq*sp.pi, evaluate=False)+I*sp.sin(fq*sp.pi, evaluate=False), an)), 3, sub='iv').ans('value', sp.Integer(M), f'n={M}')
        P.step('$a^n=1$', 'M1').step(rf'${tx(fq)}n$ must be an even integer', 'M1').step(f'$n={M}$', 'A1').note('Use De Moivre’s theorem. The total angle must be a whole number of full turns.')
        P = q.part(T(r'<p>Let $c\in\mathbb{C}$. The function $g$ represents a rotation through the angle $\beta$ anticlockwise about the point that represents $c$. Explain why $g(z)=\mathrm{e}^{\mathrm{i}\beta}(z-c)+c$.</p>'), 2, sub='i').proof().step(r'$z-c$ represents the vector from the centre to the point, and multiplying it by $\mathrm{e}^{\mathrm{i}\beta}$ turns it through $\beta$', 'R1').step('adding $c$ gives the position measured from the origin', 'R1').note('Work with the vector from the centre of rotation, not with the position from the origin.')
        j, k = r.choice([(1, 1), (1, 2), (2, 1), (2, 3), (3, 2), (3, 3)])
        c0 = r.int(-6, 6, avoid=(0,)) + r.int(-5, 5, avoid=(0,))*I
        A1, B1 = I**j, I**k
        AA, BB = sp.expand(A1*B1), sp.expand(c0*(1-B1))
        ctr = sp.expand_complex(BB/(1-AA))
        hs = {1: r'\frac{\pi}{2}', 2: r'\pi', 3: r'\frac{3\pi}{2}'}
        nm = {1: i_, 2: '-1', 3: '-' + i_}
        tot = (j+k) % 4
        need(ctr != 0 and sp.re(ctr) != 0 and sp.im(ctr) != 0)
        P = q.part(T(r'<p>A point is rotated through $§$ anticlockwise about the origin. The image is then rotated through $§$ anticlockwise about the point that represents $§$. The result is the same as a single rotation.</p><p>Find the anticlockwise angle $\gamma$ of this rotation, where $0<\gamma<2\pi$, and find the complex number that represents its centre.</p>', q.g('h1', R(j, 2)*sp.pi, hs[j]), q.g('h2', R(k, 2)*sp.pi, hs[k]), q.g('c0', c0, cart(c0))), 5, sub='ii')
        P.ans('value', R(tot, 2)*sp.pi, hs[tot], names=('angle',)).ans('value', ctr, cart(ctr), names=('centre',))
        c1 = rf'\left({cart(c0)}\right)'
        P.step(rf'the images are $\left({nm[j]}\right)z$ and then $\left({nm[k]}\right)\left(\left({nm[j]}\right)z-{c1}\right)+{c1}$', 'M1A1').step(rf'$=\left({nm[tot]}\right)z+{br(BB)}$', 'A1', (sp.expand(B1*(A1*z-c0)+c0), sp.expand(AA*z+BB))).step(rf'the angle is ${hs[tot]}$', 'A1').step(rf'the centre is $\frac{{{cart(BB)}}}{{{cart(1-AA)}}}={cart(ctr)}$', 'A1', (BB/(1-AA), ctr)).note('Write each rotation as a function and apply them in order. Then find the fixed point with your formula.')
        P = q.part(T(r'<p>In general, a rotation through $\alpha$ anticlockwise about the origin is followed by a rotation through $\beta$ anticlockwise about the point that represents $c$, where $c\neq 0$, $0<\alpha,\,\beta<2\pi$ and $\alpha+\beta=2\pi$. Show that the result is a translation.</p>'), 3, sub='iii').proof().step(r'$\mathrm{e}^{\mathrm{i}\beta}\left(\mathrm{e}^{\mathrm{i}\alpha}z-c\right)+c=\mathrm{e}^{\mathrm{i}(\alpha+\beta)}z+c\left(1-\mathrm{e}^{\mathrm{i}\beta}\right)$', 'M1').step(r'$\mathrm{e}^{2\pi\mathrm{i}}=1$, so the image of $z$ is $z+c\left(1-\mathrm{e}^{\mathrm{i}\beta}\right)$', 'A1').step(r'the same number is added to every $z$, so this is a translation (and it is not zero, since $\mathrm{e}^{\mathrm{i}\beta}\neq 1$)', 'R1').note('The coefficient of z becomes 1, so there is no fixed point.')
    else:
        q.stem = (aim('shapes that are drawn on the sides of quadrilaterals and triangles')
                  + T('<p>The vertices $A$, $B$, $C$ and $D$ of a convex quadrilateral are in anticlockwise order. They represent the complex numbers $a$, $b$, $c$ and $d$ in the Argand diagram. Squares are drawn outside the quadrilateral on the sides $[AB]$, $[BC]$, $[CD]$ and $[DA]$. Their centres are $P$, $Q$, $R$ and $S$, and these represent $p$, $q$, $r$ and $s$.</p>') + '{FIG}')
        va, vb, vc, vd = [complex(*v) for v in ((-1.6, -1.2), (2.2, -1.5), (1.7, 1.2), (-1, 1.6))]
        ce = lambda a, b: (a+b)/2 + 1j*(a-b)/2
        pt = lambda v: (v.real, v.imag)
        pl = Plane(300, 270)
        vs = [va, vb, vc, vd]
        for k in range(4):
            a, b = vs[k], vs[(k+1) % 4]
            o = 1j*(a-b)
            pl.seg(pt(a), pt(b)).seg(pt(a), pt(a+o)).seg(pt(a+o), pt(b+o)).seg(pt(b+o), pt(b)).dot(pt(ce(a, b))).text(pt(ce(a, b)), 'PQRS'[k], [0, 12, 13, -12][k], [17, 4, 4, 4][k])
            pl.text(pt(a), 'ABCD'[k], [15, -15, -14, 12][k], [-9, -9, 17, 18][k])
        q.figure = pl.svg()
        A = -r.int(1, 5) - r.int(1, 5)*I
        B = r.int(1, 6) - r.int(1, 5)*I
        C = r.int(1, 6) + r.int(1, 6)*I
        D = -r.int(1, 5) + r.int(1, 6)*I
        nv = [A, B, C, D]
        cr = lambda u, v: sp.re(u)*sp.im(v) - sp.im(u)*sp.re(v)
        need(all(cr(nv[(k+1) % 4]-nv[k], nv[(k+2) % 4]-nv[(k+1) % 4]) > 0 for k in range(4)))
        cen = lambda u, v: sp.expand((u+v)/2 + I*(u-v)/2)
        need(len({cen(A, B), cen(B, C), cen(C, D), cen(D, A)}) == 4)
        a, b, c, d = sp.symbols('a b c d')
        P = q.part(T(r'<p>Explain why $p=\dfrac{a+b}{2}+\dfrac{a-b}{2}\,\mathrm{i}$.</p>'), 3, sub='i').proof().step(r'the midpoint of $[AB]$ represents $\frac{a+b}{2}$', 'A1').step(r'the vector from this midpoint to $A$ represents $\frac{a-b}{2}$, and the distance from the midpoint to $P$ has the same length', 'M1').step(r'the vector to $P$ is found by a rotation through $90^\circ$ anticlockwise, which is multiplication by $\mathrm{i}$, because the square is outside the quadrilateral', 'R1').step(AG, 'AG').note('Go to the midpoint of the side first. Then turn half of the side through a right angle.')
        P = q.part(T('<p>Find $p$ when $a=§$ and $b=§$.</p>', q.g('A', A, cart(A)), q.g('B', B, cart(B))), 2, sub='ii').ans('value', cen(A, B), cart(cen(A, B))).step(rf'$\frac{{{cart(A+B) if A+B != 0 else "0"}}}{{2}}+\frac{{{cart(A-B)}}}{{2}}\,{i_}$', 'M1', ((A+B)/2+(A-B)*I/2, cen(A, B))).step(f'$={cart(cen(A, B))}$', 'A1').note('Remember that i squared is −1 when you expand.')
        rp = (c+d-a-b)/2 + I*(c-d-a+b)/2
        P = q.part(T(r'<p>Show that $r-p=\dfrac{1}{2}\left(c+d-a-b\right)+\dfrac{1}{2}\left(b+c-a-d\right)\mathrm{i}$.</p>'), 2, sub='i').proof().step(r'$r=\frac{c+d}{2}+\frac{c-d}{2}\,\mathrm{i}$', 'A1').step(r'$r-p=\frac{c+d-a-b}{2}+\frac{c-d-a+b}{2}\,\mathrm{i}$', 'A1', ((c+d)/2+I*(c-d)/2-(a+b)/2-I*(a-b)/2, rp)).step(AG, 'AG').note('Use the pattern of part (a)(i) for the side from C to D.')
        P = q.part(T('<p>Find a similar expression for $s-q$, and show that $s-q=\\mathrm{i}(r-p)$.</p>'), 4, sub='ii').proof()
        P.step(r'$q=\frac{b+c}{2}+\frac{b-c}{2}\,\mathrm{i}$ and $s=\frac{d+a}{2}+\frac{d-a}{2}\,\mathrm{i}$', 'A1').step(r'$s-q=\frac{1}{2}\left(a+d-b-c\right)+\frac{1}{2}\left(c+d-a-b\right)\mathrm{i}$', 'A1', ((d+a)/2+I*(d-a)/2-(b+c)/2-I*(b-c)/2, (a+d-b-c)/2+I*(c+d-a-b)/2)).step(r'$\mathrm{i}(r-p)=\frac{1}{2}\left(c+d-a-b\right)\mathrm{i}-\frac{1}{2}\left(b+c-a-d\right)$', 'M1A1', (sp.expand(I*rp), sp.expand((a+d-b-c)/2+I*(c+d-a-b)/2))).step(AG, 'AG').note('Multiply the expression in part (b)(i) by i and compare the two results.')
        P = q.part(T('<p>Hence compare the lengths and the directions of the line segments $[PR]$ and $[QS]$.</p>'), 2, sub='iii').proof().step('they have the same length', 'A1').step('they are perpendicular', 'A1').note('Multiplying by i keeps the length and turns the direction through a right angle.')
        ar = sp.Abs(sp.expand(rp.subs({a: A, b: B, c: C, d: D})))**2/2
        ar = sp.nsimplify(ar)
        rpn = sp.expand(rp.subs({a: A, b: B, c: C, d: D}))
        P = q.part(T('<p>Hence find the area of quadrilateral $PQRS$ when $a=§$, $b=§$, $c=§$ and $d=§$.</p>', *[q.g(k, v, cart(v)) for k, v in zip('ABCD', nv)]), 4).ans('value', ar)
        P.step(f'$r-p={cart(rpn)}$', 'A1', (sp.expand(cen(C, D)-cen(A, B)), rpn)).step(rf'$PR^2={tx(2*ar)}$', 'A1', (sp.re(rpn)**2+sp.im(rpn)**2, 2*ar)).step(r'the diagonals are perpendicular, so the area is $\frac{1}{2}\times PR\times QS=\frac{1}{2}PR^2$', 'M1').step(f'$={tx(ar)}$', 'A1').note('When the diagonals of a quadrilateral are perpendicular, its area is half the product of the diagonals.')
        w = sp.exp(2*sp.pi*I/3)
        P = q.part(T(r'<p>Let $\omega=\mathrm{e}^{\frac{2\pi}{3}\mathrm{i}}$. Show that $1+\omega+\omega^2=0$.</p>'), 2, sub='i').proof().step(r'$\left(\omega-1\right)\left(\omega^2+\omega+1\right)=\omega^3-1=\mathrm{e}^{2\pi\mathrm{i}}-1=0$', 'M1').step(r'$\omega\neq 1$', 'R1').step(AG, 'AG').note('You can also use the sum of a geometric series, or write each number in the form x + yi.')
        P = q.part(T(r'<p>The complex numbers $u$, $v$ and $w$ are different and satisfy $u+\omega v+\omega^2w=0$. Show that $u-v=\omega^2(v-w)$ and that $u-w=-\omega(v-w)$, and hence that $u$, $v$ and $w$ represent the vertices of an equilateral triangle.</p>'), 4, sub='ii').proof()
        P.step(r'$u-v=-\left(1+\omega\right)v-\omega^2w=\omega^2v-\omega^2w$', 'M1A1').step(r'$u-w=-\omega v-\left(1+\omega^2\right)w=-\omega v+\omega w$', 'A1').step(r'$|\omega|=|\omega^2|=1$, so $|u-v|=|v-w|=|u-w|$ and all three sides are equal', 'R1').step(AG, 'AG').note('Make u the subject and use part (d)(i) to replace the sums. Then compare the moduli.')
        P = q.part(T(r'<p>Now let $A$, $B$ and $C$ be the vertices of a triangle in anticlockwise order, representing $a$, $b$ and $c$. Equilateral triangles are drawn outside the triangle on its three sides. You may use the fact that the centres of the triangles on $[AB]$, $[BC]$ and $[CA]$ represent</p><p>$\displaystyle \dfrac{(1-\omega^2)a+(1-\omega)b}{3},\quad\dfrac{(1-\omega^2)b+(1-\omega)c}{3}\quad\text{and}\quad\dfrac{(1-\omega^2)c+(1-\omega)a}{3}.$</p><p>Given that these three centres are different, show that they are the vertices of an equilateral triangle.</p>'), 5, sub='iii').proof()
        ww = sp.Symbol('w')
        P.step(r'attempt to find $u+\omega v+\omega^2w$, where $u$, $v$ and $w$ are these three numbers in order', 'M1').step(r'coefficient of $a$: $\frac{1}{3}\left(1-\omega^2+\omega^2-\omega^3\right)=0$, because $\omega^3=1$', 'A1', (sp.simplify(sp.expand_complex(1-w**2+w**2*(1-w))), 0)).step(r'coefficient of $b$: $\frac{1}{3}\left(1-\omega+\omega-\omega^3\right)=0$', 'A1').step(r'coefficient of $c$: $\frac{1}{3}\left(\omega-\omega^2+\omega^2-\omega^4\right)=0$, because $\omega^4=\omega$', 'A1').step('by part (d)(ii), the triangle is equilateral', 'R1').step(AG, 'AG').note('Test the condition in part (d)(ii). Collect the terms in a, b and c separately.')


@family('p3.space', 'Distances and volumes in space',
        {'tetrahedra': ['AHL3.16', 'AHL3.13', 'AHL3.12', 'SL3.1', 'AHL3.17'], 'closest_approach': ['AHL3.15', 'AHL3.14', 'AHL3.16', 'AHL3.13', 'SL2.6'], 'distance_to_plane': ['AHL3.17', 'AHL3.18', 'AHL3.14', 'AHL3.13']},
        (3,), '3', {'tetrahedra': 4, 'closest_approach': 5, 'distance_to_plane': 5}, points='ABCDFMNOPQ')
def space(q, r, route):
    sm = lambda lo=-4, hi=4: V(*[r.int(lo, hi) for _ in range(3)])
    if route == 'tetrahedra':
        A, B, C = sm(), sm(), sm()
        cx = A.cross(B)
        tp = cx.dot(C)
        ABC = (B-A).cross(C-A)
        need(3 <= abs(tp) and any(ABC) and all(sum(1 for k in v if k == 0) < 2 for v in (A, B, C)) and max(abs(k) for k in cx) < 30 and cx.dot(cx) > 9)
        q.stem = aim('the volumes and surface areas of tetrahedra') + T(r'<p>The points $A$, $B$ and $C$ have position vectors $\boldsymbol{a}$, $\boldsymbol{b}$ and $\boldsymbol{c}$ relative to the origin $O$. The points $O$, $A$, $B$ and $C$ are not in one plane, so they are the vertices of a tetrahedron. You may use the fact that the volume of a tetrahedron is $\dfrac{1}{3}\times$ area of base $\times$ height.</p>') + '{FIG}'
        o, pa, pb, pc = (0, 0), (3.2, -.7), (4.3, 1.1), (1.7, 3)
        q.figure = Plane(230, 200).seg(o, pa).seg(pa, pb).seg(o, pb, True).seg(o, pc).seg(pa, pc).seg(pb, pc).text(o, 'O', -9, 6).text(pa, 'A', 0, 16).text(pb, 'B', 10, 4).text(pc, 'C', 0, -8).svg()
        P = q.part(T(r'<p>Show that $|\boldsymbol{a}\times\boldsymbol{b}|^2=|\boldsymbol{a}|^2|\boldsymbol{b}|^2-(\boldsymbol{a}\cdot\boldsymbol{b})^2$.</p>'), 3, sub='i').proof().step(r'$|\boldsymbol{a}\times\boldsymbol{b}|=|\boldsymbol{a}||\boldsymbol{b}|\sin\theta$ and $\boldsymbol{a}\cdot\boldsymbol{b}=|\boldsymbol{a}||\boldsymbol{b}|\cos\theta$', 'A1').step(r'$|\boldsymbol{a}|^2|\boldsymbol{b}|^2\sin^2\theta=|\boldsymbol{a}|^2|\boldsymbol{b}|^2\left(1-\cos^2\theta\right)$', 'M1').step(r'$=|\boldsymbol{a}|^2|\boldsymbol{b}|^2-|\boldsymbol{a}|^2|\boldsymbol{b}|^2\cos^2\theta$', 'A1').step(AG, 'AG').note('Write both products with the angle between the vectors.')
        pt = lambda nm, v: q.g(nm, tuple(v), co(v))
        ar = norm(cx)/2
        P = q.part(T('<p>Find the area of triangle $OAB$ for the points $A§$ and $B§$.</p>', pt('A', A), pt('B', B)), 3, sub='ii').ans('value', ar, sf=True).step(rf'$\boldsymbol{{a}}\times\boldsymbol{{b}}={col(cx)}$', 'A1', *[(cx[k], A[(k+1) % 3]*B[(k+2) % 3]-A[(k+2) % 3]*B[(k+1) % 3]) for k in range(3)]).step(rf'$\frac{{1}}{{2}}\sqrt{{{cx.dot(cx)}}}$', 'M1').step(f'$={approx(ar)}$', 'A1').note('The triangle is half of the parallelogram formed by the two position vectors.')
        P = q.part(T(r'<p>Show that the volume of tetrahedron $OABC$ is $\dfrac{1}{6}\left|(\boldsymbol{a}\times\boldsymbol{b})\cdot\boldsymbol{c}\right|$.</p>'), 4, sub='i').proof().step(r'the area of the base $OAB$ is $\frac{1}{2}|\boldsymbol{a}\times\boldsymbol{b}|$', 'A1').step(r'the height is $|\boldsymbol{c}||\cos\varphi|$, where $\varphi$ is the angle between $\boldsymbol{c}$ and $\boldsymbol{a}\times\boldsymbol{b}$, because $\boldsymbol{a}\times\boldsymbol{b}$ is perpendicular to the base', 'M1R1').step(r'volume $=\frac{1}{3}\times\frac{1}{2}|\boldsymbol{a}\times\boldsymbol{b}||\boldsymbol{c}||\cos\varphi|$', 'A1').step(AG, 'AG').note('The height is measured in the direction of the normal to the base, and that direction is given by the vector product.')
        vol = R(abs(tp), 6)
        P = q.part(T('<p>The point $C$ is $§$, and $A$ and $B$ are the points in part (a)(ii). Find the volume of tetrahedron $OABC$.</p>', pt('C', C)), 2, sub='ii').ans('value', vol).step(rf'$\frac{{1}}{{6}}\left|{col(cx)}\cdot{col(C)}\right|$', 'M1').step(f'$={tx(vol)}$', 'A1', (abs(tp)/sp.Integer(6), vol)).note('Use the vector product you have already found.')
        h = abs(F_(tp))/norm(ABC)
        P = q.part(T('<p>Hence find the shortest distance from $O$ to the plane that contains $A$, $B$ and $C$.</p>'), 5, sub='iii').ans('value', h, sf=True)
        P.step(rf'$\overrightarrow{{AB}}={col(B-A)}$ and $\overrightarrow{{AC}}={col(C-A)}$', 'A1').step(rf'$\overrightarrow{{AB}}\times\overrightarrow{{AC}}={col(ABC)}$', 'A1').step(rf'area of $ABC=\frac{{1}}{{2}}\sqrt{{{ABC.dot(ABC)}}}$', 'A1').step(rf'${tx(vol)}=\frac{{1}}{{3}}\times\frac{{1}}{{2}}\sqrt{{{ABC.dot(ABC)}}}\times h$', 'M1', (F_(vol), norm(ABC)*h/6)).step(f'$h={approx(h)}$', 'A1').note('The distance is the height of the same tetrahedron when triangle ABC is the base.')
        p, s, w = sp.symbols('p q r', positive=True)
        P = q.part(T('<p>Now consider the points $A(p,\\,0,\\,0)$, $B(0,\\,q,\\,0)$ and $C(0,\\,0,\\,r)$, where $p,\\,q,\\,r>0$. Show that the area of triangle $ABC$ is $\\dfrac{1}{2}\\sqrt{p^2q^2+q^2r^2+r^2p^2}$.</p>'), 4, sub='i').proof()
        P.step(r'$\overrightarrow{AB}=\begin{pmatrix}-p\\q\\0\end{pmatrix}$ and $\overrightarrow{AC}=\begin{pmatrix}-p\\0\\r\end{pmatrix}$', 'A1').step(r'attempt to find the vector product of these vectors', 'M1').step(r'$\overrightarrow{AB}\times\overrightarrow{AC}=\begin{pmatrix}qr\\pr\\pq\end{pmatrix}$', 'A1', (V(-p, s, 0).cross(V(-p, 0, w))[0], s*w), (V(-p, s, 0).cross(V(-p, 0, w))[1], p*w), (V(-p, s, 0).cross(V(-p, 0, w))[2], p*s)).step(r'area $=\frac{1}{2}\sqrt{q^2r^2+p^2r^2+p^2q^2}$', 'A1').step(AG, 'AG').note('Use two sides of the triangle that start at the same vertex.')
        P = q.part(T('<p>Hence show that the square of the area of triangle $ABC$ is the sum of the squares of the areas of the other three faces.</p>'), 3, sub='ii').proof().step(r'the areas of the other faces are $\frac{pq}{2}$, $\frac{qr}{2}$ and $\frac{rp}{2}$', 'A1').step(r'$\frac{p^2q^2}{4}+\frac{q^2r^2}{4}+\frac{r^2p^2}{4}=\left(\frac{1}{2}\sqrt{p^2q^2+q^2r^2+r^2p^2}\right)^2$', 'M1A1', (((p*s)**2+(s*w)**2+(w*p)**2)/4, (sp.sqrt(p**2*s**2+s**2*w**2+w**2*p**2)/2)**2)).step(AG, 'AG').note('The other faces are right-angled triangles. This is like Pythagoras’ theorem in three dimensions.')
        P = q.part(T('<p>Let $h$ be the distance from $O$ to the plane that contains $A$, $B$ and $C$. Show that $\\dfrac{1}{h^2}=\\dfrac{1}{p^2}+\\dfrac{1}{q^2}+\\dfrac{1}{r^2}$.</p>'), 3, sub='iii').proof().step(r'volume $=\frac{pqr}{6}=\frac{1}{3}\times\frac{1}{2}\sqrt{p^2q^2+q^2r^2+r^2p^2}\times h$', 'M1').step(r'$\frac{1}{h^2}=\frac{p^2q^2+q^2r^2+r^2p^2}{p^2q^2r^2}$', 'A1A1', ((p**2*s**2+s**2*w**2+w**2*p**2)/(p*s*w)**2, 1/p**2+1/s**2+1/w**2)).step(AG, 'AG').note('Write the volume in two ways, with two different bases.')
        L = [r.int(3, 20) for _ in range(3)]
        need(len(set(L)) == 3)
        vv = mp.sqrt(8*L[0]*L[1]*L[2])/6
        P = q.part(T('<p>The three right-angled faces of such a tetrahedron have areas $§$, $§$ and $§$. Find its volume.</p>', *[q.g(f'L{k}', v) for k, v in enumerate(L)]), 3, sub='iv').ans('value', vv, sf=True)
        P.step(rf'$pq={2*L[0]}$, $qr={2*L[1]}$ and $rp={2*L[2]}$', 'A1').step(rf'attempt to multiply: $\left(pqr\right)^2={8*L[0]*L[1]*L[2]}$', 'M1').step(rf'volume $=\frac{{1}}{{6}}\sqrt{{{8*L[0]*L[1]*L[2]}}}={approx(vv)}$', 'A1').note('Multiply the three equations together. You do not need to find p, q and r separately.')
    elif route == 'closest_approach':
        A, B, u, v = sm(-9, 9), sm(-9, 9), sm(-3, 3), sm(-3, 3)
        n = u.cross(v)
        D = B - A
        need(u[0]*v[1] != u[1]*v[0] and all(sum(1 for k in w if k == 0) < 2 for w in (A, B, u, v)) and 0 < n.dot(n) <= 300 and abs(D.dot(n)) >= 4)
        g, w = D, v-u
        t0 = -R(g.dot(w), w.dot(w))
        need(1 < t0 < 20)
        sd, md = abs(F_(D.dot(n)))/norm(n), norm(g+t0*w)
        need(md > sd*1.1 and sd > .5)
        la, mu = sp.symbols('lambda mu')
        eqs = [A[k]+la*u[k]-B[k]-mu*v[k] for k in range(3)]
        pr = (0, 1, 2)
        so = sp.solve([eqs[pr[0]], eqs[pr[1]]], [la, mu])
        row = lambda k: lin([(A[k], ''), (u[k], r'\lambda')]) + '=' + lin([(B[k], ''), (v[k], r'\mu')])
        need(all(any((A[k], u[k])) and any((B[k], v[k])) for k in range(3)) and max(so[la].q, so[mu].q) < 20)
        vec = lambda nm, a: q.g(nm, tuple(a), col(a))
        q.stem = (aim('the shortest distance between two lines, and the shortest distance between two moving objects')
                  + T(r'<p>Line $l_1$ has equation $\boldsymbol{r}=\boldsymbol{a}+\lambda\boldsymbol{u}$ and line $l_2$ has equation $\boldsymbol{r}=\boldsymbol{b}+\mu\boldsymbol{v}$, where $\lambda,\,\mu\in\mathbb{R}$. In parts (a), (b)(iii), (c) and (d),</p><p>$\displaystyle \boldsymbol{a}=§,\quad\boldsymbol{u}=§,\quad\boldsymbol{b}=§\quad\text{and}\quad\boldsymbol{v}=§.$</p>', vec('A', A), vec('u', u), vec('B', B), vec('v', v)))
        P = q.part(T('<p>Show that $l_1$ and $l_2$ are skew.</p>'), 5, sub='i').proof()
        P.step(r'$\boldsymbol{u}$ is not a multiple of $\boldsymbol{v}$, so the lines are not parallel', 'R1').step(f'${row(pr[0])}$ and ${row(pr[1])}$', 'M1').step(rf'$\lambda={tx(so[la])}$ and $\mu={tx(so[mu])}$', 'A1', (A[pr[0]]+so[la]*u[pr[0]], B[pr[0]]+so[mu]*v[pr[0]]), (A[pr[1]]+so[la]*u[pr[1]], B[pr[1]]+so[mu]*v[pr[1]]))
        k = pr[2]
        P.step(rf'the remaining coordinates are ${tx(A[k]+so[la]*u[k])}$ and ${tx(B[k]+so[mu]*v[k])}$', 'A1').step('these are different, so the lines do not meet and they are skew', 'R1').note('Show two things: the lines are not parallel, and they do not intersect.')
        P = q.part(T(r'<p>Find $\boldsymbol{u}\times\boldsymbol{v}$.</p>'), 2, sub='ii').ans('tuple', tuple(n), col(n)).step(rf'${col(n)}$', 'A2', *[(n[k], u[(k+1) % 3]*v[(k+2) % 3]-u[(k+2) % 3]*v[(k+1) % 3]) for k in range(3)]).step('<i>Award <b>A1</b> if two of the three components are correct.</i>').note('Check your answer: its scalar product with each vector must be zero.')
        P = q.part(T(r'<p>Consider any two skew lines $l_1$ and $l_2$. The points $P$ on $l_1$ and $Q$ on $l_2$ are such that $(PQ)$ is perpendicular to both lines. Show that $PQ=\dfrac{\left|(\boldsymbol{b}-\boldsymbol{a})\cdot(\boldsymbol{u}\times\boldsymbol{v})\right|}{|\boldsymbol{u}\times\boldsymbol{v}|}$.</p>'), 5, sub='i').proof()
        P.step(r'$\overrightarrow{PQ}=\boldsymbol{b}-\boldsymbol{a}+\mu\boldsymbol{v}-\lambda\boldsymbol{u}$', 'A1').step(r'attempt to use the scalar product with $\boldsymbol{u}\times\boldsymbol{v}$', 'M1').step(r'$\boldsymbol{u}$ and $\boldsymbol{v}$ are perpendicular to $\boldsymbol{u}\times\boldsymbol{v}$, so $\overrightarrow{PQ}\cdot(\boldsymbol{u}\times\boldsymbol{v})=(\boldsymbol{b}-\boldsymbol{a})\cdot(\boldsymbol{u}\times\boldsymbol{v})$', 'A1').step(r'$\overrightarrow{PQ}$ is parallel to $\boldsymbol{u}\times\boldsymbol{v}$, so $\left|\overrightarrow{PQ}\cdot(\boldsymbol{u}\times\boldsymbol{v})\right|=PQ\,|\boldsymbol{u}\times\boldsymbol{v}|$', 'R1A1').step(AG, 'AG').note('Write the vector from P to Q with the two parameters. The scalar product removes both of them.')
        P = q.part(T('<p>Let $M$ be any point on $l_1$ and let $N$ be any point on $l_2$. Explain why $MN\\geq PQ$.</p>'), 3, sub='ii').proof()
        P.step(r'in the same way, $\overrightarrow{MN}\cdot(\boldsymbol{u}\times\boldsymbol{v})=(\boldsymbol{b}-\boldsymbol{a})\cdot(\boldsymbol{u}\times\boldsymbol{v})$', 'M1').step(r'so $MN\,|\boldsymbol{u}\times\boldsymbol{v}||\cos\theta|=PQ\,|\boldsymbol{u}\times\boldsymbol{v}|$, where $\theta$ is the angle between $\overrightarrow{MN}$ and $\boldsymbol{u}\times\boldsymbol{v}$', 'A1').step(r'$|\cos\theta|\leq 1$, so $MN\geq PQ$', 'R1').note('The first three steps of part (b)(i) are true for any two points on the lines. Only the angle changes.')
        P = q.part(T('<p>Find the shortest distance between $l_1$ and $l_2$ for the given vectors.</p>'), 3, sub='iii').ans('value', sd, sf=True).step(rf'$\boldsymbol{{b}}-\boldsymbol{{a}}={col(D)}$', 'A1').step(rf'$\frac{{{abs(D.dot(n))}}}{{\sqrt{{{n.dot(n)}}}}}$', 'M1').step(f'$={approx(sd)}$', 'A1').note('Substitute into the formula in part (b)(i).')
        P = q.part(T(r'<p>Two drones fly with constant velocity. At time $t$ seconds, where $t\geq 0$, their position vectors, in metres, are $\boldsymbol{a}+t\boldsymbol{u}$ and $\boldsymbol{b}+t\boldsymbol{v}$, with the given vectors. Find the value of $t$ when the drones are closest to each other.</p>'), 4, sub='i').ans('value', t0, f't={tx(t0)}')
        t = sp.Symbol('t')
        q2, q1, q0 = w.dot(w), 2*g.dot(w), g.dot(g)
        P.step(rf'the vector between them is ${col(g)}+t{col(w)}$', 'A1').step(rf'(distance)$^2={lin([(q2, "t^2"), (q1, "t"), (q0, "")])}$', 'M1A1', (sum((g[k]+t*w[k])**2 for k in range(3)), q2*t**2+q1*t+q0)).step(f'$t={tx(t0)}$', 'A1').note('Use the same time for both drones. The square of the distance is a quadratic, so find its vertex.', 'Grapher → Calculate → Minimum.')
        P = q.part(T('<p>Find the shortest distance between the drones, and explain why it is greater than your answer to part (b)(iii).</p>'), 3, sub='ii').ans('value', md, sf=True).step(rf'$\sqrt{{{tx(q2*t0**2+q1*t0+q0)}}}={approx(md)}$ m', 'M1A1', (F_(q2*t0**2+q1*t0+q0), md**2)).step('the drones pass through the closest points of the two lines at different times', 'R1').note('The parameters λ and μ can be different, but both drones have the same time t.')
        i0 = r.choice([0, 1, 2])
        k_ = sp.Symbol('k')
        vk = V(*[k_ if i == i0 else v[i] for i in range(3)])
        e = sp.expand(D.dot(u.cross(vk)))
        need(e.coeff(k_, 1) != 0)
        k0 = -R(e.coeff(k_, 0), e.coeff(k_, 1))
        vn = V(*[c.subs(k_, k0) for c in vk])
        need(k0.q <= 6 and abs(k0) < 40 and any(u.cross(vn)) and k0 != v[i0])
        P = q.part(T(r'<p>Line $l_3$ has equation $\boldsymbol{r}=\boldsymbol{b}+\mu§$, where $k\in\mathbb{R}$. Find the value of $k$ for which $l_1$ and $l_3$ intersect.</p>', q.g('vk', tuple(vk), col(vk))), 4).ans('value', k0, f'k={tx(k0)}')
        cv = u.cross(vk).applyfunc(sp.expand)
        P.step(r'the distance is $0$, so $(\boldsymbol{b}-\boldsymbol{a})\cdot(\boldsymbol{u}\times\boldsymbol{v})=0$ with the new direction', 'M1').step(r'attempt to find this product in terms of $k$', 'M1').step(f'${tx(e)}=0$', 'A1', (D.dot(cv), e)).step(f'$k={tx(k0)}$', 'A1').note('Two lines that are not parallel meet when the distance between them is zero. You can also solve the three equations for the coordinates.')
    else:
        n = V(r.int(1, 4), r.int(-4, 4, avoid=(0,)), r.int(-4, 4, avoid=(0,)))
        Fo, m = sm(-5, 5), r.choice([-3, -2, -1, 1, 2, 3])
        Q = Fo + m*n
        d = n.dot(Fo)
        need(d != 0 and max(map(abs, Q)) <= 14 and sp.gcd_list(list(n)) == 1 and any(Fo))
        ax_ = plane(n)
        q.stem = aim('distances from points to planes, and spheres that touch planes') + T('<p>A sphere with centre $C$ and radius $\\rho$ is the set of all points in space at a distance $\\rho$ from $C$. A plane touches a sphere if they have exactly one point in common.</p>')
        nn = n.dot(n)
        P = q.part(T(r'<p>The plane $\Pi$ has equation $§=§$. The point $F$ is the foot of the perpendicular from $Q§$ to $\Pi$. Find the coordinates of $F$.</p>', q.g('n', n.dot(V(x, y, z)), ax_), q.g('d', d), q.g('Q', tuple(Q), co(Q))), 4, sub='i').ans('tuple', tuple(Fo), co(Fo))
        P.step(rf'$\boldsymbol{{r}}={col(Q)}+\lambda{col(n)}$', 'A1').step(rf'substitutes into the equation of $\Pi$: ${n.dot(Q)}{signed(nn)}\lambda={d}$', 'M1', (n.dot(Q)-m*nn, d)).step(rf'$\lambda={-m}$', 'A1').step(f'$F{co(Fo)}$', 'A1').note('Go from Q in the direction of the normal vector until you reach the plane.')
        P = q.part(T(r'<p>Show that the distance from the point $(x_0,\,y_0,\,z_0)$ to the plane $ax+by+cz=d$ is $\dfrac{|ax_0+by_0+cz_0-d|}{\sqrt{a^2+b^2+c^2}}$.</p>'), 5, sub='ii').proof()
        P.step(r'the foot of the perpendicular is $\left(x_0+\lambda a,\,y_0+\lambda b,\,z_0+\lambda c\right)$', 'M1').step(r'$ax_0+by_0+cz_0+\lambda\left(a^2+b^2+c^2\right)=d$', 'A1').step(r'$\lambda=\frac{d-\left(ax_0+by_0+cz_0\right)}{a^2+b^2+c^2}$', 'A1').step(r'the distance is $|\lambda|\sqrt{a^2+b^2+c^2}$', 'M1').step(r'$=\frac{|ax_0+by_0+cz_0-d|}{a^2+b^2+c^2}\sqrt{a^2+b^2+c^2}$', 'A1').step(AG, 'AG').note('Repeat part (a)(i) with letters. The distance is the parameter multiplied by the length of the normal vector.')
        Rr = r.int(3, 16)
        dist = abs(m)*norm(n)
        need(1.15*dist < Rr < 4*dist)
        cr2 = Rr*Rr - m*m*nn
        P = q.part(T(r'<p>The sphere with centre $Q$ and radius $§$ meets $\Pi$ in a circle. Find the radius of this circle.</p>', q.g('R', Rr)), 3, sub='iii').ans('value', mp.sqrt(cr2), sf=True).step(rf'$QF=\sqrt{{{m*m*nn}}}$', 'A1', (m*m*nn, (Q-Fo).dot(Q-Fo))).step(rf'$\sqrt{{{Rr}^2-{m*m*nn}}}$', 'M1', (Rr*Rr-m*m*nn, cr2)).step(f'$={approx(mp.sqrt(cr2))}$', 'A1').note('Draw a right-angled triangle with the radius of the sphere as its hypotenuse.')
        n1, n2 = r.sample([V(1, 2, 2), V(2, 1, -2), V(2, -1, 2), V(1, -2, 2), V(2, 2, 1), V(2, 1, 2), V(1, 2, -2), V(2, -2, 1), V(2, 2, -1), V(1, -2, -2), V(2, -1, -2), V(2, -2, -1)], 2)
        need(any(n1.cross(n2)))
        kk = r.int(3, 20)
        dv, sv = n1-n2, n1+n2
        s0 = sp.gcd_list(list(sv)+[2*kk])
        dv, sv, k2 = prim(dv), sv/s0, 2*kk/s0
        dv = dv if next(c for c in dv if c) > 0 else -dv
        P = q.part(T('<p>The planes $\\Pi_1$ and $\\Pi_2$ have equations $§=§$ and $§=§$. Show that all points that are at the same distance from $\\Pi_1$ and $\\Pi_2$ lie in one of two planes, and find the equations of these planes.</p>', q.g('n1', n1.dot(V(x, y, z)), plane(n1)), q.g('kk', kk), q.g('n2', n2.dot(V(x, y, z)), plane(n2)), q.g('kk', kk)), 5, sub='i')
        P.ans('eqn', dv.dot(V(x, y, z)), plane(dv)+'=0', names=('plane that contains O',)).ans('eqn', sv.dot(V(x, y, z))-k2, f'{plane(sv)}={k2}', names=('other plane',))
        P.step(rf'$\frac{{|{plane(n1)}-{kk}|}}{{3}}=\frac{{|{plane(n2)}-{kk}|}}{{3}}$', 'M1A1').step(rf'${plane(n1)}-{kk}=\pm\left({plane(n2)}-{kk}\right)$', 'M1').step(f'${plane(dv)}=0$', 'A1').step(f'${plane(sv)}={k2}$', 'A1').note('Use the distance formula for both planes. Two numbers with equal modulus are equal, or one is minus the other.')
        P = q.part(T(r'<p>Two planes have normal vectors $\boldsymbol{m}$ and $\boldsymbol{n}$, where $|\boldsymbol{m}|=|\boldsymbol{n}|$ and the planes are not parallel. The two planes of points at equal distances from them have normal vectors $\boldsymbol{m}-\boldsymbol{n}$ and $\boldsymbol{m}+\boldsymbol{n}$. Show that these two planes are perpendicular.</p>'), 3, sub='ii').proof().step(r'$(\boldsymbol{m}-\boldsymbol{n})\cdot(\boldsymbol{m}+\boldsymbol{n})=\boldsymbol{m}\cdot\boldsymbol{m}-\boldsymbol{n}\cdot\boldsymbol{n}$', 'M1').step(r'$=|\boldsymbol{m}|^2-|\boldsymbol{n}|^2=0$', 'A1').step('the normal vectors are perpendicular, so the planes are perpendicular', 'R1').step(AG, 'AG').note('Expand the scalar product. The two middle terms cancel.')
        P = q.part(T('<p>Let $a,\\,b,\\,c,\\,d>0$. A tetrahedron is enclosed by the planes $x=0$, $y=0$, $z=0$ and $ax+by+cz=d$. A sphere inside the tetrahedron touches all four of its faces. Explain why the centre of the sphere is $(\\rho,\\,\\rho,\\,\\rho)$, where $\\rho$ is its radius.</p>'), 2, sub='i').proof().step('the distance from the centre to each face is equal to the radius', 'R1').step('the distances to the planes $x=0$, $y=0$ and $z=0$ are the coordinates of the centre, which are positive inside the tetrahedron', 'R1').note('What is the distance from a point to the plane x = 0?')
        P = q.part(T(r'<p>Show that $\rho=\dfrac{d}{a+b+c+\sqrt{a^2+b^2+c^2}}$.</p>'), 5, sub='ii').proof()
        P.step(r'$\frac{|a\rho+b\rho+c\rho-d|}{\sqrt{a^2+b^2+c^2}}=\rho$', 'M1A1').step(r'the centre is on the same side of the plane as the origin, so $a\rho+b\rho+c\rho<d$', 'R1').step(r'$d-\left(a+b+c\right)\rho=\rho\sqrt{a^2+b^2+c^2}$', 'A1').step(r'$\rho\left(a+b+c+\sqrt{a^2+b^2+c^2}\right)=d$', 'A1').step(AG, 'AG').note('Use the distance formula with the centre. Give a reason for the sign when you remove the modulus.')
        e = [r.int(1, 6) for _ in range(3)]
        dd = r.int(6, 40)
        need(len(set(e)) >= 2 and sp.gcd_list(e+[dd]) == 1)
        rr = dd/(sum(e)+mp.sqrt(sum(k*k for k in e)))
        P = q.part(T('<p>Find the radius of the sphere inside the tetrahedron enclosed by $x=0$, $y=0$, $z=0$ and $§=§$.</p>', q.g('e', e[0]*x+e[1]*y+e[2]*z, plane(e)), q.g('dd', dd)), 2, sub='iii').ans('value', rr, sf=True).step(rf'$\frac{{{dd}}}{{{sum(e)}+\sqrt{{{sum(k*k for k in e)}}}}}$', 'M1').step(f'$={approx(rr)}$', 'A1').note('Substitute the four numbers into the formula.')


@family('p3.chance_models', 'Models for chance',
        {'largest_value': ['AHL4.14', 'SL4.6', 'AHL5.16', 'SL1.5'], 'shared_birthdays': ['SL4.6', 'SL5.8', 'AHL1.10', 'SL1.7', 'SL4.7'], 'spin_again': ['SL4.7', 'AHL4.14', 'AHL1.15', 'SL1.3']},
        (3,), '3', {'largest_value': 5, 'shared_birthdays': 4, 'spin_again': 5}, points='')
def chance_models(q, r, route):
    if route == 'largest_value':
        q.stem = aim('the largest of several random numbers, and use it to estimate an unknown limit') + T(r'<p>A computer chooses $n$ numbers independently, where $n\geq 1$. Each number $X$ is equally likely to be anywhere between $0$ and $1$, so $\mathrm{P}(X\leq x)=x$ for $0\leq x\leq 1$. Let $M$ be the largest of the $n$ numbers.</p>')
        P = q.part(T(r'<p>Show that $\mathrm{P}(M\leq x)=x^n$ for $0\leq x\leq 1$.</p>'), 2, sub='i').proof().step('the largest number is at most $x$ when all $n$ numbers are at most $x$', 'R1').step(r'the numbers are independent, so the probability is $x\times x\times\ldots\times x$', 'A1').step(AG, 'AG').note('Say what must be true for every number. Then use independence.')
        P = q.part(T('<p>Write down the probability density function of $M$ for $0\\leq x\\leq 1$.</p>'), 1, sub='ii').ans('expr', n_*x**(n_-1), 'nx^{n-1}').step('$nx^{n-1}$', 'A1', (sp.diff(x**n_, x), n_*x**(n_-1))).note('Differentiate the probability in part (a)(i).')
        P = q.part(T(r'<p>Show that $\mathrm{E}(M)=\dfrac{n}{n+1}$.</p>'), 2, sub='iii').proof().step(r'$\int_0^1 x\times nx^{n-1}\,\mathrm{d}x$', 'M1').step(r'$=\left[\frac{nx^{n+1}}{n+1}\right]_0^1$', 'A1', (sp.diff(n_*x**(n_+1)/(n_+1), x), n_*x**n_)).step(AG, 'AG').note('Multiply the density by x and integrate.')
        P = q.part(T(r'<p>Show that $\mathrm{Var}(M)=\dfrac{n}{(n+1)^2(n+2)}$.</p>'), 4, sub='iv').proof().step(r'$\mathrm{E}(M^2)=\int_0^1 nx^{n+1}\,\mathrm{d}x=\frac{n}{n+2}$', 'M1A1').step(r'$\frac{n}{n+2}-\left(\frac{n}{n+1}\right)^2$', 'M1').step(r'$=\frac{n\left(n+1\right)^2-n^2\left(n+2\right)}{\left(n+1\right)^2\left(n+2\right)}$', 'A1', (n_/(n_+2)-(n_/(n_+1))**2, (n_*(n_+1)**2-n_**2*(n_+2))/((n_+1)**2*(n_+2))), ((n_*(n_+1)**2-n_**2*(n_+2))/((n_+1)**2*(n_+2)), n_/((n_+1)**2*(n_+2)))).step(AG, 'AG').note('Use E(M²) − (E(M))². Almost everything in the numerator cancels.')
        c, p = r.choice(['0.9', '0.95', '0.8', '0.85', '0.98', '0.99']), r.choice(['0.9', '0.95', '0.99', '0.75', '0.8', '0.5'])
        nn = mp.log(1-mp.mpf(p))/mp.log(mp.mpf(c))
        N = int(mp.ceil(nn))
        need(.01 < nn-mp.floor(nn) < .99)
        P = q.part(T(r'<p>Find the least value of $n$ for which $\mathrm{P}(M>§)>§$.</p>', q.g('c', c), q.g('p', p)), 3, sub='v').ans('value', sp.Integer(N), f'n={N}').step(f'$1-{c}^n>{p}$', 'M1').step(f'$n>{dots(nn)}$', 'A1', (mp.mpf(c)**nn, 1-mp.mpf(p))).step(f'$n={N}$', 'A1').note('Use the complement. The answer must be a whole number, so round up.')
        P = q.part(T(r'<p>Let $W$ be the smallest of the $n$ numbers. Show that $\mathrm{P}(W\leq x)=1-(1-x)^n$ for $0\leq x\leq 1$.</p>'), 2, sub='i').proof().step('the smallest number is greater than $x$ when all $n$ numbers are greater than $x$', 'M1').step(r'$\mathrm{P}(W>x)=\left(1-x\right)^n$', 'A1').step(AG, 'AG').note('Find the probability that the smallest number is greater than x.')
        P = q.part(T('<p>Hence, or by using symmetry, find $\\mathrm{E}(W)$ in terms of $n$.</p>'), 3, sub='ii').ans('expr', 1/(n_+1), r'\frac{1}{n+1}').step('attempt to use the fact that $1-X$ has the same distribution as $X$', 'M1').step(r'$\mathrm{E}(W)=1-\mathrm{E}(M)=1-\frac{n}{n+1}$', 'A1', (1-n_/(n_+1), 1/(n_+1))).step(r'$=\frac{1}{n+1}$', 'A1').note('Subtract every number from 1. The smallest number then becomes the largest one.')
        ctx = r.choice(['A machine cuts pieces of wire. The length of each piece, in cm,', 'The time that a passenger waits for a train, in minutes,', 'The distance, in metres, of a dropped ball from a wall'])
        P = q.part(T(f'<p>{ctx} is equally likely to be anywhere between $0$ and an unknown number $k$. In a random sample of $n$ values, the largest value is $L$. Explain why $\\mathrm{{E}}(L)=\\dfrac{{nk}}{{n+1}}$, and hence show that $\\mathrm{{E}}\\left(\\dfrac{{n+1}}{{n}}L\\right)=k$.</p>'), 3, sub='i').proof().step('each value is $k$ times a number from the first model, so $L=kM$', 'R1').step(r'$\mathrm{E}(L)=k\,\mathrm{E}(M)=\frac{nk}{n+1}$', 'A1').step(r'$\frac{n+1}{n}\times\frac{nk}{n+1}=k$', 'A1').step(AG, 'AG').note('Compare the values with the numbers between 0 and 1. Multiplying a variable by k multiplies its mean by k.')
        S_ = sorted(r.sample(range(20, 200), r.choice([5, 6, 7, 8])))
        r.shuffle(S_)
        m = len(S_)
        val = [R(v, 10) for v in S_]
        est = R(m+1, m)*max(val)
        need(max(val) > R(9, 1))
        P = q.part(T('<p>A sample of values is $§$. Use the result in part (c)(i) to estimate $k$.</p>', q.g('S', tuple(val), r',\,'.join(dec(v) if v.q != 1 else f'{int(v)}.0' for v in val))), 2, sub='ii').ans('value', est, tx(est) if est.q == 1 else sf3(F_(est)), sf=True).step(rf'$\frac{{{m+1}}}{{{m}}}\times {float(max(val))}$', 'M1').step(f'$={approx(F_(est))}$', 'A1', (R(m+1, m)*max(val), est)).note('Only the largest value and the size of the sample are needed.')
        P = q.part(T(r'<p>Another way to estimate $k$ is to double the mean of the sample. You may use the fact that this estimate also has expected value $k$, and that its variance is $\dfrac{k^2}{3n}$. Find the variance of $\dfrac{n+1}{n}L$ in terms of $k$ and $n$.</p>'), 3, sub='iii').ans('expr', sp.Symbol('k')**2/(n_*(n_+2)), r'\frac{k^2}{n\left(n+2\right)}').step(r'$\left(\frac{n+1}{n}\right)^2k^2\,\mathrm{Var}(M)$', 'M1').step(r'$=\frac{\left(n+1\right)^2}{n^2}\times\frac{nk^2}{\left(n+1\right)^2\left(n+2\right)}$', 'A1').step(r'$=\frac{k^2}{n\left(n+2\right)}$', 'A1', (((n_+1)/n_)**2*n_/((n_+1)**2*(n_+2)), 1/(n_*(n_+2)))).note('Multiplying a variable by a constant multiplies its variance by the square of the constant.')
        P = q.part(T('<p>Hence explain which way of estimating $k$ is better when $n>1$.</p>'), 2, sub='iv').proof().step(r'both estimates have mean $k$, and $n+2>3$, so $\frac{k^2}{n\left(n+2\right)}<\frac{k^2}{3n}$', 'A1').step('the estimate that uses the largest value is better, because it varies less', 'R1').note('A smaller variance means that the estimate is usually closer to k.')
    elif route == 'shared_birthdays':
        ctx = r.choice([('people in a group', 'was born on one of', 'days', 'birthday'), ('students in a club', 'chooses a secret number from', 'numbers', 'secret number'), ('visitors to a museum', 'gets a ticket with one of', 'designs', 'design')])
        q.stem = aim('how many people are needed before two of them probably have something in common') + T(f'<p>There are $n$ {ctx[0]}, where $n\\geq 2$. Each of them {ctx[1]} $N$ {ctx[2]}. All $N$ {ctx[2]} are equally likely, the results for different people are independent, and $n\\leq N$. There is a <b>match</b> if at least two people have the same {ctx[3]}.</p>')
        n0, N0 = r.int(3, 7), r.int(10, 40)
        pd = sp.Integer(1)
        for k in range(1, n0):
            pd *= R(N0-k, N0)
        P = q.part(T('<p>Find the probability that there is a match when $N=§$ and $n=§$.</p>', q.g('N0', N0), q.g('n0', n0)), 3, sub='i').ans('value', F_(1-pd), sf=True).step(rf'$\frac{{{N0-1}}}{{{N0}}}\times'+(r'\ldots\times' if n0 > 3 else '')+rf'\frac{{{N0-n0+1}}}{{{N0}}}={dots(F_(pd))}$', 'M1').step(rf'attempt to subtract from $1$', 'M1').step(f'$1-{dots(F_(pd))}={approx(F_(1-pd))}$', 'A1').note('Find the probability that all are different. Each new person must avoid the results of the people before.')
        P = q.part(T(r'<p>Show that $\mathrm{P}(\text{no match})=\displaystyle\prod_{j=1}^{n-1}\left(1-\dfrac{j}{N}\right)$, where $\displaystyle\prod$ means that all the brackets are multiplied together.</p>'), 3, sub='ii').proof().step('when $j$ people have different results, the next person must have one of the other $N-j$ results', 'M1').step(r'this has probability $\frac{N-j}{N}=1-\frac{j}{N}$', 'A1').step(r'the first person can have any result, so the probabilities for $j=1,\,2,\,\ldots,\,n-1$ are multiplied', 'R1').step(AG, 'AG').note('Add the people one at a time and find the probability that the next person is different from all the others.')
        N1, p1 = r.choice([100, 150, 200, 250, 300, 365, 400, 500, 600]), r.choice(['0.5', '0.6', '0.7', '0.75', '0.8', '0.9'])
        v, j = mp.mpf(1), 1
        while 1-v <= mp.mpf(p1):
            last = 1-v
            v *= 1-mp.mpf(j)/N1
            j += 1
        need(abs(last-mp.mpf(p1)) > .002 and abs(1-v-mp.mpf(p1)) > .002)
        P = q.part(T('<p>Find the least value of $n$ for which the probability of a match is greater than $§$ when $N=§$.</p>', q.g('p1', p1), q.g('N1', N1)), 3, sub='iii').ans('value', sp.Integer(j), f'n={j}').step('attempt to find the probability for different values of $n$', 'M1').step(f'for ${j-1}$ people it is ${dots(last)}$, and for ${j}$ people it is ${dots(1-v)}$', 'A1').step(f'$n={j}$', 'A1').note('Each probability of no match is the one before multiplied by one more bracket.', 'Sequence: define a recursive sequence, or use the product template in the Toolbox.')
        P = q.part(T(r'<p>Let $g(x)=\mathrm{e}^{-x}+x-1$ for $x\geq 0$. Show that $g$ is an increasing function, and hence that $1-x\leq\mathrm{e}^{-x}$ for $x\geq 0$.</p>'), 4, sub='i').proof().step(r"$g'(x)=1-\mathrm{e}^{-x}$", 'A1', (sp.diff(sp.exp(-x)+x-1, x), 1-sp.exp(-x))).step(r"for $x>0$, $\mathrm{e}^{-x}<1$, so $g'(x)>0$ and $g$ is increasing", 'R1').step(r'$g(0)=0$', 'A1').step(r'so $g(x)\geq 0$ for all $x\geq 0$', 'R1').step(AG, 'AG').note('Find the sign of the derivative. Then use the value of g at the left end of the domain.')
        P = q.part(T(r'<p>Hence show that $\mathrm{P}(\text{no match})\leq\mathrm{e}^{-\dfrac{n(n-1)}{2N}}$.</p>'), 4, sub='ii').proof().step(r'$1-\frac{j}{N}\leq\mathrm{e}^{-\frac{j}{N}}$ for each $j$, and all the brackets are positive', 'M1').step(r'$\mathrm{P}(\text{no match})\leq\mathrm{e}^{-\frac{1}{N}\left(1+2+\ldots+(n-1)\right)}$', 'A1').step(r'$1+2+\ldots+(n-1)=\frac{n\left(n-1\right)}{2}$', 'M1A1').step(AG, 'AG').note('Replace every bracket by a larger exponential. Add the powers with the formula for an arithmetic series.')
        N2, p2 = r.choice([1000, 2000, 5000, 10000, 20000, 50000, 3000, 8000]), r.choice(['0.5', '0.8', '0.9', '0.95', '0.99', '0.6', '0.75'])
        K = 2*N2*mp.log(1/(1-mp.mpf(p2)))
        ns = (1+mp.sqrt(1+4*K))/2
        M = int(mp.ceil(ns))
        need(.02 < ns-mp.floor(ns) < .98)
        P = q.part(T('<p>The result in part (b)(ii) guarantees that the probability of a match is at least $§$ when $n$ is large enough. Find the least value of $n$ for which it guarantees this when $N=§$.</p>', q.g('p2', p2), q.g('N2', N2)), 4, sub='iii').ans('value', sp.Integer(M), f'n={M}')
        P.step(rf'$\mathrm{{e}}^{{-\frac{{n(n-1)}}{{{2*N2}}}}}\leq {dec(1-R(p2))}$', 'M1').step(rf'$n\left(n-1\right)\geq {dots(K)}$', 'A1').step(f'$n\\geq {dots(ns)}$', 'A1', (ns*(ns-1), K)).step(f'$n={M}$', 'A1').note('Make the upper limit for “no match” small enough. Take logarithms and solve a quadratic inequality.')
        P = q.part(T('<p>Explain why the true least value of $n$ for this probability cannot be greater than your answer to part (b)(iii), but could be smaller.</p>'), 2, sub='iv').proof().step(f'for this value of $n$ the probability of a match is at least the required value, so the true least value is not greater', 'R1').step('the true probability of no match is smaller than the exponential, so a smaller group could be enough', 'R1').note('The exponential is an upper limit for the probability of no match, not its exact value.')
        P = q.part(T('<p>Now consider pairs of people. You may use the fact that the expected value of a sum of random variables is the sum of their expected values, even if the variables are not independent. Find, in terms of $n$ and $N$, the expected number of pairs of people who have the same '+ctx[3]+'.</p>'), 3, sub='i').ans('expr', n_*(n_-1)/(2*sp.Symbol('N')), r'\frac{n\left(n-1\right)}{2N}').step(r'there are $\frac{n\left(n-1\right)}{2}$ pairs', 'A1').step(r'each pair has the same result with probability $\frac{1}{N}$', 'A1').step(r'the expected number is $\frac{n\left(n-1\right)}{2N}$', 'A1').note('Give each pair the value 1 if they match and 0 if they do not. Then add the expected values.')
        N3 = r.choice([100, 150, 200, 250, 300, 365, 400, 450, 500, 600, 700, 800])
        ns = (1+mp.sqrt(1+8*N3))/2
        M3 = int(mp.floor(ns))+1
        need(.02 < ns-mp.floor(ns) < .98)
        P = q.part(T('<p>Find the least value of $n$ for which this expected number is greater than $1$ when $N=§$.</p>', q.g('N3', N3)), 3, sub='ii').ans('value', sp.Integer(M3), f'n={M3}').step(rf'$\frac{{n\left(n-1\right)}}{{{2*N3}}}>1$', 'M1').step(f'$n>{dots(ns)}$', 'A1', (ns*(ns-1), 2*N3)).step(f'$n={M3}$', 'A1').note('Solve the quadratic inequality and take the next whole number.')
    else:
        s = r.choice([4, 6, 8, 10, 12, 14, 16, 18, 20])
        q.stem = aim('the best way to play a game in which the player can choose to try again') + T('<p>In a game, a player spins a spinner and can then stop or spin again. There is a fixed limit on the number of spins. The player’s score is the result of the <b>last</b> spin only. The player always chooses so that the expected score is as large as possible.</p>')
        lo = r.int(1, 6)
        hi = lo+s-1
        E1 = R(lo+hi, 2)
        st = lambda e: (R(sum(k for k in range(lo, hi+1) if k > e), s), R(sum(1 for k in range(lo, hi+1) if k <= e), s))
        a2, b2 = st(E1)
        E2 = a2 + b2*E1
        a3, b3 = st(E2)
        E3 = a3 + b3*E2
        need(E2.q != 1)
        P = q.part(T('<p>The spinner in the first game shows the integers from $§$ to $§$, and they are equally likely. Find the expected score if only one spin is allowed.</p>', q.g('lo', lo), q.g('hi', hi)), 1, sub='i').ans('value', E1).step(rf'$\frac{{{lo}+{hi}}}{{2}}={tx(E1)}$', 'A1', (R(lo+hi, 2), E1)).note('All results are equally likely, so the mean is in the middle.')
        P = q.part(T('<p>At most two spins are allowed. Explain why the player should spin again if the first result is less than your answer to part (a)(i), and stop if it is greater.</p>'), 2, sub='ii').proof().step(f'if the player spins again, the expected score is ${tx(E1)}$', 'R1').step('so spinning again is better when the first result is less than this, and stopping is better when it is greater', 'R1').note('Compare the result you already have with the expected result of another spin.')
        P = q.part(T('<p>Show that the expected score with at most two spins is $§$, and find the expected score with at most three spins.</p>', q.g('E2', E2)), 5, sub='iii').ans('value', E3)
        kc = int(mp.floor(F_(E1)))
        k3 = int(mp.floor(F_(E2)))
        P.step(rf'the player stops with ${kc+1},\,\ldots,\,{hi}$ and spins again with probability ${tx(b2)}$', 'M1').step(rf'${tx(a2)}+{tx(b2)}\times {tx(E1)}={tx(E2)}$', 'A1', (a2+b2*E1, E2)).step(rf'with three spins, the player stops after the first spin only if the result is greater than ${tx(E2)}$', 'M1').step(rf'${tx(a3)}+{tx(b3)}\times {tx(E2)}$', 'A1', (a3+b3*E2, E3)).step(f'$={tx(E3)}$', 'A1').note('After the first spin there are still two spins, and you know their expected score. Use it as the new limit for stopping.')
        P = q.part(T(r'<p>In the second game, the result $X$ of each spin is equally likely to be any real number between $0$ and $1$. Let $V_n$ be the expected score when at most $n$ spins are allowed, so $V_1=\dfrac{1}{2}$.</p><p>Show that $V_{n+1}=\dfrac{1}{2}\left(1+V_n^2\right)$.</p>'), 4, sub='i').proof()
        v = sp.Symbol('v')
        P.step('after the first spin, the player stops if $X>V_n$ and spins again if $X<V_n$', 'R1').step(r'$V_{n+1}=\int_{V_n}^1x\,\mathrm{d}x+V_n\times\mathrm{P}(X<V_n)$', 'M1').step(r'$=\frac{1}{2}\left(1-V_n^2\right)+V_n^2$', 'A1A1', ((1-v**2)/2+v**2, (1+v**2)/2)).step(AG, 'AG').note('Use the same idea as in the first game. The probability that X is less than a number is the number itself.')
        P = q.part(T('<p>Use mathematical induction to prove that $0<V_n<1$ for all $n\\in\\mathbb{Z}^+$.</p>'), 4, sub='ii').proof().step(r'$V_1=\frac{1}{2}$, so the statement is true for $n=1$', 'A1').step('assume that $0<V_k<1$ for some $k\\in\\mathbb{Z}^+$', 'M1').step(r'$0<V_k^2<1$, so $\frac{1}{2}<V_{k+1}<\frac{1}{2}\left(1+1\right)=1$', 'A1').step('true for $n=1$, and if it is true for $n=k$ then it is true for $n=k+1$, so it is true for all $n\\in\\mathbb{Z}^+$', 'R1').note('All expected scores are positive, so squaring keeps the inequality.')
        P = q.part(T(r'<p>Show that $V_{n+1}-V_n=\dfrac{1}{2}\left(1-V_n\right)^2$, and state what this tells you about the sequence.</p>'), 3, sub='iii').proof().step(r'$\frac{1}{2}\left(1+V_n^2\right)-V_n=\frac{1}{2}\left(1-2V_n+V_n^2\right)$', 'M1').step(r'$=\frac{1}{2}\left(1-V_n\right)^2$', 'A1', ((1+v**2)/2-v, (1-v)**2/2)).step('this is positive, so the sequence is increasing', 'R1').note('Look for a perfect square. A positive difference means that each term is greater than the one before.')
        P = q.part(T(r'<p>Given that the sequence has a limit, find this limit.</p>'), 2, sub='iv').ans('value', sp.Integer(1)).step(r'$L=\frac{1}{2}\left(1+L^2\right)$', 'M1').step('$L=1$', 'A1').note('When n is very large, two consecutive terms are almost equal. Replace both by L.')
        P = q.part(T(r'<p>Let $d_n=1-V_n$. Show that $d_{n+1}=d_n\left(1-\dfrac{d_n}{2}\right)$.</p>'), 2, sub='i').proof().step(r'$1-V_{n+1}=1-V_n-\frac{1}{2}\left(1-V_n\right)^2$', 'M1').step(r'$=d_n-\frac{1}{2}d_n^2$', 'A1').step(AG, 'AG').note('Use part (b)(iii).')
        P = q.part(T(r'<p>Show that $\dfrac{1}{d_{n+1}}-\dfrac{1}{d_n}=\dfrac{1}{2-d_n}$, and hence explain why $\dfrac{1}{d_{n+1}}>\dfrac{1}{d_n}+\dfrac{1}{2}$.</p>'), 4, sub='ii').proof()
        d = sp.Symbol('d')
        P.step(r'$\frac{1}{d_{n+1}}-\frac{1}{d_n}=\frac{1-\left(1-\frac{d_n}{2}\right)}{d_n\left(1-\frac{d_n}{2}\right)}$', 'M1', (1/(d*(1-d/2))-1/d, 1/(2-d))).step(r'$=\frac{\frac{1}{2}}{1-\frac{d_n}{2}}=\frac{1}{2-d_n}$', 'A1', (sp.S.Half/(1-d/2), 1/(2-d))).step(r'$V_n<1$, so $d_n>0$ and $2-d_n<2$', 'R1').step(r'so $\frac{1}{2-d_n}>\frac{1}{2}$', 'A1').step(AG, 'AG').note('Use a common denominator. Then use the fact that every d is positive.')
        P = q.part(T(r'<p>Hence show that $V_n\geq 1-\dfrac{2}{n+3}$ for all $n\in\mathbb{Z}^+$.</p>'), 3, sub='iii').proof().step(r'$\frac{1}{d_1}=2$, and at least $\frac{1}{2}$ is added in each of the $n-1$ steps', 'M1').step(r'$\frac{1}{d_n}\geq 2+\frac{n-1}{2}=\frac{n+3}{2}$', 'A1', (2+(n_-1)/2, (n_+3)/2)).step(r'$d_n\leq\frac{2}{n+3}$, and $V_n=1-d_n$', 'A1').step(AG, 'AG').note('Add the inequality in part (c)(ii) from the first term to the nth term.')
        tg = r.choice(['0.8', '0.85', '0.9', '0.92', '0.95', '0.75', '0.96', '0.94', '0.88'])
        vv, k = mp.mpf('.5'), 1
        while vv <= mp.mpf(tg):
            last, vv, k = vv, (1+vv*vv)/2, k+1
        need(abs(vv-mp.mpf(tg)) > .0004 and abs(last-mp.mpf(tg)) > .0004)
        P = q.part(T('<p>Use the rule in part (b)(i) to find the least number of spins that must be allowed in the second game for the expected score to be greater than $§$.</p>', q.g('tg', tg)), 2, sub='iv').ans('value', sp.Integer(k), str(k)).step(f'$V_{{{k-1}}}={dots(last)}$ and $V_{{{k}}}={dots(vv)}$', 'M1').step(f'${k}$ spins', 'A1').note('Calculate the terms one after another until the value is passed.', 'Sequence → recursive, then look at the table.')
