import math
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_geometry import V, co, col
from .d_statistics import table
from .k_exact import R, pi, E, x, y, n, k, t, LT, GT, fr, br, L1, cf, EX, DASH, square

Pr = r'\mathrm{P}'
rt = lambda v: tx(sp.sqrt(v))
pl = lambda N, d: lin([(N[0], 'x'), (N[1], 'y'), (N[2], 'z')]) + f'={tx(R(d))}'
pq = lambda q, nm, N, d: q.g(nm, N[0]*x + N[1]*y + N[2]*sp.Symbol('z'), lin([(N[0], 'x'), (N[1], 'y'), (N[2], 'z')])) + '=' + q.g(nm + 'd', R(d))
ln = lambda p, d, s=r'\lambda': rf'\boldsymbol{{r}}={col(p)}+{s}{col(d)}'


@family('vec.planes_exact', 'Lines and planes with exact values', {'line_in_plane': ['AHL3.14', 'AHL3.17', 'AHL3.13'], 'angle_exact': ['AHL3.18', 'AHL3.13', 'AHL3.14'], 'parallel_planes': ['AHL3.17', 'AHL3.18', 'AHL3.12']}, (1,), 'A', {'line_in_plane': 3, 'angle_exact': 3, 'parallel_planes': 4}, points='ABF')
def planes_exact(q, r, route):
    if route == 'line_in_plane':
        N = V(r.nz(-5, 5, (1, -1)), r.nz(-5, 5, (1, -1)), r.nz(-5, 5, (1, -1)))
        d1, d2 = r.nz(-5, 5), r.nz(-5, 5)
        d3 = -R(N[0]*d1+N[1]*d2, N[2])
        need(d3.q == 1 and d3 != 0 and abs(d3) < 10)
        d = V(d1, d2, d3)
        need( math.gcd(math.gcd(*map(int, map(abs, d[:2]))), abs(int(d[2]))) == 1)
        A = V(r.int(-4, 5), r.int(-4, 5), r.int(-4, 5))
        D = A.dot(N)
        need(D != 0 and abs(d[2]) > 1)
        dt = r'\begin{pmatrix}' + f'{d[0]}' + r'\\' + f'{d[1]}' + r'\\k\end{pmatrix}'
        q.stem = T(rf'<p>The line $L$ has equation $\boldsymbol{{r}}=§+\lambda§$, where $k\in\mathbb{{R}}$. The plane $\mathit{{\Pi}}$ has equation $§$.</p>', q.g('A', tuple(A), col(A)), q.g('d', (d[0], d[1], k), dt), pq(q, 'Pi', N, D))
        q.part(r'<p>Show that the point on $L$ given by $\lambda=0$ lies in $\mathit{\Pi}$.</p>'.replace('=0', '=' + S('0')), 1).proof().step('$' + '+'.join(rf'{br(a) if a < 0 else a}\times{br(b) if b < 0 else b}' for a, b in zip(N, A)) + f'={D}$, so the point lies in the plane', 'A1', (A.dot(N), D)).note('Put the coordinates of the point into the equation of the plane.')
        P = q.part(r'<p>Find the value of $k$ for which $L$ lies in $\mathit{\Pi}$.</p>', 3).ans('value', d[2], f'k={d[2]}')
        P.step('recognises that the direction of $L$ must be perpendicular to the normal of the plane', '(M1)').step(f'${N[0]*d[0]+N[1]*d[1]}{signed(N[2])}k=0$', 'A1', (N[0]*d[0]+N[1]*d[1]+N[2]*d[2], 0)).step(f'$k={d[2]}$', 'A1').note('One point of the line is already in the plane. The whole line is in it if its direction is perpendicular to the normal.')
        k1 = d[2] + r.nz(-4, 4)
        need(k1 not in (0, 1, -1))
        B = V(r.int(-4, 5), r.int(-4, 5), r.int(-4, 5))
        e = B.dot(N) - D
        need(e != 0)
        P = q.part(T(r'<p>Find the exact distance from the point $§$ to $\mathit{\Pi}$.</p>', q.g('B', tuple(B), co(B))), 3)
        dist = abs(R(e))/sp.sqrt(N.dot(N))
        P.ans('value', dist, tx(dist)).step(rf'attempt to use a line through the point in the direction of the normal, or a projection onto the normal', '(M1)').step(rf'$\frac{{\left|{B.dot(N)}-{br(D) if D < 0 else D}\right|}}{{\sqrt{{{N.dot(N)}}}}}$', 'A1', (abs(R(e))/sp.sqrt(N.dot(N)), dist)).step(f'$={tx(dist)}$', 'A1').note('Go from the point to the plane along the normal vector. The length of that journey is the distance.')
    elif route == 'angle_exact':
        for _ in range(60):
            n_, d_ = [r.int(-3, 3) for _ in 'xyz'], [r.int(-3, 3) for _ in 'xyz']
            pr, sq = sum(a*b for a, b in zip(n_, d_)), sum(a*a for a in n_)*sum(a*a for a in d_)
            if pr and (n_ + d_).count(0) <= 1 and 4*pr*pr in (sq, 2*sq, 3*sq):
                break
        else:
            need(False)
        N, d = V(*n_), V(*d_)
        s = abs(N.dot(d))/sp.sqrt(N.dot(N)*d.dot(d))
        an = {R(1, 2): pi/6, sp.sqrt(2)/2: pi/4, sp.sqrt(3)/2: pi/3}.get(sp.nsimplify(s))
        need(an is not None)
        A = V(r.int(-5, 6), r.int(-5, 6), r.int(-5, 6))
        l0 = r.nz(-3, 3)
        X = A + l0*d
        D = X.dot(N)
        need(X != A and all(abs(c) <= 12 for c in X))
        q.stem = T(rf'<p>The line $L$ has equation $\boldsymbol{{r}}=§+\lambda§$. The plane $\mathit{{\Pi}}$ has equation $§$.</p>', q.g('A', tuple(A), col(A)), q.g('d', tuple(d), col(d)), pq(q, 'Pi', N, D))
        P = q.part(r'<p>Find the coordinates of the point where $L$ meets $\mathit{\Pi}$.</p>', 3).ans('tuple', tuple(X), co(X))
        P.step('attempt to substitute the coordinates of a point of the line into the equation of the plane', '(M1)').step(rf'$\lambda={l0}$', 'A1', (A.dot(N)+l0*N.dot(d), D)).step(f'${co(X)}$', 'A1').note('Write x, y and z of the line in terms of λ and put them into the equation of the plane.')
        P = q.part(r'<p>Find the exact size of the acute angle between $L$ and $\mathit{\Pi}$.</p>', 4).ans('value', an, tx(an))
        P.step('attempt to use the scalar product of the direction of the line and the normal of the plane', '(M1)').step(f'scalar product ${N.dot(d)}$ and magnitudes ${rt(N.dot(N))}$ and ${rt(d.dot(d))}$', 'A1').step(rf'$\sin\theta=\frac{{{abs(N.dot(d))}}}{{\sqrt{{{N.dot(N)}}}\times\sqrt{{{d.dot(d)}}}}}={tx(s)}$', 'A1', (abs(N.dot(d))/sp.sqrt(N.dot(N)*d.dot(d)), s)).step(rf'$\theta={tx(an)}$', 'A1').slip(pi/2-an, 'This is the angle with the normal. The angle with the plane is the rest of the right angle.').note('The scalar product with the normal gives the sine of the angle with the plane.')
    else:
        N = r.choice([V(1, 2, 2), V(2, 1, 2), V(2, 2, 1), V(2, 3, 6), V(6, 2, 3), V(3, 6, 2), V(4, 4, 7), V(1, 4, 8), V(8, 1, 4)])
        N = V(*[c*r.choice([1, 1, -1]) for c in N])
        need(N[0] > 0)
        m = int(sp.sqrt(N.dot(N)))
        A = V(r.int(-4, 5), r.int(-4, 5), r.int(-4, 5))
        D1 = A.dot(N)
        w = r.int(2, 5)
        D2 = D1 + r.choice([1, -1])*w*m
        need(D1 != 0 and D2 != 0)
        F = A + R(D2-D1, m*m)*N
        q.stem = T(r'<p>The planes $\mathit{\Pi}_1$ and $\mathit{\Pi}_2$ have equations $§$ and $§$. The point $A§$ lies in $\mathit{\Pi}_1$.</p>', pq(q, 'Pa', N, D1), pq(q, 'Pb', N, D2), q.g('A', tuple(A), co(A)))
        q.part('<p>Explain why the two planes are parallel and different.</p>', 1).proof().step(f'both planes have the normal ${col(N)}$, but the constants ${D1}$ and ${D2}$ are different', 'R1').note('Planes with the same normal are parallel. They are the same plane only if the whole equations match.')
        P = q.part(r'<p>The line through $A$ that is perpendicular to the planes meets $\mathit{\Pi}_2$ at the point $F$. Find the coordinates of $F$.</p>'.replace('_2', '_{' + S('2') + '}'), 4).ans('tuple', tuple(F), co(F))
        P.step(f'${ln(A, N)}$', 'A1').step('attempt to substitute into the equation of the second plane', 'M1').step(rf'${D1}+{m*m}\lambda={D2}$, so $\lambda={tx(R(D2-D1, m*m))}$', 'A1', (D1+m*m*R(D2-D1, m*m), D2)).step(f'${co(F)}$', 'A1').note('The normal vector is the direction of the line. Find where this line meets the second plane.')
        P = q.part('<p>Hence find the distance between the two planes.</p>', 2).ans('value', sp.Integer(w)).step(rf'$\left|{tx(R(D2-D1, m*m))}\right|\times\sqrt{{{N.dot(N)}}}$', '(M1)', (abs(R(D2-D1, m*m))*m, w)).step(f'$={w}$', 'A1').note('The distance between the planes is the length AF.')


@family('geom.arcs_exact', 'Arcs, sectors and segments with exact values', {'segment_area': ['SL3.4', 'SL3.2', 'SL3.5'], 'shared_area': ['SL3.4', 'SL2.7', 'SL2.6'], 'inscribed': ['SL3.4', 'SL3.5', 'SL3.2']}, (1,), 'A', {'segment_area': 2, 'shared_area': 3, 'inscribed': 4}, points='ABCDOP')
def arcs_exact(q, r, route):
    if route == 'segment_area':
        th = r.choice([pi/6, pi/4, pi/3, 2*pi/3, 3*pi/4, 5*pi/6])
        a = r.int(2, 14)
        sec, tri = a*a*th/2, a*a*sp.sin(th)/2
        seg = sp.expand(sec-tri)
        q.stem = T(r'<p>The points $A$ and $B$ lie on a circle with centre $O$. The angle $A\hat{O}B$ is $§$ radians, and the length of the shorter arc $AB$ is $§$ cm.</p>', q.g('th', th), q.g('arc', a*th))
        an = float(th)
        g = Plane(230, 200).circle((0, 0), 5).seg((0, 0), (5, 0)).seg((0, 0), (5*math.cos(an), 5*math.sin(an))).seg((5, 0), (5*math.cos(an), 5*math.sin(an))).text((0, 0), 'O', -9, 9).text((5, 0), 'A', 11, 5).text((5*math.cos(an), 5*math.sin(an)), 'B', 6 if an < 1.6 else -8, -9)
        q.figure = g.svg()
        q.stem += '{FIG}'
        P = q.part('<p>Find the radius of the circle.</p>', 2).ans('value', sp.Integer(a)).step(f'${tx(a*th)}=r\\times{tx(th)}$', '(M1)').step(f'$r={a}$ (cm)', 'A1', (a*th, a*th)).note('Arc length is the radius multiplied by the angle in radians.')
        P = q.part('<p>Find the exact area of the region between the chord $AB$ and the shorter arc $AB$.</p>', 4).ans('value', seg, tx(seg)).step(rf'area of the sector: $\frac{{1}}{{2}}\times{a}^2\times{tx(th)}={tx(sec)}$', 'A1').step(rf'area of the triangle: $\frac{{1}}{{2}}\times{a}^2\times\sin{br(tx(th))}={tx(tri)}$', 'A1').step('attempt to subtract the two areas', '(M1)').step(f'${tx(seg)}$ (cm$^2$)', 'A1', (sec-tri, seg)).slip(sec, 'This is the whole sector. Take away the triangle.').note('The region is a sector without its triangle.')
    elif route == 'shared_area':
        a, p = r.int(3, 9), r.int(1, 6)
        th = R(r.int(1, 12), r.int(2, 5))
        need(th != 1 and th < 5 and th.q > 1)
        L, A = a*(2+th), R(a*a)*th/2
        need(L.q <= 2 and A.q <= 4)
        o = sp.nsimplify(L/2 - a)
        need(o != a)
        q.stem = T(r'<p>A sector of a circle has radius $r$ cm and angle $\theta$ radians. The perimeter of the sector is $§$ cm and its area is $§$ cm$§$.</p>', q.g('L', L), q.g('A', A), '^{' + S('2') + '}')
        rr = sp.Symbol('r')
        P = q.part(T('<p>Show that $§=0$.</p>', q.g('Q', 2*rr**2 - L*rr + 2*A, lin([(2, 'r^2'), (-L, 'r'), (2*A, '')]))), 3).proof().step(rf'$2r+r\theta={tx(L)}$ and $\frac{{1}}{{2}}r^2\theta={tx(A)}$', 'A1').step(r'attempt to remove $\theta$', 'M1').step(rf'$\frac{{1}}{{2}}r{br(f"{tx(L)}-2r")}={tx(A)}$', 'A1').step(f'${lin([(2, "r^2"), (-L, "r"), (2*A, "")])}=0$', 'AG').note('The perimeter has two straight sides and an arc. Write rθ from the perimeter and put it into the area.')
        rs = sorted([sp.Integer(a), o])
        ok = [v for v in rs if 0 < (L-2*v)/v < 2*pi]
        need(len(ok) == 2 and o > 0)
        ths = [(L-2*v)/v for v in rs]
        P = q.part(r'<p>Find the two possible values of $r$, and the value of $\theta$ for each of them.</p>', 4)
        P.ans('tuple', (rs[0], ths[0], rs[1], ths[1]), rf'r={tx(rs[0])},\;\theta={tx(ths[0])}\;\text{{ or }}\;r={tx(rs[1])},\;\theta={tx(ths[1])}', names=('smaller r', 'its θ', 'larger r', 'its θ'))
        P.step('attempt to solve the quadratic equation', '(M1)').step(rf'the values of $r$ are ${tx(rs[0])}$ and ${tx(rs[1])}$', 'A1').step(rf'$r={tx(rs[0])},\;\theta={tx(ths[0])}\;\text{{ or }}\;r={tx(rs[1])},\;\theta={tx(ths[1])}$', 'A1A1', (rs[0]**2*ths[0]/2, A), (rs[1]**2*ths[1]/2, A)).note('Solve the quadratic, and use the area or the perimeter to find the angle for each radius.')
    else:
        a = r.int(2, 9)
        m = r.choice([3, 6])
        in_ = r.choice([0, 1])
        s = 'an equilateral triangle' if m == 3 else 'a regular hexagon'
        if in_:
            side = 2*a*sp.sin(pi/m)
            poly = sp.nsimplify(R(m, 2)*a*a*sp.sin(2*pi/m))
            q.stem = T(r'<p>§ is drawn inside a circle, so that all its vertices lie on the circle. The circle has radius $§$ cm.</p>', s[0].upper()+s[1:], q.g('a', a))
            reg = pi*a*a - poly
            say = 'inside the circle but outside the'
            why = f'the polygon is made of {m} triangles with two sides equal to the radius'
        else:
            side = 2*a*sp.tan(pi/m)
            poly = sp.nsimplify(m*a*a*sp.tan(pi/m))
            q.stem = T(r'<p>A circle with radius $§$ cm is drawn inside §, so that every side touches the circle.</p>', q.g('a', a), s)
            reg = poly - pi*a*a
            say = 'outside the circle but inside the'
            why = f'the radius to the point where a side touches the circle is perpendicular to that side, and makes an angle of ${tx(pi/m)}$ with the line to a vertex'
        nm = s.split()[-1]
        P = q.part(T('<p>Show that the length of each side of the § is $§$ cm.</p>', nm, q.g('side', side)), 3).proof()
        P.step(why, 'M1')
        if in_:
            P.step(rf'half of a side is ${a}\sin{br(tx(pi/m))}$', 'A1').step(rf'$2\times{a}\times{tx(sp.sin(pi/m))}$', 'A1', (2*a*sp.sin(pi/m), side)).step(f'$={tx(side)}$', 'AG')
        else:
            P.step(rf'half of a side is ${a}\tan{br(tx(pi/m))}$', 'A1').step(rf'$2\times{a}\times{tx(sp.tan(pi/m))}$', 'A1', (2*a*sp.tan(pi/m), side)).step(f'$={tx(side)}$', 'AG')
        P.note('Join the centre of the circle to the vertices and to the middle of a side. You get equal right-angled triangles.')
        P = q.part(T(f'<p>Find the exact area of the region that is {say} §.</p>', nm), 4).ans('value', reg, tx(reg)).step(f'attempt to find the area of the {nm} from smaller triangles', '(M1)').step(f'${tx(poly)}$', 'A1', (poly, poly)).step(rf'area of the circle: $\pi\times{a}^2={tx(pi*a*a)}$', '(A1)').step(f'${tx(reg)}$ (cm$^2$)', 'A1').note('Subtract the smaller area from the larger one. Leave π and the surd in the answer.')


@family('stat.tree_exact', 'Probability with repeated trials', {'with_replacement': ['SL4.6', 'SL4.8', 'SL2.7'], 'first_success': ['SL4.6', 'SL1.8'], 'two_events': ['SL4.5', 'SL4.6', 'SL4.11']}, (1,), 'A', {'with_replacement': 3, 'first_success': 4, 'two_events': 3}, points='AB')
def tree_exact(q, r, route):
    if route == 'with_replacement':
        a, b = r.int(2, 7), r.int(2, 7)
        need(a != b and math.gcd(a, b) == 1)
        N = a+b
        what, c1, c2 = r.choice([('box', 'red', 'blue'), ('bag', 'green', 'yellow'), ('jar', 'black', 'white')])
        q.stem = T('<p>A § contains $§$ § balls and $§$ § balls. A ball is taken at random, its colour is written down, and it is put back. This is done $§$ times.</p>', what, q.g('a', a), c1, q.g('b', b), c2, q.g('m', 3))
        p1 = R(3*a*a*b, N**3)
        P = q.part(T('<p>Find the probability that exactly $§$ of the balls are §.</p>', q.g('two', 2), c1), 3).ans('value', p1).step('recognises that the § ball can come in any of the three places'.replace('§', c2), '(M1)').step(rf'$3\times{br(fr(a, N))}^2\times{fr(b, N)}$', 'A1').step(f'$={tx(p1)}$', 'A1').slip(R(a*a*b, N**3), 'The other ball can be first, second or third. Multiply by 3.').note('Find the probability of one order and multiply by the number of orders.')
        p2 = 1 - R(b, N)**3
        c = r.int(2, 9)
        P = q.part(T('<p>Find the probability that at least one of the balls is §.</p>', c1), 2).ans('value', p2).step(rf'$1-{br(fr(b, N))}^3$', '(M1)').step(f'$={tx(p2)}$', 'A1').note('It is easier to take away the probability that none of them has this colour.')
        w = r.int(1, 12)
        pn = R(a, N+w)
        need(pn.q < N+w or w > 2)
        P = q.part(T('<p>More § balls are now put into the §, so that the probability of taking a § ball is $§$. Find the number of balls that are added.</p>', c2, what, c1, q.g('pn', pn)), 2).ans('value', sp.Integer(w)).step(rf'${fr(a, f"{N}+n")}={tx(pn)}$', 'M1').step(f'$n={w}$', 'A1').note('Only the total changes. Write the new probability as an equation.')
    elif route == 'first_success':
        s1, s2 = r.choice([('Ana', 'Ben'), ('Lina', 'Marco'), ('Yuki', 'Omar'), ('Eva', 'Theo')])
        p = R(1, r.int(3, 8)) if r.choice([0, 1]) else R(2, r.choice([5, 7, 9]))
        qv = 1-p
        do = r.choice(['throws a ball at a target', 'spins a wheel', 'takes a shot at a goal'])
        q.stem = T(r'<p>In a game, § and § take turns, and § starts. In each turn the player §, and the probability of success is $§$. All the turns are independent. The first player who is successful wins the game, and the game then ends.</p>', s1, s2, s1, do, q.g('p', p))
        v = qv**2*p
        P = q.part(T('<p>Find the probability that § wins the game on the second turn that § takes.</p>', s1, s1), 2).ans('value', v).step('recognises that both players must fail first', '(M1)').step(rf'${br(tx(qv))}^2\times{tx(p)}={tx(v)}$', 'A1').slip(qv*p, f'{s2} also has a turn before that, and must fail.').note(f'{s1} fails, {s2} fails, and then {s1} is successful.')
        w = sp.nsimplify(p/(1-qv**2))
        q.part(T('<p>Show that the probability that § wins the game is $§$.</p>', s1, q.g('w', w)), 4).proof().step(f'${tx(p)}+{br(tx(qv))}^2\\times{tx(p)}+{br(tx(qv))}^4\\times{tx(p)}+\\ldots$', 'M1A1').step(f'geometric series with first term ${tx(p)}$ and common ratio ${tx(qv**2)}$', '(A1)').step(rf'${fr(tx(p), "1-"+tx(qv**2))}$', 'A1').step(f'$={tx(w)}$', 'AG').note('The player can win on the first turn, the second turn, the third turn, and so on. Add the probabilities as an infinite geometric series.')
        P = q.part(T('<p>The game is played twice. Find the probability that § wins at least one of the games.</p>', s1), 2).ans('value', 1-(1-w)**2).step(rf'$1-{br(tx(1-w))}^2$', '(M1)').step(f'$={tx(1-(1-w)**2)}$', 'A1').note('Take away the probability of losing both games.')
    else:
        a, b, c = r.int(2, 9), r.int(2, 9), r.int(1, 6)
        d = r.int(1, 8)
        N = a+b+c+d
        need(N in (10, 12, 15, 16, 18, 20, 24, 25, 30))
        pa, pb, pab, pu = R(a+c, N), R(b+c, N), R(c, N), R(a+b+c, N)
        need(pa*pb != pab)
        q.stem = T(rf'<p>The events $A$ and $B$ are such that ${Pr}(A)=§$, ${Pr}(B)=§$ and ${Pr}(A\cup B)=§$.</p>', q.g('pa', pa), q.g('pb', pb), q.g('pu', pu))
        P = q.part(rf'<p>Find ${Pr}(A\cap B)$.</p>', 2).ans('value', pab).step(f'${tx(pu)}={tx(pa)}+{tx(pb)}-{Pr}(A\\cap B)$', '(M1)').step(f'${Pr}(A\\cap B)={tx(pab)}$', 'A1').note('Use the formula for the union of two events.')
        P = q.part(rf"<p>Find ${Pr}(A|B{DASH})$.</p>", 3).ans('value', R(a, a+d)).step(f"${Pr}(A\\cap B{DASH})={tx(pa)}-{tx(pab)}={tx(R(a, N))}$", '(A1)').step(f"${fr(tx(R(a, N)), tx(1-pb))}$", '(M1)').step(f'$={tx(R(a, a+d))}$', 'A1').slip(R(a, N), 'This is the probability of both. Divide by the probability of the event that is given.').note('Find the part of A that is outside B, and divide by the probability that B does not happen.')
        P = q.part('<p>Determine whether $A$ and $B$ are independent.</p>', 2).proof().step(rf'${tx(pa)}\times{tx(pb)}={tx(pa*pb)}$', 'M1').step(f'this is not equal to ${tx(pab)}$, so they are not independent', 'R1').note('Compare the product of the two probabilities with the probability of both events.')


@family('stat.density_exact', 'Continuous random variables with exact values', {'trig': ['AHL4.14', 'SL5.10', 'SL5.8'], 'exponential': ['AHL4.14', 'SL5.11', 'AHL5.16'], 'mode_median': ['AHL4.14', 'SL2.7', 'SL5.8']}, (1,), 'A', {'trig': 3, 'exponential': 4, 'mode_median': 4}, points='')
def density_exact(q, r, route):
    if route == 'trig':
        m = r.choice([1, 2, 3, 4])
        kind = r.choice(['sin', 'cos'])
        hi = pi/m if kind == 'sin' else pi/(2*m)
        kv = R(m, 2) if kind == 'sin' else sp.Integer(m)
        f0 = (sp.sin if kind == 'sin' else sp.cos)(m*x)
        mt = '' if m == 1 else m
        q.stem = T(rf'<p>The continuous random variable $X$ has the probability density function $f(x)=§$, for $§\leq x\leq§$, and $f(x)=0$ otherwise, where $k$ is a constant.</p>', q.g('f', k*f0, rf'k\{kind} {mt}x'), S('0'), q.g('hi', hi))
        F = sp.integrate(f0, x)
        P = q.part('<p>Find the value of $k$.</p>', 3).ans('value', kv, f'k={tx(kv)}').step('recognises that the integral of $f$ is $1$', '(M1)').step(rf'$\int_0^{{{tx(hi)}}}\{kind} {mt}x\,\mathrm{{d}}x={tx(1/kv)}$', 'A1').step(f'$k={tx(kv)}$', 'A1').note('The total area under a probability density function is 1.')
        c = r.choice([pi/6, pi/4, pi/3])
        x1 = c/m
        v = sp.nsimplify(kv*sp.integrate(f0, (x, 0, x1)))
        P = q.part(T(rf'<p>Find ${Pr}\left(X&lt;§\right)$.</p>', q.g('x1', x1)), 3).ans('value', v, tx(v))
        an = rf'\left[{"-" if kind == "sin" else ""}{tx(kv/m) if kv/m != 1 else ""}\{"cos" if kind == "sin" else "sin"} {mt}x\right]_0^{{{tx(x1)}}}'
        P.step(rf'${"" if kv == 1 else tx(kv)}\int_0^{{{tx(x1)}}}\{kind} {mt}x\,\mathrm{{d}}x$', '(M1)').step(f'$={an}$', 'A1').step(f'$={tx(v)}$', 'A1').note('Integrate the density from the lower end of the domain to the given value.')
        if kind == 'sin':
            q.part(T('<p>Write down the median of $X$, and give a reason for your answer.</p>'), 2).ans('value', hi/2, tx(hi/2)).step(f'the graph of $f$ is symmetric about $x={tx(hi/2)}$', 'R1').step(f'median ${tx(hi/2)}$', 'A1').note('For a symmetric distribution the median is in the middle.')
        else:
            q.part('<p>Find the exact value of the median of $X$.</p>', 2).ans('value', pi/(6*m), tx(pi/(6*m))).step(rf'$\sin {mt}m=\frac{{1}}{{2}}$'.replace(f'{mt}m', f'{mt}x'), 'M1').step(f'median ${tx(pi/(6*m))}$', 'A1').slip(pi/(4*m), 'The density is not constant, so the median is not in the middle.').note('Half of the area is on the left of the median.')
    elif route == 'exponential':
        a = r.int(2, 6)
        c = R(1, a) if r.choice([0, 1]) else sp.Integer(a)
        need(c != 1)
        dom = r.int(1, 5)
        ex = EX(tx(-c*x))
        C = c/(1-sp.exp(-c*dom))
        q.stem = T(rf'<p>The continuous random variable $X$ has the probability density function $f(x)=§$, for $§\leq x\leq§$, and $f(x)=0$ otherwise, where $k$ is a constant.</p>', q.g('f', k*sp.exp(-c*x), f'k{ex}'), S('0'), q.g('hi', dom))
        e1 = EX(tx(-c*dom))
        tC = rf'\frac{{{tx(c)}}}{{1-{e1}}}' if c.q == 1 else rf'\frac{{1}}{{{c.q}\left(1-{e1}\right)}}'
        P = q.part(T('<p>Show that $k=§$.</p>', q.g('kv', C, tC)), 3).proof().step(rf'$k\int_0^{{{dom}}}{ex}\,\mathrm{{d}}x=1$', 'M1').step(rf'$k\left[{tx(-1/c)}{ex}\right]_0^{{{dom}}}=1$', 'A1').step(rf'$k\times{tx(1/c)}\left(1-{e1}\right)=1$', 'A1').step(f'$k={tC}$', 'AG').note('The total area under the graph is 1.')
        med = sp.log(2/(1+sp.exp(-c*dom)))/c
        ot = rf'{tx(1/c) if c != 1 else ""}\ln\left(\frac{{2}}{{1+{e1}}}\right)'
        P = q.part('<p>Find the exact value of the median of $X$.</p>', 4).ans('value', med, ot).step(rf'$k\int_0^{{m}}{ex}\,\mathrm{{d}}x=\frac{{1}}{{2}}$', '(M1)').step(rf'$\frac{{1-{EX(tx(-c*sp.Symbol("m")))}}}{{1-{e1}}}=\frac{{1}}{{2}}$', 'A1').step(rf'${EX(tx(-c*sp.Symbol("m")))}=\frac{{1+{e1}}}{{2}}$', 'A1').step(f'$m={ot}$', 'A1').note('Integrate from the lower end to m and set the result equal to one half. Then take logarithms.')
    else:
        a = r.int(2, 9)
        nn = r.choice([1, 2])
        f0 = x**nn*(a-x)
        tot = sp.integrate(f0, (x, 0, a))
        kv = 1/tot
        xn = 'x' if nn == 1 else f'x^{nn}'
        mode = R(nn*a, nn+1)
        mean = kv*sp.integrate(x*f0, (x, 0, a))
        q.stem = T(rf'<p>The continuous random variable $X$ has the probability density function $f(x)=§$, for $§\leq x\leq§$, and $f(x)=0$ otherwise, where $k$ is a constant.</p>', q.g('f', k*f0, rf'k{xn}{br(f"{a}-x")}'), S('0'), q.g('hi', a))
        P = q.part(T('<p>Show that $k=§$.</p>', q.g('kv', kv)), 3).proof().step(rf'$k\int_0^{{{a}}}{br(lin([(a, xn), (-1, f"x^{nn+1}")]))}\,\mathrm{{d}}x=1$', 'M1').step(rf'$k\left[{lin([(R(a, nn+1), f"x^{nn+1}"), (-R(1, nn+2), f"x^{nn+2}")])}\right]_0^{{{a}}}=1$', 'A1').step(f'$k\\times{tx(tot)}=1$', 'A1').step(f'$k={tx(kv)}$', 'AG').note('Expand the brackets, integrate, and use the fact that the total area is 1.')
        P = q.part('<p>Find the mode of $X$.</p>', 2).ans('value', mode).step(f"attempt to solve $f{DASH}(x)=0$, or to use the symmetry of the graph" if nn == 1 else f"attempt to solve $f{DASH}(x)=0$", '(M1)').step(f'mode ${tx(mode)}$', 'A1').note('The mode is where the density has its maximum.')
        P = q.part(r'<p>Find $\mathrm{E}(X)$.</p>', 3).ans('value', mean).step(rf'${tx(kv)}\int_0^{{{a}}}{br(lin([(a, f"x^{nn+1}"), (-1, f"x^{nn+2}")]))}\,\mathrm{{d}}x$', '(M1)').step(rf'$={tx(kv)}\left[{lin([(R(a, nn+2), f"x^{nn+2}"), (-R(1, nn+3), f"x^{nn+3}")])}\right]_0^{{{a}}}$', 'A1').step(f'$={tx(mean)}$', 'A1').slip(mode, 'This is the mode. The mean is the integral of x multiplied by the density.').note('Multiply the density by x before you integrate.')


@family('calc.motion_exact', 'Motion in a straight line without a calculator', {'from_acceleration': ['SL5.9', 'SL5.10', 'SL5.5'], 'distance': ['SL5.9', 'SL5.11', 'SL2.7'], 'trig_velocity': ['SL5.9', 'SL5.10', 'SL3.8']}, (1,), 'A', {'from_acceleration': 3, 'distance': 3, 'trig_velocity': 4}, points='')
def motion_exact(q, r, route):
    ms = '^{' + S('-1') + '}'
    if route == 'from_acceleration':
        a, b, v0 = 2*r.int(1, 5), r.int(2, 16), r.int(2, 30)
        s0 = r.int(1, 9)
        T_ = R(b, a)
        vm = v0 - R(b*b, 2*a)
        need(vm > 0 and T_.q <= 2)
        q.stem = T(r'<p>A particle moves in a straight line. Its acceleration, in m s$§$, at time $t$ seconds is given by $a(t)=§$, for $t\geq0$. When $t=0$ its velocity is $§$ m s$§$ and its displacement from a fixed point $O$ is $§$ m.</p>'.replace('$O$', r'$\mathrm{O}$'), '^{' + S('-2') + '}', q.g('a', a*t - b, L1(a, -b, 't')), q.g('v0', v0), ms, q.g('s0', s0))
        ve = lin([(R(a, 2), 't^2'), (-b, 't'), (v0, '')])
        P = q.part('<p>Find an expression for the velocity of the particle at time $t$.</p>', 3).ans('expr', R(a, 2)*t**2 - b*t + v0, ve).step('attempt to integrate the acceleration', '(M1)').step(f'${lin([(R(a, 2), "t^2"), (-b, "t")])}+c$', 'A1').step(f'$v={ve}$', 'A1').note('Integrate, and use the velocity at t = 0 to find the constant.')
        P = q.part('<p>Find the least velocity of the particle.</p>', 2).ans('value', vm).step(f'$a(t)=0$ when $t={tx(T_)}$', '(M1)').step(f'${tx(vm)}$ (m s$^{{-1}}$)', 'A1', (R(a, 2)*T_**2 - b*T_ + v0, vm)).note('The velocity is least when its derivative, the acceleration, is zero.')
        t1 = r.int(1, 6)
        s1 = R(a, 6)*t1**3 - R(b, 2)*t1**2 + v0*t1 + s0
        P = q.part(T(r'<p>Find the displacement of the particle from $O$ when $t=§$.</p>', q.g('t1', t1)).replace('$O$', r'$\mathrm{O}$'), 3).ans('value', s1).step('attempt to integrate the velocity', '(M1)').step(f'$s={lin([(R(a, 6), "t^3"), (-R(b, 2), "t^2"), (v0, "t"), (s0, "")])}$', 'A1').step(f'${tx(s1)}$ (m)', 'A1').slip(s1-s0, 'Add the displacement that the particle already has at the start.').note('Integrate again and use the displacement at t = 0.')
    elif route == 'distance':
        a, p, s = r.int(1, 3), r.int(1, 4), r.int(1, 4)
        u1, u2 = p, p+s
        v = sp.expand(3*a*(t-u1)*(t-u2))
        s_ = lambda w: sp.integrate(v, (t, 0, w))
        d1, d2 = s_(u1), s_(u2)
        need((d1-d2) != 0)
        ve = lin([(3*a, 't^2'), (-3*a*(u1+u2), 't'), (3*a*u1*u2, '')])
        q.stem = T(r'<p>A particle moves in a straight line. Its velocity, $v$ m s$§$, at time $t$ seconds is given by $v(t)=§$, for $t\geq0$.</p>', ms, q.g('v', v, ve))
        P = q.part('<p>Find the two times at which the particle is at rest.</p>', 2).ans('set', [sp.Integer(u1), sp.Integer(u2)], rf't={u1},\;t={u2}').step(f'attempt to solve $v(t)=0$', '(M1)').step(rf'$t={u1},\;t={u2}$', 'A1').note('At rest means that the velocity is zero. Take out the common factor first.')
        q.part(T('<p>Find the acceleration of the particle when $t=§$.</p>', q.g('t0', u2+1)), 2).ans('value', sp.Integer(3*a*(2*(u2+1)-u1-u2))).step(f'$a(t)={L1(6*a, -3*a*(u1+u2), "t")}$', '(M1)').step(f'${3*a*(2*(u2+1)-u1-u2)}$ (m s$^{{-2}}$)', 'A1').note('Acceleration is the derivative of velocity.')
        dt_ = d1 + (d1-d2)
        P = q.part('<p>Find the total distance that the particle travels before it is at rest for the second time.</p>', 5).ans('value', dt_)
        P.step('attempt to integrate the velocity', '(M1)').step(f'$s={lin([(a, "t^3"), (-R(3*a*(u1+u2), 2), "t^2"), (3*a*u1*u2, "t")])}$', 'A1').step(rf'$s({u1})={tx(d1)}$ and $s({u2})={tx(d2)}$', 'A1').step('attempt to add the lengths of the two parts of the journey', '(M1)').step(f'${tx(d1)}+{br(f"{tx(d1)}-{br(tx(d2)) if d2 < 0 else tx(d2)}")}={tx(dt_)}$ (m)', 'A1', (2*d1-d2, dt_)).slip(abs(d2), 'The particle turns round, so the distance is not the same as the displacement.').note('The particle changes direction at the first time of rest. Find the two distances separately.')
    else:
        a, w = 2*r.int(1, 6), r.choice([1, 2, 3])
        wt = '' if w == 1 else w
        c = R(a, 2)
        q.stem = T(rf'<p>A particle moves in a straight line. Its velocity, $v$ m s$§$, at time $t$ seconds is given by $v(t)=§$, for $§\leq t\leq§$.</p>', ms, q.g('v', a*sp.sin(w*t) - c, rf'{a}\sin {wt}t-{tx(c)}'), S('0'), q.g('Tm', pi/w))
        z1, z2 = pi/(6*w), 5*pi/(6*w)
        P = q.part('<p>Find the times at which the particle changes direction.</p>', 3).ans('set', [z1, z2], rf't={tx(z1)},\;t={tx(z2)}').step(rf'$\sin {wt}t=\frac{{1}}{{2}}$', 'M1').step(rf'$t={tx(z1)},\;t={tx(z2)}$', 'A1A1').note('The velocity is zero and changes its sign at these times.')
        am = a*w
        P = q.part('<p>Find the acceleration of the particle at the first of these times.</p>', 2).ans('value', am*sp.sqrt(3)/2, tx(am*sp.sqrt(3)/2)).step(rf"$v{DASH}(t)={am}\cos {wt}t$", '(A1)').step(rf'${am}\cos{br(tx(pi/6))}={tx(am*sp.sqrt(3)/2)}$ (m s$^{{-2}}$)', 'A1').note('Differentiate the velocity and put in the time.')
        d = sp.nsimplify(sp.integrate(a*sp.sin(w*t)-c, (t, z1, z2)))
        d = sp.expand(R(a, w)*sp.sqrt(3) - c*(z2-z1))
        P = q.part('<p>Find the distance that the particle travels between these two times.</p>', 3).ans('value', d, tx(d)).step(rf'$\int_{{{tx(z1)}}}^{{{tx(z2)}}}{br(rf"{a}\sin {wt}t-{tx(c)}")}\,\mathrm{{d}}t$', '(M1)').step(rf'$=\left[-{tx(R(a, w)) if R(a, w) != 1 else ""}\cos {wt}t-{"" if c == 1 else tx(c)}t\right]_{{{tx(z1)}}}^{{{tx(z2)}}}$', 'A1').step(f'$={tx(d)}$ (m)', 'A1').note('The velocity is positive between these times, so the integral is the distance.')


@family('calc.rates_exact', 'Rates of change that are connected', {'circle': ['AHL5.14', 'SL3.1'], 'ladder': ['AHL5.14', 'SL3.2'], 'on_curve': ['AHL5.14', 'SL5.6']}, (1,), 'A', {'circle': 3, 'ladder': 4, 'on_curve': 4}, points='OP')
def rates_exact(q, r, route):
    if route == 'circle':
        kind = r.choice(['sphere', 'cube', 'circle'])
        if kind == 'sphere':
            a, c = r.int(2, 9), r.int(2, 24)
            c = 4*c
            q.stem = T(r'<p>Air is pumped into a spherical balloon at a constant rate of $§\pi$ cm$§$ per second. The balloon has radius $r$ cm after $t$ seconds.</p>', q.g('c', c), '^{' + S('3') + '}')
            v = R(c, 4*a*a)
            P = q.part(T('<p>Find the rate at which the radius is increasing when the radius is $§$ cm.</p>', q.g('a', a)), 4).ans('value', v).step(r'$\frac{\mathrm{d}V}{\mathrm{d}r}=4\pi r^2$', 'A1').step(r'$\frac{\mathrm{d}V}{\mathrm{d}t}=\frac{\mathrm{d}V}{\mathrm{d}r}\times\frac{\mathrm{d}r}{\mathrm{d}t}$', '(M1)').step(rf'${c}\pi=4\pi\times{a}^2\times\frac{{\mathrm{{d}}r}}{{\mathrm{{d}}t}}$', '(A1)').step(f'${tx(v)}$ (cm per second)', 'A1', (4*a*a*v, c)).note('Differentiate the volume with respect to r and use the chain rule.')
            w = 8*pi*a*v
            P = q.part('<p>Find the rate at which the surface area is increasing at this time.</p>', 3).ans('value', w, tx(w)).step(r'$\frac{\mathrm{d}A}{\mathrm{d}r}=8\pi r$', 'A1').step(rf'$8\pi\times{a}\times{tx(v)}$', '(M1)').step(f'$={tx(w)}$ (cm$^2$ per second)', 'A1').note('Use the rate for the radius from the first part and the chain rule again.')
        elif kind == 'cube':
            a, c = r.int(2, 12), r.int(1, 9)
            q.stem = T(r'<p>A cube of ice melts so that it always stays a cube. The length of each edge decreases at a constant rate of $§$ cm per hour.</p>', q.g('c', R(c, 10), str(c/10)))
            v = 3*a*a*R(c, 10)
            P = q.part(T('<p>Find the rate at which the volume is decreasing when each edge is $§$ cm long.</p>', q.g('a', a)), 4).ans('value', v, tx(v) if v.q == 1 else str(float(v))).step(r'$V=x^3$, so $\frac{\mathrm{d}V}{\mathrm{d}x}=3x^2$', 'A1').step(r'attempt to use $\frac{\mathrm{d}V}{\mathrm{d}t}=\frac{\mathrm{d}V}{\mathrm{d}x}\times\frac{\mathrm{d}x}{\mathrm{d}t}$', '(M1)').step(rf'$3\times{a}^2\times{c/10}$', 'A1').step(f'$={tx(v) if v.q == 1 else float(v)}$ (cm$^3$ per hour)', 'A1').note('Write the volume in terms of the edge x and use the chain rule.')
            b = r.int(2, 12)
            need(b != a)
            u = 12*b*R(c, 10)
            P = q.part(T('<p>Find the length of an edge when the surface area is decreasing at a rate of $§$ cm$§$ per hour.</p>', q.g('u', u, tx(u) if u.q == 1 else str(float(u))), '^{' + S('2') + '}'), 3).ans('value', sp.Integer(b)).step(r'$\frac{\mathrm{d}A}{\mathrm{d}x}=12x$', 'A1').step(rf'${tx(u) if u.q == 1 else float(u)}=12x\times{c/10}$', 'M1').step(f'$x={b}$ (cm)', 'A1', (12*b*R(c, 10), u)).note('The surface area is 6x². Use the chain rule and solve for x.')
        else:
            a, c = r.int(3, 20), r.int(2, 9)
            q.stem = T(r'<p>A stone falls into a lake and makes a wave in the shape of a circle. The area inside the circle increases at a constant rate of $§\pi$ m$§$ per second.</p>', q.g('c', c), '^{' + S('2') + '}')
            v = R(c, 2*a)
            P = q.part(T('<p>Find the rate at which the radius is increasing when the radius is $§$ m.</p>', q.g('a', a)), 4).ans('value', v).step(r'$\frac{\mathrm{d}A}{\mathrm{d}r}=2\pi r$', 'A1').step(r'attempt to use $\frac{\mathrm{d}A}{\mathrm{d}t}=\frac{\mathrm{d}A}{\mathrm{d}r}\times\frac{\mathrm{d}r}{\mathrm{d}t}$', '(M1)').step(rf'${c}\pi=2\pi\times{a}\times\frac{{\mathrm{{d}}r}}{{\mathrm{{d}}t}}$', 'A1').step(f'${tx(v)}$ (m per second)', 'A1', (2*a*v, c)).note('Differentiate the area with respect to r and use the chain rule.')
            q.part('<p>Show that the rate at which the circumference is increasing is inversely proportional to the radius.</p>', 3).proof().step(r'$C=2\pi r$, so $\frac{\mathrm{d}C}{\mathrm{d}t}=2\pi\frac{\mathrm{d}r}{\mathrm{d}t}$', 'M1').step(rf'$\frac{{\mathrm{{d}}r}}{{\mathrm{{d}}t}}=\frac{{{c}}}{{2r}}$', 'A1').step(rf'$\frac{{\mathrm{{d}}C}}{{\mathrm{{d}}t}}=\frac{{{c}\pi}}{{r}}$, which is a constant divided by $r$', 'R1').note('Write the rate for any radius r. Do not use the number from the first part.')
    elif route == 'ladder':
        a, b, h = r.choice([(3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25), (20, 21, 29)])
        if r.choice([0, 1]):
            a, b = b, a
        m = r.choice([1, 2]) if h < 14 else 1
        den = r.choice([1, 2, 5, 10]) if h >= 13 else r.choice([1, 2])
        a, b, h = [R(m*v, den) for v in (a, b, h)]
        need(2 <= h <= 13 and h.q in (1, 2))
        need(all(v.q in (1, 2) for v in (a, b)))
        c = R(r.int(1, 9), 10)
        d_ = lambda v: tx(v) if v.q == 1 else str(float(v))
        q.stem = T(r'<p>A ladder of length $§$ m leans against a vertical wall and stands on horizontal ground. The bottom of the ladder slides away from the wall at a constant speed of $§$ m s$§$. After $t$ seconds the bottom is $x$ m from the wall and the top is $y$ m above the ground.</p>', q.g('h', h, d_(h)), q.g('c', c, str(float(c))), '^{' + S('-1') + '}')
        q.part(T(r'<p>Show that $x\dfrac{\mathrm{d}x}{\mathrm{d}t}+y\dfrac{\mathrm{d}y}{\mathrm{d}t}=0$.</p>'), 2).proof().step(f'$x^2+y^2={d_(h)}^2$', 'M1').step(r'$2x\frac{\mathrm{d}x}{\mathrm{d}t}+2y\frac{\mathrm{d}y}{\mathrm{d}t}=0$', 'A1').step(r'$x\frac{\mathrm{d}x}{\mathrm{d}t}+y\frac{\mathrm{d}y}{\mathrm{d}t}=0$', 'AG').note('Use Pythagoras and differentiate both sides with respect to time.')
        v = a*c/b
        P = q.part(T('<p>Find the speed of the top of the ladder when the bottom is $§$ m from the wall.</p>', q.g('a', a, d_(a))), 4).ans('value', v).step(f'$y={d_(b)}$', '(A1)', (a*a+b*b, h*h)).step(f'substitutes ${d_(a)}$, ${d_(b)}$ and ${float(c)}$ into the equation from part (a)', 'M1').step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}t}}=-{tx(v)}$', 'A1').step(f'the speed is ${tx(v)}$ (m s$^{{-1}}$)', 'A1').note('Find y with Pythagoras first. The top moves down, so its velocity is negative, but its speed is positive.')
        P = q.part('<p>Write down the height of the top of the ladder when the top and the bottom have the same speed.</p>', 1).ans('value', h/sp.sqrt(2), tx(sp.nsimplify(h/sp.sqrt(2)))).step(f'$x=y$, so $y={tx(sp.nsimplify(h/sp.sqrt(2)))}$ (m)', 'A1').note('The speeds are equal when x and y are equal.')
    else:
        a, c = r.int(2, 6), r.int(2, 9)
        kind = r.choice(['log', 'root', 'quad'])
        X0 = r.int(1, 6)
        if kind == 'log':
            b = r.int(1, 5)
            need((X0**2+b) > 0)
            f, ft = a*sp.log(x**2+b), rf'{a}\ln{br(f"x^2+{b}")}'
            df = rf'\frac{{{2*a}x}}{{x^2+{b}}}'
        elif kind == 'root':
            b = r.int(1, 40)
            need(square(2*a*X0+b))
            f, ft = sp.sqrt(2*a*x+b), rf'\sqrt{{{2*a}x+{b}}}'
            df = rf'\frac{{{a}}}{{\sqrt{{{2*a}x+{b}}}}}'
        else:
            b = r.nz(-7, 7)
            f, ft = a*x**2+b*x, lin([(a, 'x^2'), (b, 'x')])
            df = L1(2*a, b)
        g_ = sp.diff(f, x).subs(x, X0)
        need(g_ != 0)
        q.stem = T(r'<p>A point $P$ moves along the curve $y=§$, for $x&gt;0$, so that its $x$-coordinate increases at a constant rate of $§$ units per second.</p>', q.g('f', f, ft), q.g('c', c))
        P = q.part(T('<p>Find the rate of change of the $y$-coordinate of $P$ when $x=§$.</p>', q.g('X0', X0)), 4).ans('value', g_*c).step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={df}$', 'A1').step(r'attempt to use $\frac{\mathrm{d}y}{\mathrm{d}t}=\frac{\mathrm{d}y}{\mathrm{d}x}\times\frac{\mathrm{d}x}{\mathrm{d}t}$', '(M1)').step(rf'${br(tx(g_))}\times{c}$' if g_ < 0 or R(g_).q > 1 else rf'${tx(g_)}\times{c}$', 'A1').step(f'$={tx(g_*c)}$ (units per second)', 'A1').slip(g_, 'This is the gradient. Multiply by the rate at which x changes.').note('Differentiate, put in the value of x, and multiply by dx/dt.')
        y0 = f.subs(x, X0)
        if kind != 'log':
            D2 = sp.nsimplify(2*X0*c + 2*y0*g_*c)
            P = q.part(T(r'<p>Let $D=x^2+y^2$. Find the rate of change of $D$ at the same time.</p>'), 3).ans('value', D2).step(r'$\frac{\mathrm{d}D}{\mathrm{d}t}=2x\frac{\mathrm{d}x}{\mathrm{d}t}+2y\frac{\mathrm{d}y}{\mathrm{d}t}$', 'M1').step(rf'$2\times{X0}\times{c}+2\times{br(tx(y0)) if y0 < 0 else tx(y0)}\times{br(tx(g_*c)) if g_*c < 0 else tx(g_*c)}$', 'A1').step(f'$={tx(D2)}$', 'A1').note('Differentiate both squares with respect to time. You need the value of y at this point.')
        else:
            xm = sp.sqrt(b)
            mx = sp.nsimplify(c*sp.diff(f, x).subs(x, xm))
            P = q.part('<p>Find the exact value of $x$ for which the $y$-coordinate increases at the greatest rate.</p>', 3).ans('value', xm, tx(xm)).step(rf'attempt to differentiate ${df}$', 'M1').step(rf'${fr(f"{2*a*b}-{2*a}x^2", br(f"x^2+{b}")+"^2")}=0$', 'A1').step(f'$x={tx(xm)}$', 'A1').note('The rate is greatest where the gradient is greatest, so differentiate the gradient.')


@family('alg.binomial_exact', 'Binomial expansions and unknown numbers', {'constant_term': ['SL1.9', 'SL1.5'], 'equal_coefficients': ['SL1.9', 'SL2.7'], 'surds': ['SL1.9', 'AHL1.10']}, (1,), 'A', {'constant_term': 3, 'equal_coefficients': 3, 'surds': 3}, points='')
def binomial_exact(q, r, route):
    if route == 'constant_term':
        p1, p2 = r.choice([(2, 1), (1, 2), (1, 1), (3, 1), (2, 2), (1, 3)])
        nn = r.int(4, 9)
        need(nn*p2 % (p1+p2) == 0)
        m = nn*p2//(p1+p2)
        a = r.int(2, 5)
        b = r.choice([1, 1, 2, -1])
        cc = math.comb(nn, m)*a**m*b**(nn-m)
        need(abs(cc) < 9000 and 0 < m < nn)
        xp = lambda p: 'x' if p == 1 else f'x^{p}'
        th = rf'{b if b > 0 else -b}'
        q.stem = T(rf'<p>Consider the expansion of $§$, where $a&gt;0$ and $x\neq0$.</p>', q.g('f', (sp.Symbol('a')*x**p1 + b/x**p2)**nn, rf'\left(a{xp(p1)}{"+" if b > 0 else "-"}{fr(th, xp(p2))}\right)^{{{nn}}}'))
        q.part('<p>Write down the number of terms in the expansion.</p>', 1).ans('value', sp.Integer(nn+1)).step(f'${nn+1}$', 'A1').slip(sp.Integer(nn), 'There is one more term than the power.').note('The number of terms is one more than the power.')
        aa = sp.Symbol('a')
        ce = math.comb(nn, m)*b**(nn-m)
        P = q.part('<p>Show that the constant term is $§$.</p>'.replace('§', q.g('ct', ce*aa**m, f'{cf(ce)}a^{{{m}}}' if m > 1 else f'{cf(ce)}a')), 4).proof()
        P.step(rf'general term: $\binom{{{nn}}}{{r}}{br("a"+xp(p1))}^{{{nn}-r}}{br(("-" if b < 0 else "")+fr(th, xp(p2)))}^r$', 'M1').step(rf'the power of $x$ is ${p1 if p1 > 1 else ""}{br(f"{nn}-r")}-{p2 if p2 > 1 else ""}r=0$, so $r={nn-m}$', 'A1').step(rf'$\binom{{{nn}}}{{{nn-m}}}={math.comb(nn, m)}$', 'A1').step(rf'${math.comb(nn, m)}\times a' + (f'^{{{m}}}' if m > 1 else '') + (rf'\times{br(b) if b < 0 else b}^{{{nn-m}}}$' if b != 1 else '$'), 'A1').step(f'$={cf(ce)}a^{{{m}}}$' if m > 1 else f'$={cf(ce)}a$', 'AG').note('Write the general term, collect the powers of x, and make the total power zero.')
        q.part(T('<p>Given that the constant term is $§$, find the value of $a$.</p>', q.g('cc', cc)), 2).ans('value', sp.Integer(a), f'a={a}').step(f'$a^{{{m}}}={a**m}$' if m > 1 else f'${cf(ce)}a={cc}$', '(M1)').step(f'$a={a}$', 'A1').note('Divide by the coefficient and take the root.')
    elif route == 'equal_coefficients':
        a, p = r.int(2, 5), r.int(1, 4)
        nn = r.int(p+3, 16)
        ratio = R(a*(nn-p), p+1)
        need(ratio != 1 and ratio.q == 1 and p < 4)
        TW = 'twice' if ratio == 2 else '$' + q.g('u', ratio) + '$ times'
        q.stem = T(rf'<p>In the expansion of $§$, where $n\in\mathbb{{Z}}^+$, the coefficient of $x^{{§}}$ is § the coefficient of $x^{{§}}$.</p>'.replace('x^{§}$ is', 'x^{§}$ is'), q.g('f', (1+a*x)**n, rf'\left(1+{a}x\right)^n'), q.g('p1', p+1), TW, q.g('p0', p)) if p > 1 else T(rf'<p>In the expansion of $§$, where $n\in\mathbb{{Z}}^+$, the coefficient of $x^{{§}}$ is § the coefficient of $x$.</p>', q.g('f', (1+a*x)**n, rf'\left(1+{a}x\right)^n'), q.g('p1', p+1), TW)
        P = q.part('<p>Find the value of $n$.</p>', 4).ans('value', sp.Integer(nn), f'n={nn}')
        P.step(rf'$\binom{{n}}{{{p+1}}}\times{a}^{{{p+1}}}={tx(ratio)}\times\binom{{n}}{{{p}}}\times{a}^{{{p}}}$', 'M1A1').step(rf'${fr(f"{a}{br(f"n-{p}")}", p+1)}={tx(ratio)}$', 'A1', (R(a*(nn-p), p+1), ratio)).step(f'$n={nn}$', 'A1').note('Write both coefficients with binomial coefficients. Most of the factorials cancel when you divide.')
        c2 = math.comb(nn, 2)*a*a
        P = q.part(T('<p>Find the coefficient of $x^{§}$ in this expansion.</p>', q.g('two', 2)), 2).ans('value', sp.Integer(c2)).step(rf'$\binom{{{nn}}}{{2}}\times{a}^2$', '(M1)').step(f'$={c2}$', 'A1').slip(sp.Integer(math.comb(nn, 2)*a), f'The number {a} is also squared.').note('Square the coefficient of x as well.')
        need(c2 < 3000)
    else:
        a, d, m = r.int(1, 4), r.choice([2, 3, 5, 7]), r.choice([3, 4])
        s = sp.expand((a+sp.sqrt(d))**m)
        A, B = s.as_coeff_Add()[0], sp.nsimplify((s-s.as_coeff_Add()[0])/sp.sqrt(d))
        need(A < 900)
        ap = str(a)
        q.stem = T(rf'<p>It is given that $§=p+q\sqrt{{§}}$, where $p,\,q\in\mathbb{{Z}}$.</p>', q.g('f', (a+sp.sqrt(d))**m, rf'\left({a}+\sqrt{{{d}}}\right)^{m}', ), q.g('d', d))
        P = q.part('<p>Find the value of $p$ and the value of $q$.</p>', 4).ans('tuple', (A, B), f'p={A},\\;q={B}', names=('p', 'q')).step('attempt to use the binomial theorem', '(M1)')
        pw = lambda e: '' if e == 1 else f'^{e}'
        terms = [rf'{math.comb(m, i)}\times{a}{pw(m-i)}\times' + (rf'\sqrt{{{d}}}' if i == 1 else rf'{br(rf"\sqrt{{{d}}}")}^{i}') for i in range(1, m)]
        P.step('$' + f'{a}^{m}+' + '+'.join(terms) + rf'+{br(rf"\sqrt{{{d}}}")}^{m}$', 'A1').step(f'$p={A},\\;q={B}$', 'A1A1').note('Even powers of the square root are integers. Odd powers leave one square root.')
        P = q.part(T(rf'<p>Hence write down the value of $§$ in the form $p+q\sqrt{{§}}$.</p>', q.g('f2', (a-sp.sqrt(d))**m, rf'\left({a}-\sqrt{{{d}}}\right)^{m}'), q.g('d', d)), 1).ans('value', A-B*sp.sqrt(d), tx(A-B*sp.sqrt(d))).step(f'${tx(A-B*sp.sqrt(d))}$', 'A1').note('Only the odd powers of the square root change their sign.')
        P = q.part(T(rf'<p>Show that $\left(§+\sqrt{{§}}\right)^{{§}}+\left(§-\sqrt{{§}}\right)^{{§}}$ is an even integer.</p>', *[q.g(w, v) for w, v in (('a', a), ('d', d), ('m', m), ('a', a), ('d', d), ('m', m))]), 2).proof().step(f'the parts with the square root cancel, so the sum is $2\\times{A}={2*A}$', 'M1A1').note('Add the two expansions. The square roots cancel.')


@family('func.images_exact', 'Images of graphs and points', {'sequence': ['SL2.11', 'SL2.6'], 'points': ['SL2.11', 'AHL2.16', 'SL2.3'], 'curves': ['SL2.11', 'SL2.9', 'SL1.7']}, (1,), 'A', {'sequence': 3, 'points': 3, 'curves': 4}, points='AB')
def images_exact(q, r, route):
    if route == 'sequence':
        a, p, s = r.choice([2, 3, 4, R(1, 2)]), r.nz(-6, 6), r.nz(-8, 8)
        h0, k0 = r.nz(-5, 5), r.nz(-6, 6)
        f = sp.expand((x-h0)**2+k0)
        g_ = sp.expand(a*(x-p-h0)**2 + a*k0 + s)
        qt = lambda e: lin([(e.coeff(x, 2), 'x^2'), (e.coeff(x, 1), 'x'), (e.subs(x, 0), '')])
        need(h0+p != 0 and a*k0+s != 0)
        q.stem = T(r'<p>Let $f(x)=§$, for $x\in\mathbb{R}$.</p>', q.g('f', f, qt(f)))
        q.part(T(r'<p>Find the coordinates of the vertex of the graph of $f$.</p>'), 2).ans('tuple', (h0, k0), co((h0, k0))).step('attempt to complete the square, or to use the axis of symmetry', '(M1)').step(f'${co((h0, k0))}$', 'A1').note('Complete the square, or use x = −b/(2a) and then find y.')
        ve = rf'\begin{{pmatrix}}{p}\\{s}\end{{pmatrix}}'
        P = q.part(T(r'<p>The graph of $f$ is stretched parallel to the $y$-axis with scale factor $§$, and then translated by the vector $§$. The result is the graph of $g$. Find $g(x)$ in the form $ax^{§}+bx+c$.</p>', q.g('a', R(a)), q.g('v', (p, s), ve), S('2')), 4).ans('expr', g_, qt(g_))
        P.step(rf'after the stretch the vertex is at ${co((h0, a*k0))}$', '(M1)').step(rf'after the translation the vertex is at ${co((h0+p, a*k0+s))}$', 'A1').step(rf'$g(x)={cf(R(a))}{br(L1(1, -h0-p))}^2{signed(a*k0+s)}$', 'A1').step(f'$={qt(g_)}$', 'A1').slip(sp.expand(a*(f.subs(x, x-p)+s)), 'The translation comes after the stretch, so the vertical shift is not multiplied by the scale factor.').note('Follow the vertex through both steps, in the right order. The scale factor is the new coefficient of x².')
    elif route == 'points':
        a, b = r.nz(-7, 7), r.nz(-9, 9)
        m, c1, c2, d = r.choice([2, 3]), r.choice([2, 3, -2, -1]), r.nz(-5, 5), r.nz(-6, 6)
        need(b*c1+d != 0)
        q.stem = T('<p>The graph of $y=f(x)$ passes through the point $A§$.</p>', q.g('A', (a, b), co((a, b))))
        c1t = {-1: '-'}.get(c1) or q.g('c1', c1)
        P = q.part(T('<p>Find the coordinates of the point on the graph of $y=§f(x§)§$ that corresponds to $A$.</p>', c1t, q.g('c2', c2, signed(c2)), q.g('d', d, signed(d))), 3).ans('tuple', (a-c2, c1*b+d), co((a-c2, c1*b+d))).step(f'$x{signed(c2)}={a}$', '(M1)').step(f'$x={a-c2}$', 'A1').step(f'${co((a-c2, c1*b+d))}$', 'A1', (c1*b+d, c1*b+d)).slip((a+c2, c1*b+d), 'The change inside the bracket moves the graph the opposite way.').note('Make the inside of the bracket equal to the old x-coordinate. Then change the y-coordinate.')
        P = q.part(T('<p>Write down the coordinates of the point on the graph of $y=f(§x)$ that corresponds to $A$.</p>', q.g('m2', m)), 1).ans('tuple', (R(a, m), b), co((R(a, m), b))).step(f'${co((R(a, m), b))}$', 'A1').slip((a*m, b), 'The graph is squeezed towards the y-axis, so divide by the number.').note('The inside must equal the old x-coordinate, so divide it.')
        P = q.part(r'<p>The function $f$ has an inverse. Write down the coordinates of a point on the graph of $y=\dfrac{1}{f^{-1}(x)}$.</p>'.replace(r'\dfrac{1}', r'\dfrac{' + S('1') + '}').replace('-1}', S('-1') + '}'), 2).ans('tuple', (b, R(1, a)), co((b, R(1, a)))).step(f'$f^{{-1}}({b})={a}$', '(M1)').step(f'${co((b, R(1, a)))}$', 'A1').slip((R(1, a), b), 'The inverse exchanges the coordinates first.').note('Exchange the coordinates for the inverse function, and then take the reciprocal of the new y-coordinate.')
    else:
        a, b = r.int(2, 5), r.int(2, 9)
        kind = r.choice(['exp', 'ln'])
        if kind == 'exp':
            p, s = r.nz(-4, 4), r.nz(-6, 6)
            g_ = sp.exp(x-p)+s
            gt_ = EX(L1(1, -p)) + signed(s)
            q.stem = T(rf'<p>The graph of $y=§$ is mapped to the graph of $y=§$ by a translation.</p>', q.g('f', sp.exp(x), EX('x')), q.g('g', g_, gt_))
            q.part('<p>Write down the vector of this translation.</p>', 2).ans('tuple', (p, s), rf'\begin{{pmatrix}}{p}\\{s}\end{{pmatrix}}').step(rf'$\begin{{pmatrix}}{p}\\{s}\end{{pmatrix}}$', 'A1A1').note('A change of x inside the function moves the graph the opposite way.')
            P = q.part(T(r'<p>The same graph can also be made from the graph of $y=§$ by a stretch parallel to the $y$-axis with scale factor $k$, and then a translation parallel to the $y$-axis. Find the exact value of $k$.</p>', q.g('f', sp.exp(x), EX('x'))), 2).ans('value', sp.exp(-p), EX(-p)).step(rf'${EX(L1(1, -p))}={EX("x")}\times{EX(-p)}$', '(M1)').step(f'$k={EX(-p)}$', 'A1').note('Use a rule of exponents to change the horizontal shift into a factor.')
            if s < 0:
                P = q.part(T('<p>Find the exact $x$-coordinate of the point where the graph of $y=§$ crosses the $x$-axis.</p>', q.g('g', g_, gt_)), 2).ans('value', p+sp.log(-s), f'{p}+\\ln {-s}' if s != -1 else str(p)).step(f'${EX(L1(1, -p))}={-s}$', '(M1)').step(f'$x={p}+\\ln {-s}$' if s != -1 else f'$x={p}$', 'A1').note('Put y equal to zero and take logarithms.')
            else:
                P = q.part('<p>Write down the equation of the horizontal asymptote and the range of the new function.</p>', 2).ans('region', [(s, sp.oo)], f'y{GT}{s}').step(f'asymptote $y={s}$', 'A1').step(f'range $y{GT}{s}$', 'A1').note('The asymptote of the original graph is the x-axis. It moves with the graph.')
        else:
            q.stem = T(r'<p>Let $f(x)=\ln x$ and $g(x)=§$, for $x&gt;0$.</p>', q.g('g', sp.log(b*x**a), rf'\ln{br(f"{b}x^{a}")}'))
            q.part(T(r'<p>Show that $g(x)=§f(x)+\ln §$.</p>', q.g('a', a), q.g('b', b)), 2).proof().step(rf'$\ln {b}+\ln{br(f"x^{a}")}$', 'M1').step(rf'$\ln {b}+{a}\ln x$', 'A1').step(rf'$={a}f(x)+\ln {b}$', 'AG').note('Use the rule for a product first, and then the rule for a power.')
            q.part('<p>Describe a sequence of two transformations that maps the graph of $f$ to the graph of $g$.</p>', 3).proof().step(f'a stretch parallel to the $y$-axis with scale factor ${a}$', 'A1A1').step(rf'then a translation of $\ln {b}$ units parallel to the $y$-axis', 'A1').note('Say the type, the direction and the size of each transformation. The order matters.')
            P = q.part('<p>Find the exact $x$-coordinate of the point where the graphs of $f$ and $g$ meet.</p>', 3).ans('value', R(b)**R(-1, a-1), tx(sp.nsimplify(R(b)**R(-1, a-1)))).step(rf'${a}\ln x+\ln {b}=\ln x$', 'M1').step((rf'${cf(a-1)}\ln x=-\ln {b}$'), 'A1').step(f'$x={tx(sp.nsimplify(R(b)**R(-1, a-1)))}$', 'A1').note('Collect the logarithms of x on one side.')


@family('trig.compound_exact', 'Compound angles and combined waves', {'r_form': ['AHL3.10', 'SL3.8', 'SL3.7'], 'tan_sum': ['AHL3.10', 'AHL3.9'], 'product': ['AHL3.10', 'AHL3.11', 'SL3.6']}, (1,), 'A', {'r_form': 4, 'tan_sum': 3, 'product': 4}, points='')
def compound_exact(q, r, route):
    if route == 'r_form':
        c = r.int(1, 6)
        al = r.choice([pi/6, pi/4, pi/3])
        Rr = 2*c if al != pi/4 else c*sp.sqrt(2)
        a, b = sp.nsimplify(Rr*sp.cos(al)), sp.nsimplify(Rr*sp.sin(al))
        sg = r.choice([1, -1])
        f = a*sp.sin(x) + sg*b*sp.cos(x)
        ct = lambda v: '' if v == 1 else tx(v)
        ft = rf'{ct(a)}\sin x{"+" if sg > 0 else "-"}{ct(b)}\cos x'
        rtx = rf'{tx(Rr)}\sin\left(x{"+" if sg > 0 else "-"}{tx(al)}\right)'
        q.stem = T(r'<p>Let $f(x)=§$, for $§\leq x\leq§$.</p>', q.g('f', f, ft), S('0'), q.g('hi', 2*pi))
        P = q.part(T(rf'<p>Express $f(x)$ in the form $R\sin(x{"+" if sg > 0 else "-"}\alpha)$, where $R&gt;0$ and $§&lt;\alpha&lt;§$.</p>', S('0'), S(r'\frac{\pi}{2}')), 4).ans('tuple', (Rr, al), rf'R={tx(Rr)},\;\alpha={tx(al)}', names=('R', 'α')).step(rf'$R\cos\alpha={tx(a)}$ and $R\sin\alpha={tx(b)}$', 'M1').step(rf'$R=\sqrt{{{tx(a**2)}+{tx(b**2)}}}={tx(Rr)}$', 'A1').step(rf'$\tan\alpha={tx(sp.nsimplify(b/a))}$', '(A1)').step(rf'$R={tx(Rr)},\;\alpha={tx(al)}$', 'A1').note('Expand the sine of the sum and compare the coefficients of sin x and cos x.')
        xm = pi/2 - sg*al
        P = q.part('<p>Write down the greatest value of $f$, and find the value of $x$ at which it occurs.</p>', 2).ans('tuple', (Rr, xm), rf'{tx(Rr)},\;x={tx(xm)}', names=('greatest value', 'x')).step(rf'${tx(Rr)},\;x={tx(xm)}$', 'A1A1').note('The sine is at most 1. Find where its angle is a right angle.')
        h = Rr/2
        s = [v for v in (pi/6 - sg*al, 5*pi/6 - sg*al, 13*pi/6 - sg*al) if 0 <= v <= 2*pi]
        need(len(s) == 2)
        P = q.part(T('<p>Solve $f(x)=§$.</p>', q.g('h', h)), 3).ans('set', s, r',\;'.join(f'x={tx(v)}' for v in s)).step(rf'$\sin\left(x{"+" if sg > 0 else "-"}{tx(al)}\right)=\frac{{1}}{{2}}$', 'M1').step('$' + r',\;'.join(f'x={tx(v)}' for v in s) + '$', 'A1A1').note('Use the new form of f. Find the angles in the bracket first, for the whole interval.')
    elif route == 'tan_sum':
        a, b = r.choice([(2, 3), (R(1, 2), R(1, 3)), (R(1, 2), 3), (R(1, 3), 2), (R(1, 4), R(3, 5)), (R(2, 3), R(1, 5)), (R(3, 4), R(1, 7)), (4, R(5, 3)), (R(3, 2), 5), (R(2, 5), R(3, 7)), (R(5, 6), R(1, 11)), (2, R(1, 3)), (R(1, 4), 5), (R(3, 8), R(2, 5)), (R(4, 3), R(1, 2)), (3, R(1, 4)), (R(5, 2), R(1, 3)), (4, R(2, 3))])
        a, b = R(a), R(b)
        s = (a+b)/(1-a*b)
        q.stem = T(r'<p>The acute angles $A$ and $B$ are such that $\tan A=§$ and $\tan B=§$.</p>'.replace('$A$', '$\\mathit{A}$').replace('$B$', '$\\mathit{B}$').replace(r'\tan A', r'\tan \mathit{A}').replace(r'\tan B', r'\tan \mathit{B}'), q.g('a', a), q.g('b', b))
        AB = r'\mathit{A}+\mathit{B}'
        P = q.part(rf'<p>Find the value of $\tan({AB})$.</p>', 2).ans('value', s).step(rf'$\frac{{{tx(a)}+{tx(b)}}}{{1-{br(tx(a))}{br(tx(b))}}}$', 'M1').step(f'$={tx(s)}$', 'A1').note('Use the compound angle formula for tan.')
        if s in (1, -1):
            v = pi/4 if s == 1 else 3*pi/4
            P = q.part(rf'<p>Hence find the exact value of ${AB}$, in radians.</p>', 2).ans('value', v, tx(v)).step(rf'$0{LT}{AB}{LT}\pi$', 'R1').step(f'${AB}={tx(v)}$', 'A1').note('The two angles are acute, so their sum is between 0 and π. Choose the angle in this interval.')
        else:
            P = q.part(rf'<p>Determine whether ${AB}$ is acute or obtuse. Give a reason for your answer.</p>', 2).proof().step(rf'$0{LT}{AB}{LT}\pi$ and $\tan({AB})$ is {"positive" if s > 0 else "negative"}', 'R1').step(f'the angle is {"acute" if s > 0 else "obtuse"}', 'A1').note('The tangent of an obtuse angle is negative.')
        c2 = (1-a*a)/(1+a*a)
        P = q.part(r'<p>Find the value of $\cos §\mathit{A}$.</p>'.replace('§', S('2')), 3).ans('value', c2).step(rf'$\sec^2\mathit{{A}}=1+{br(tx(a)) if a.q > 1 else tx(a)}^2={tx(1+a*a)}$', '(M1)').step(rf'$\cos^2\mathit{{A}}={tx(1/(1+a*a))}$', 'A1').step(rf'$\cos 2\mathit{{A}}=2\times{tx(1/(1+a*a))}-1={tx(c2)}$', 'A1').note('Find cos² from the identity with sec² and tan². Then use a double angle formula.')
    else:
        P1, Q1 = r.choice([(3, 1), (5, 1), (4, 2), (5, 3), (7, 1), (6, 2), (7, 3)])
        u, v = R(P1+Q1, 2), R(P1-Q1, 2)
        need(u.q == 1 and v.q == 1)
        mt = lambda c: '' if c == 1 else str(c)
        q.stem = ''
        q.part(T(rf'<p>Show that $\sin(\alpha+\beta)+\sin(\alpha-\beta)\equiv§\sin\alpha\cos\beta$.</p>', S('2')), 2).proof().step(r'$\sin\alpha\cos\beta+\cos\alpha\sin\beta+\sin\alpha\cos\beta-\cos\alpha\sin\beta$', 'M1A1').step(r'$=2\sin\alpha\cos\beta$', 'AG').note('Expand both terms with the compound angle formulas and collect.')
        lhs = sp.sin(P1*x) + sp.sin(Q1*x)
        P = q.part(T(rf'<p>Hence solve $§=0$, for $§&lt;x&lt;§$.</p>', q.g('f', lhs, rf'\sin {P1}x+\sin {mt(Q1)}x'), S('0'), q.g('hi', pi)), 5)
        s = sorted({R(i, int(u)) for i in range(1, int(u))} | {R(2*i+1, 2*int(v)) for i in range(int(v))})
        need(2 <= len(s) <= 5)
        s = [w*pi for w in s]
        tt = r',\;'.join(f'x={tx(w)}' for w in s)
        P.ans('set', s, tt).step(rf'$\alpha={mt(u)}x$ and $\beta={mt(v)}x$', '(M1)').step(rf'$2\sin {mt(u)}x\cos {mt(v)}x=0$', 'A1').step(rf'$\sin {mt(u)}x=0$ or $\cos {mt(v)}x=0$', 'M1').step(f'${tt}$', 'A2').step('<i>Award A1 if at least half of the solutions are correct.</i>').note('Choose α and β so that their sum and difference are the two angles. Then the product is zero when one factor is zero.')
