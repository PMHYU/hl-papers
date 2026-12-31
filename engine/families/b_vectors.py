import itertools
import sympy as sp
from ..core import family, need, S
from ..tex import tx, signed, lin

R = sp.Rational
V = lambda *a: sp.Matrix(a)
co = lambda v: '(' + r',\,'.join(tx(c) for c in v) + ')'
col = lambda v: tx(tuple(v))
plane = lambda n: lin([(n[0], 'x'), (n[1], 'y'), (n[2], 'z')])
prim = lambda n: n / sp.gcd_list(list(n))
X = sp.symbols('x y z')


def small(r, m=3):
    return V(*[r.randint(-m, m) for _ in range(3)])


def posn(n):
    return n if next(c for c in n if c) > 0 else -n


def into(n, P, d):
    return lin([(c, rf'\left({lin([(P[i], ""), (d[i], chr(92)+"lambda")])}\right)') for i, c in enumerate(n) if c])


@family('vec.lines_planes', 'Lines and planes',
        {'reflection': ['AHL3.16', 'AHL3.17', 'AHL3.14', 'AHL3.18'], 'three_planes': ['AHL3.18', 'AHL3.17', 'AHL3.13', 'AHL1.16'],
         'skew_lines': ['AHL3.15', 'AHL3.14', 'AHL3.16']}, (1,), 'B', {'reflection': 3, 'three_planes': 4, 'skew_lines': 4}, points='ABCDPQ')
def lines_planes(q, r, route):
    if route == 'reflection':
        A, u, v = small(r, 4), small(r, 3), small(r, 3)
        N = u.cross(v)
        need(any(N) and max(map(abs, N)) <= 14 and list(N).count(0) <= 1)
        g = sp.gcd_list(list(N))
        n = posn(N / g)
        need(max(map(abs, n)) <= 5)
        B, C = A + u, A + v
        i, j, m = r.randint(-1, 2), r.randint(-1, 2), r.nz(-2, 2)
        F = A + i*u + j*v
        D = F + m*n
        D2 = F - m*n
        need(max(map(abs, list(B) + list(C) + list(D) + list(D2))) <= 12 and (i, j) not in ((0, 0), (1, 0), (0, 1)))
        d = n.dot(A)
        ar = sp.sqrt(N.dot(N))/2
        vol = abs(sp.Integer(m)*g*n.dot(n))/6
        q.stem = f'<p>Consider the points $A{q.g("A", tuple(A), co(A))}$, $B{q.g("B", tuple(B), co(B))}$ and $C{q.g("C", tuple(C), co(C))}$.</p>'
        a = q.part(r'<p>Find $\overrightarrow{AB}\times\overrightarrow{AC}$.</p>', 4).ans('tuple', tuple(N), col(N))
        a.step(rf'$\overrightarrow{{AB}}={col(u)}$, &nbsp; $\overrightarrow{{AC}}={col(v)}$', 'A1A1').step('attempt to find the vector product', '(M1)').step(f'$={col(N)}$', 'A1')
        a.slip(tuple(-N), 'Your vector points the opposite way. You found AC × AB. Order matters in a vector product.')
        a.slip((N[0], -N[1], N[2]), 'The middle component has the wrong sign. That is the classic slip in a vector product.')
        a.note('Check a vector product in seconds: its scalar product with each original vector must be zero.')
        b = q.part('<p>Hence find the exact area of triangle $ABC$.</p>', 2).ans('value', ar)
        b.step(r'attempt to use area $=\frac{1}{2}\left|\overrightarrow{AB}\times\overrightarrow{AC}\right|$', 'M1').step(rf'$=\frac{{1}}{{2}}\sqrt{{{N.dot(N)}}}' + (f'\\;\\left(={tx(ar)}\\right)' if tx(ar) != rf'\frac{{\sqrt{{{N.dot(N)}}}}}{{2}}' else rf'\;\left(={tx(ar)}\right)') + '$', 'A1', (ar**2, R(N.dot(N), 4)))
        b.slip(2*ar, 'That is the area of the parallelogram. A triangle is half of it.')
        c = q.part('<p>Find the Cartesian equation of the plane $\\Pi$ that contains $A$, $B$ and $C$.</p>', 2)
        pe = plane(n) + f'={d}'
        c.ans('eqn', n.dot(V(*X)) - d, pe)
        c.step(f'attempt to use $\\boldsymbol{{r}}\\cdot\\boldsymbol{{n}}=\\boldsymbol{{a}}\\cdot\\boldsymbol{{n}}$ with their normal vector', 'M1').step(f'${pe}$', 'A1', (n.dot(B), d), (n.dot(C), d))
        c.note('Substitute all three points into your plane equation. If any fails, the normal vector is wrong.')
        e = q.part(f'<p>The point $D$ has coordinates ${q.g("D", tuple(D), co(D))}$. The line $L$ passes through $D$ and is perpendicular to $\\Pi$.</p><p>Write down a vector equation of $L$.</p>', 2, sub='i')
        le = rf'\boldsymbol{{r}}={col(D)}+\lambda{col(n)}'
        e.ans('line', (tuple(D), tuple(n)), le).step(f'${le}$', 'A1A1').step('<i>Award <b>A1</b> for each vector. Award at most <b>A1A0</b> if “$\\boldsymbol{r}=$” is missing.</i>')
        e.note('Always write r = … ; leaving it out costs a mark.')
        f = q.part('<p>Find the coordinates of the point where $L$ meets $\\Pi$.</p>', 4, sub='ii').ans('tuple', tuple(F), co(F))
        f.step(f'attempt to substitute the coordinates of a general point on $L$ into the equation of $\\Pi$', 'M1')
        f.step('$' + into(n, D, n) + f'={d}$', 'A1', (n.dot(D - m*n), d))
        f.step(f'$\\lambda={-m}$', 'A1', (n.dot(D) - m*n.dot(n), d)).step(f'${co(F)}$', 'A1')
        f.slip(tuple(D + m*n), 'Your λ has the wrong sign. Check the step where you solve for λ.')
        h = q.part("<p>The point $D'$ is the reflection of $D$ in $\\Pi$. Find the coordinates of $D'$.</p>", 2).ans('tuple', tuple(D2), co(D2))
        h.step(f'recognises that the parameter is doubled, $\\lambda={-2*m}$, or uses the midpoint of $DD\'$', '(M1)', ((D+D2)[0]/2, F[0]), ((D+D2)[2]/2, F[2])).step(f'${co(D2)}$', 'A1')
        h.slip(tuple(F), 'That is the foot of the perpendicular. The reflection is the same distance again on the other side.')
        h.note('Reflection in a plane: go to the foot of the perpendicular, then the same step again. So λ doubles.')
        w = q.part('<p>Find the volume of the tetrahedron $ABCD$.</p>', 3).ans('value', vol)
        w.step(f'attempt to find the distance from $D$ to $\\Pi$: ${"" if abs(m) == 1 else abs(m)}\\sqrt{{{n.dot(n)}}}$', '(M1)', ((D-F).dot(D-F), m*m*n.dot(n)))
        w.step(rf'$V=\frac{{1}}{{3}}\times\frac{{\sqrt{{{N.dot(N)}}}}}{{2}}\times {"" if abs(m) == 1 else abs(m)}\sqrt{{{n.dot(n)}}}$', '(A1)', (ar*abs(m)*sp.sqrt(n.dot(n))/3, vol)).step(f'$={tx(vol)}$', 'A1')
        w.slip(3*vol, 'You left out the factor 1/3 for a pyramid.').slip(2*vol, 'You used the area of the parallelogram instead of the triangle.')
        w.note('Volume of a pyramid = ⅓ × base area × perpendicular height. Both have already been found in earlier parts.')

    elif route == 'three_planes':
        angs = {R(1, 4): sp.pi/6, R(1, 2): sp.pi/4, R(3, 4): sp.pi/3}
        for _ in range(300):
            n1, d = small(r, 3), small(r, 3)
            if any(n1) and any(d) and n1.dot(d) and R(n1.dot(d)**2, n1.dot(n1)*d.dot(d)) in angs and sp.gcd_list(list(n1)) == 1 and sp.gcd_list(list(d)) == 1:
                break
        else:
            need(False)
        n1 = posn(n1)
        th = angs[R(n1.dot(d)**2, n1.dot(n1)*d.dot(d))]
        n2 = n1.cross(d)
        need(any(n2))
        n2 = posn(prim(n2))
        need(max(map(abs, n2)) <= 7 and list(n1).count(0) <= 1 and list(n2).count(0) <= 1)
        P, l0 = small(r, 4), r.nz(-2, 3)
        A = P - l0*d
        d1, d2 = n1.dot(P), n2.dot(P)
        al, be = r.choice([1, 1, 2, -1]), r.choice([1, -1, 2])
        n3 = al*n1 + be*n2
        need(max(map(abs, n3)) <= 9 and list(n3).count(0) <= 1 and sp.gcd_list(list(n3)) == 1 and n3 not in (n1, n2) and max(map(abs, A)) <= 9)
        kv = al*d1 + be*d2
        sn = sp.sqrt(R(n1.dot(d)**2, n1.dot(n1)*d.dot(d)))
        q.stem = (f'<p>The line $L$ has vector equation $\\boldsymbol{{r}}={q.g("A", tuple(A), col(A))}+\\lambda{q.g("d", tuple(d), col(d))}$, where $\\lambda\\in\\mathbb{{R}}$.</p>'
                  f'<p>The plane $\\Pi_{S("1")}$ has equation ${q.g("n1", n1.dot(V(*X)), plane(n1))}={q.g("d1", d1)}$.</p>')
        a = q.part(f'<p>Find the coordinates of $P$, the point of intersection of $L$ and $\\Pi_{S("1")}$.</p>', 4).ans('tuple', tuple(P), co(P))
        a.step('attempt to substitute a general point of $L$ into the equation of $\\Pi_1$', 'M1')
        a.step('$' + into(n1, A, d) + f'={d1}$', 'A1', (n1.dot(A + l0*d), d1))
        a.step(f'$\\lambda={l0}$', 'A1').step(f'$P{co(P)}$', 'A1').slip(tuple(A - l0*d), 'Your λ has the wrong sign.')
        a.note('Check by putting your point back into the plane equation.')
        b = q.part(f'<p>Find the acute angle between $L$ and $\\Pi_{S("1")}$, giving your answer in radians.</p>', 4).ans('value', th)
        b.step('attempt to use the scalar product of the direction of $L$ and the normal to $\\Pi_1$', 'M1')
        b.step(rf'$\frac{{\left|{n1.dot(d)}\right|}}{{\sqrt{{{n1.dot(n1)}}}\sqrt{{{d.dot(d)}}}}}={tx(sn)}$', 'A1', (R(n1.dot(d)**2, n1.dot(n1)*d.dot(d)), sn**2))
        b.step(f'recognises that this is $\\sin\\theta$, where $\\theta$ is the angle between $L$ and $\\Pi_1$', '(M1)').step(rf'$\theta={tx(th)}$', 'A1', (sp.sin(th), sn))
        if th != sp.pi/4:
            b.slip(sp.pi/2 - th, 'That is the angle between the line and the normal. Subtract it from π/2 to get the angle with the plane.')
        b.note('Line with a plane: the scalar product with the normal gives sin θ, not cos θ.')
        c = q.part(f'<p>The plane $\\Pi_{S("2")}$ contains $L$ and is perpendicular to $\\Pi_{S("1")}$.</p><p>Find the Cartesian equation of $\\Pi_{S("2")}$.</p>', 4)
        p2 = plane(n2) + f'={d2}'
        c.ans('eqn', n2.dot(V(*X)) - d2, p2)
        cr = n1.cross(d)
        c.step('recognises that the normal to $\\Pi_2$ is perpendicular to both the direction of $L$ and the normal to $\\Pi_1$', '(M1)')
        c.step(rf'${col(n1)}\times{col(d)}={col(cr)}$', 'A1', (cr.dot(n1), 0), (cr.dot(d), 0)).step('attempt to use a point on $L$ to find the constant', '(M1)').step(f'${p2}$', 'A1', (n2.dot(A), d2), (n2.dot(P), d2), (n2.dot(n1), 0))
        c.note('Π₂ contains the direction of L and the normal of Π₁, so their vector product is its normal.')
        e = q.part(f'<p>The plane $\\Pi_{S("3")}$ has equation ${q.g("n3", n3.dot(V(*X)), plane(n3))}=k$, where $k\\in\\mathbb{{R}}$.</p>'
                   f'<p>Show that the three planes do not intersect at a unique point for any value of $k$.</p>', 3, sub='i').proof()
        e.step('attempt to eliminate one variable, or to express one normal vector in terms of the other two', 'M1')
        cof = lambda c_, s: ('' if c_ == 1 else '-' if c_ == -1 else str(c_)) + s
        e.step(rf'${col(n3)}={cof(al, col(n1))}{"+" if be > 0 else ""}{cof(be, col(n2))}$', 'A1', *[(n3[i_], al*n1[i_] + be*n2[i_]) for i_ in range(3)])
        e.step('the left-hand side of the third equation is a combination of the other two, so there are either no solutions or infinitely many solutions', 'R1')
        e.step('hence there is no unique point of intersection', 'AG')
        f = q.part('<p>Find the value of $k$ for which the three planes intersect in a line.</p>', 2, sub='ii').ans('value', kv)
        f.step(f'$k={al}\\times {d1 if d1 >= 0 else f"({d1})"}{be:+d}\\times {d2 if d2 >= 0 else f"({d2})"}$ &nbsp; <b>or</b> &nbsp; substitutes the coordinates of $P$', '(M1)', (al*d1 + be*d2, kv), (n3.dot(P), kv)).step(f'$k={kv}$', 'A1')
        f.note('P lies on both Π₁ and Π₂. If the planes share a line, P must also lie on Π₃, which is the quickest route to k.')

    else:
        for _ in range(200):
            d1, d2 = small(r, 3), small(r, 3)
            cr = d1.cross(d2)
            if any(cr) and sp.gcd_list(list(d1)) == 1 and sp.gcd_list(list(d2)) == 1:
                n = posn(prim(cr))
                if max(map(abs, n)) <= 5 and list(n).count(0) <= 1:
                    break
        else:
            need(False)
        P, m, s, t = small(r, 3), r.nz(-2, 2), r.nz(-2, 2), r.nz(-2, 2)
        Q = P + m*n
        A, B = P - s*d1, Q - t*d2
        need(max(map(abs, list(A) + list(B))) <= 9)
        best = None
        for i, j in itertools.combinations(range(3), 2):
            M = sp.Matrix([[d1[i], -d2[i]], [d1[j], -d2[j]]])
            if M.det() != 0:
                sol = M.solve(sp.Matrix([B[i]-A[i], B[j]-A[j]]))
                if max(sol[0].q, sol[1].q) <= 2 and (best is None or sol[0].q + sol[1].q < best[2][0].q + best[2][1].q):
                    best = (i, j, sol)
        need(best)
        i, j, sol = best
        o = ({0, 1, 2} - {i, j}).pop()
        lhs, rhs = A[o] + sol[0]*d1[o], B[o] + sol[1]*d2[o]
        need(lhs != rhs)
        dist = abs(m)*sp.sqrt(n.dot(n))
        q.stem = (f'<p>The lines $L_{S("1")}$ and $L_{S("2")}$ have vector equations</p><p class="eq">$L_{S("1")}:\\ \\boldsymbol{{r}}={q.g("A", tuple(A), col(A))}+\\lambda{q.g("d1", tuple(d1), col(d1))}\\qquad '
                  f'L_{S("2")}:\\ \\boldsymbol{{r}}={q.g("B", tuple(B), col(B))}+\\mu{q.g("d2", tuple(d2), col(d2))}$,</p><p>where $\\lambda,\\,\\mu\\in\\mathbb{{R}}$.</p>')
        a = q.part(f'<p>Show that $L_{S("1")}$ and $L_{S("2")}$ are skew.</p>', 6).proof()
        eq = lambda k_: f'{lin([(A[k_], ""), (d1[k_], chr(92)+"lambda")])}={lin([(B[k_], ""), (d2[k_], chr(92)+"mu")])}'
        a.step('the direction vectors are not multiples of each other, so the lines are not parallel', 'R1', lambda: any(cr))
        a.step(f'attempt to equate at least two components: ${eq(i)}$, &nbsp; ${eq(j)}$', 'M1')
        a.step(f'attempt to solve their equations', 'M1').step(f'$\\lambda={tx(sol[0])}$, $\\mu={tx(sol[1])}$', 'A1', (A[i]+sol[0]*d1[i], B[i]+sol[1]*d2[i]), (A[j]+sol[0]*d1[j], B[j]+sol[1]*d2[j]))
        a.step(f'in the remaining equation, ${eq(o)}$: left-hand side $={tx(lhs)}$ and right-hand side $={tx(rhs)}$', 'A1', (A[o]+sol[0]*d1[o], lhs), (B[o]+sol[1]*d2[o], rhs))
        a.step('the equations are inconsistent, so the lines do not intersect', 'R1', lambda: lhs != rhs).step('hence the lines are skew', 'AG')
        a.note('Skew needs two statements: not parallel, and no point of intersection. Each one carries a reasoning mark.')
        b = q.part('<p>Find a vector that is perpendicular to both lines.</p>', 2)
        b.ans('line', ((0, 0, 0), tuple(cr)), col(cr))
        b.step(rf'attempt to find ${col(d1)}\times{col(d2)}$', 'M1').step(f'$={col(cr)}$ &nbsp; (or any non-zero multiple)', 'A1', (cr.dot(d1), 0), (cr.dot(d2), 0))
        c = q.part(f'<p>The point $P$ lies on $L_{S("1")}$ and the point $Q$ lies on $L_{S("2")}$ such that $[PQ]$ is perpendicular to both lines.</p><p>Find the coordinates of $P$ and the coordinates of $Q$.</p>', 7)
        c.ans('tuple', tuple(P), 'P' + co(P)).ans('tuple', tuple(Q), 'Q' + co(Q))
        W = B - A
        c.step(rf'$\overrightarrow{{PQ}}={col(W)}+\mu{col(d2)}-\lambda{col(d1)}$', 'A1')
        c.step(r'attempt to use $\overrightarrow{PQ}\cdot\boldsymbol{d}_1=0$ and $\overrightarrow{PQ}\cdot\boldsymbol{d}_2=0$', 'M1')
        c.step(f'${lin([(d1.dot(d2), chr(92)+"mu"), (-d1.dot(d1), chr(92)+"lambda"), (W.dot(d1), "")])}=0$', 'A1', (d1.dot(d2)*t - d1.dot(d1)*s + W.dot(d1), 0))
        c.step(f'${lin([(d2.dot(d2), chr(92)+"mu"), (-d1.dot(d2), chr(92)+"lambda"), (W.dot(d2), "")])}=0$', 'A1', (d2.dot(d2)*t - d1.dot(d2)*s + W.dot(d2), 0))
        c.step(f'$\\lambda={s}$, $\\mu={t}$', 'A1').step(f'$P{co(P)}$', 'A1').step(f'$Q{co(Q)}$', 'A1')
        c.alt('using a multiple of the common perpendicular').step(rf'$\overrightarrow{{PQ}}={col(W)}+\mu{col(d2)}-\lambda{col(d1)}$', 'A1').step(rf'attempt to set $\overrightarrow{{PQ}}=k{col(cr)}$ and form three equations', 'M1')
        c.step(f'three correct equations in $\\lambda$, $\\mu$ and $k$', 'A1A1').step(f'$\\lambda={s}$, $\\mu={t}$', 'A1', *[(W[i_] + t*d2[i_] - s*d1[i_], (Q-P)[i_]) for i_ in range(3)]).step(f'$P{co(P)}$', 'A1').step(f'$Q{co(Q)}$', 'A1')
        c.note('Write PQ in terms of both parameters first. “Perpendicular to both” then gives two equations for the two unknowns.')
        e = q.part(f'<p>Hence find the shortest distance between $L_{S("1")}$ and $L_{S("2")}$.</p>', 2).ans('value', dist)
        e.step(rf'attempt to find $\left|\overrightarrow{{PQ}}\right|$ with $\overrightarrow{{PQ}}={col(Q-P)}$', '(M1)').step(f'$={tx(dist)}$', 'A1', (dist**2, (Q-P).dot(Q-P)))
        e.slip(dist**2, 'You did not take the square root.')
