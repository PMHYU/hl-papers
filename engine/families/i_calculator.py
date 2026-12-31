import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root, thousands
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_complex import cart
from .e_geometry import V, co, col, plane, norm, deg, DEG, posn
from .e_statistics import back, bpmf, btail, F_
from .d_statistics import table
from .f_practical import money, cents

R, pi, I = sp.Rational, sp.pi, sp.I
x, y, t, n, k = sp.symbols('x y t n k')
LT, GT = '&lt;', '&gt;'
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
lam = lambda e, v=x: sp.lambdify(v, e, 'mpmath')
ln_ = lambda p, d, s=r'\lambda': rf'\boldsymbol{{r}}={col(p)}+{s}{col(d)}'
TH = lambda v: thousands(str(v))
dstr = lambda v: tx(v) if sp.sympify(v).q == 1 else str(float(v))


nth = lambda v: 'th' if v % 100 in (11, 12, 13) else {1: 'st', 2: 'nd', 3: 'rd'}.get(v % 10, 'th')


def reach(f, a, target, s):
    s = mp.mpf(s)
    for _ in range(40):
        d = (mp.quad(f, mp.linspace(a, s, 4)) - target)/f(s)
        s = max(s - d, (s + a)/2)
        if abs(d) < mp.mpf('1e-24'):
            return s
    need(False)


def vec(r, m, zeros=1):
    v = V(*[r.randint(-m, m) for _ in range(3)])
    need(any(v) and list(v).count(0) <= zeros)
    return v


@family('vec.space_short', 'Lines, planes and angles in space', {'meeting_lines': ['AHL3.14', 'AHL3.15', 'AHL3.13'], 'triangle': ['AHL3.16', 'AHL3.12'], 'line_and_plane': ['AHL3.18', 'AHL3.17', 'AHL3.14']},
        (2,), 'A', {'meeting_lines': 3, 'triangle': 2, 'line_and_plane': 3}, points='ABCP')
def space_short(q, r, route):
    if route == 'meeting_lines':
        P, d1, d2 = vec(r, 6), vec(r, 4), vec(r, 4)
        s, u = r.nz(-3, 3), r.nz(-3, 3)
        a, b = P - s*d1, P - u*d2
        need(any(d1.cross(d2)) and sp.gcd_list(list(d1)) == 1 and sp.gcd_list(list(d2)) == 1 and max(map(abs, list(a) + list(b))) <= 12 and d1.dot(d2) != 0)
        c = F_(d1.dot(d2))/(norm(d1)*norm(d2))
        an = deg(mp.acos(abs(c)))
        need(8 < an < 87)
        q.stem = T('<p>The lines $L_1$ and $L_2$ have equations</p><p class="eq">$L_1:\\;\\boldsymbol{r}=§+\\lambda§\\quad$ and $\\quad L_2:\\;\\boldsymbol{r}=§+\\mu§$,</p><p>where $\\lambda,\\,\\mu\\in\\mathbb{R}$. The lines meet at the point $P$.</p>', q.g('a', tuple(a), col(a)), q.g('d', tuple(d1), col(d1)), q.g('b', tuple(b), col(b)), q.g('e', tuple(d2), col(d2)))
        A = q.part('<p>Find the coordinates of $P$.</p>', 4).ans('tuple', tuple(P), co(P))
        A.step('attempt to equate two pairs of components', 'M1')
        i, j = next((i, j) for i, j in ((0, 1), (0, 2), (1, 2)) if d1[i]*d2[j] != d1[j]*d2[i])
        eq = lambda i: f'{lin([(a[i], ""), (d1[i], chr(92)+"lambda")])}={lin([(b[i], ""), (d2[i], chr(92)+"mu")])}'
        A.step(f'${eq(i)}$ and ${eq(j)}$', 'A1', (a[i] + s*d1[i], b[i] + u*d2[i]), (a[j] + s*d1[j], b[j] + u*d2[j])).step(rf'$\lambda={s}$ or $\mu={u}$', 'A1').step(f'$P{co(P)}$', 'A1').slip(tuple(a + u*d1), 'You put the value of μ into the line that uses λ.').note('Use two components to find λ and μ. Then check them in the third component before you write the point.', 'Equations → Add equation → system of two equations.')
        B = q.part(T('<p>Find the acute angle between $L_1$ and $L_2$.</p>'), 3).ans('value', an, sf3(an) + DEG, sf=True)
        B.step('attempt to use the scalar product of the two direction vectors', '(M1)').step(rf'$\cos\theta=\frac{{{d1.dot(d2)}}}{{\sqrt{{{d1.dot(d1)}}}\sqrt{{{d2.dot(d2)}}}}}$', '(A1)', (F_(d1.dot(d2)), c*norm(d1)*norm(d2))).step(rf'acute angle $={approx(an, DEG)}$', 'A1')
        if c < 0:
            B.slip(180 - an, 'That is the obtuse angle. The question asks for the acute one, so subtract from 180°.')
        B.step(rf'<i>Accept ${sf3(mp.radians(an))}$ radians.</i>').note('Use the direction vectors, not the position vectors. If the cosine is negative, subtract the angle from 180°.')
    elif route == 'triangle':
        A_, u, v = vec(r, 6), vec(r, 6), vec(r, 6)
        N = u.cross(v)
        B_, C_ = A_ + u, A_ + v
        need(any(N) and max(map(abs, list(B_) + list(C_))) <= 9 and max(map(abs, N)) <= 60 and abs(u.dot(v)) > 0)
        ar, ab = norm(N)/2, norm(u)
        need(ar > 3 and sp.sqrt(N.dot(N)).is_irrational)
        h = 2*ar/ab
        q.stem = f'<p>The points $A{q.g("A", tuple(A_), co(A_))}$, $B{q.g("B", tuple(B_), co(B_))}$ and $C{q.g("C", tuple(C_), co(C_))}$ are the vertices of a triangle.</p>'
        P = q.part(r'<p>Find $\overrightarrow{AB}\times\overrightarrow{AC}$.</p>', 3).ans('tuple', tuple(N), col(N))
        P.step(rf'$\overrightarrow{{AB}}={col(u)}$ and $\overrightarrow{{AC}}={col(v)}$', '(A1)').step('attempt to find the vector product', '(M1)').step(f'${col(N)}$', 'A1').slip(tuple(-N), 'Your vector has the opposite direction. That is AC × AB.').slip((N[0], -N[1], N[2]), 'The sign of the middle component is wrong.').note('Find the two vectors from A first. The scalar product of your answer with each of them must be zero.')
        P = q.part('<p>Hence find the area of triangle $ABC$.</p>', 2).ans('value', ar, sf=True).step(rf'$\frac{{1}}{{2}}\sqrt{{{N.dot(N)}}}$', '(M1)', (mp.sqrt(F_(N.dot(N)))/2, ar)).step(f'$={approx(ar)}$', 'A1').slip(2*ar, 'That is the area of a parallelogram. The triangle is half of it.').note('The area of the triangle is half the magnitude of the vector product.')
        P = q.part('<p>Find the shortest distance from $C$ to the line through $A$ and $B$.</p>', 2).ans('value', h, sf=True, band=2*back(ar)/ab).step(rf'$\frac{{1}}{{2}}\times\sqrt{{{u.dot(u)}}}\times h={dots(ar)}$', '(M1)', (ab*h/2, ar)).step(f'$h={approx(h)}$', 'A1').note('The shortest distance is the height of the triangle when AB is the base. You already know the area.')
    else:
        P_, d, N = vec(r, 5), vec(r, 4), posn(vec(r, 5))
        A_ = P_ - r.nz(-3, 3)*d
        c = N.dot(P_)
        need(d.dot(N) != 0 and sp.gcd_list(list(N)) == 1 and sp.gcd_list(list(d)) == 1 and max(map(abs, A_)) <= 12 and c != 0)
        s0 = (P_ - A_).dot(d)/sp.Integer(d.dot(d))
        sn = abs(F_(d.dot(N)))/(norm(d)*norm(N))
        need(sn < .999)
        an = deg(mp.asin(sn))
        need(6 < an < 84 and abs(an - 45) > 1)
        q.stem = T('<p>The plane $\\Pi$ has equation $§$. The line $L$ passes through the point $A§$ and is parallel to the vector $§$.</p>', plane_given(q, N, c), q.g('A', tuple(A_), co(A_)), q.g('d', tuple(d), col(d)))
        P = q.part('<p>Find the coordinates of the point where $L$ meets $\\Pi$.</p>', 4).ans('tuple', tuple(P_), co(P_))
        P.step(rf'attempt to substitute the general point on $\boldsymbol{{r}}={col(A_)}+\lambda{col(d)}$ into the equation of $\Pi$', 'M1')
        P.step('$' + lin([(N[i], rf'\left({lin([(A_[i], ""), (d[i], chr(92)+"lambda")])}\right)') for i in range(3)]) + f'={c}$', 'A1', (N.dot(A_ + s0*d), c)).step(rf'$\lambda={tx(s0)}$', 'A1').step(f'${co(P_)}$', 'A1').note('Write x, y and z in terms of λ and put all three into the equation of the plane.')
        P = q.part('<p>Find the acute angle between $L$ and $\\Pi$.</p>', 3).ans('value', an, sf3(an) + DEG, sf=True).step(r'attempt to use the angle between the direction of $L$ and the normal to $\Pi$', '(M1)').step(rf'$\sin\theta=\frac{{{abs(d.dot(N))}}}{{\sqrt{{{d.dot(d)}}}\sqrt{{{N.dot(N)}}}}}$', '(A1)', (abs(F_(d.dot(N))), sn*norm(d)*norm(N))).step(rf'$\theta={approx(an, DEG)}$', 'A1').slip(90 - an, 'That is the angle with the normal. Subtract it from 90° to get the angle with the plane.')
        P.step(rf'<i>Accept ${sf3(mp.radians(an))}$ radians.</i>').note('The scalar product gives the angle with the normal vector. The angle with the plane is 90° minus that.')


def plane_given(q, N, c):
    out, first = '', True
    for i, v in enumerate('xyz'):
        if N[i]:
            m = abs(N[i])
            out += ('-' if N[i] < 0 else '' if first else '+') + (q.g(f'n{v}', sp.Integer(m)) if m != 1 else '') + v
            first = False
    return out + '=' + q.g('c', sp.Integer(c))


JOBS = [('An engineer', 'Company'), ('A programmer', 'Company'), ('A nurse', 'Clinic'), ('A teacher', 'School'), ('A designer', 'Studio')]


@family('alg.sequence_models', 'Sequences and series in context', {'rows': ['SL1.2', 'SL2.10'], 'bouncing': ['SL1.8', 'SL1.3'], 'two_offers': ['SL1.3', 'SL1.2', 'SL1.4']},
        (2,), 'A', {'rows': 2, 'bouncing': 3, 'two_offers': 3}, points='AB')
def sequence_models(q, r, route):
    if route == 'rows':
        u, d, N = r.int(12, 32), r.int(2, 5), r.int(15, 38)
        tot = N*(2*u + (N-1)*d)//2
        m = r.int(8, N-3)
        place, seat, row = r.choice([('theatre', 'seats', 'row'), ('stadium stand', 'seats', 'row'), ('lecture hall', 'seats', 'row'), ('field', 'plants', 'row'), ('orchard', 'trees', 'row')])
        q.stem = f'<p>{"An" if place[0] in "aeiou" else "A"} {place} has ${q.g("u", u)}$ {seat} in the first {row}. Each subsequent {row} has ${q.g("d", d)}$ more {seat} than the previous {row}.</p>'
        um = u + (m-1)*d
        P = q.part(f'<p>Find the number of {seat} in the ${q.g("m", m)}${nth(m)} {row}.</p>', 2).ans('value', sp.Integer(um)).step(rf'${u}+({m}-1)\times {d}$', '(M1)').step(f'$={um}$', 'A1').slip(sp.Integer(um + d), 'You added the difference once too often. Row n has n − 1 increases.').note('Use the nth term of an arithmetic sequence. The first row has no increase, so multiply d by n − 1.')
        P = q.part(f'<p>The {place} has a total of ${q.g("tot", tot, TH(tot))}$ {seat}. Find the number of {row}s.</p>', 3).ans('value', sp.Integer(N))
        P.step(rf'$\frac{{n}}{{2}}\left(2\times {u}+(n-1)\times {d}\right)={TH(tot)}$', '(M1)(A1)', (R(N, 2)*(2*u + (N-1)*d), tot)).step(f'$n={N}$', 'A1').note('Set the sum of an arithmetic series equal to the total and solve for n. Reject any negative solution.', 'Equations → Add equation → solve, or a table of the sum.')
        j = r.int(3, 6)
        lastj = sum(u + i*d for i in range(N-j, N))
        pc = mp.mpf(100*lastj)/tot
        P = q.part(f'<p>The last ${q.g("j", j)}$ {row}s are closed for repairs. Find the percentage of the {seat} that are in these {row}s.</p>' if seat == 'seats' else f'<p>The last ${q.g("j", j)}$ {row}s are damaged in a storm. Find the percentage of the {seat} that are in these {row}s.</p>', 3).ans('value', pc, sf3(pc) + r'\%', sf=True)
        P.step(f'attempt to find the number of {seat} in these {row}s, for example $S_{{{N}}}-S_{{{N-j}}}$', '(M1)').step(f'${TH(lastj)}$ {seat}', '(A1)').step(rf'percentage $={approx(pc, chr(92) + "%")}$', 'A1', (mp.mpf(lastj)/tot*100, pc)).note('Subtract the sum of the earlier rows from the total. Then divide by the total.')
    elif route == 'bouncing':
        h = r.choice([R(k_, 2) for k_ in range(3, 21)] + [12, 15])
        p = r.int(55, 88)
        rr = R(p, 100)
        m = r.int(3, 7)
        hm = F_(h)*F_(rr)**m
        what = r.choice(['rubber', 'tennis', 'golf', 'table tennis', 'bouncy'])
        q.stem = f'<p>A {what} ball is dropped from a height of ${q.g("h", dstr(h))}$ m onto horizontal ground. The maximum height after each bounce is ${q.g("p", p)}\\%$ of the previous maximum height.</p>'
        P = q.part(f'<p>Find the maximum height reached by the ball after the ${q.g("m", m)}${nth(m)} bounce.</p>', 2).ans('value', hm, sf=True).step(rf'${dstr(h)}\times {dstr(rr)}^{m}$', '(M1)').step(f'$={approx(hm)}$ (m)', 'A1').slip(hm/F_(rr), 'You used one bounce too few. The drop height is before the first bounce, so the power is the number of bounces.').note('The first drop is not a bounce. After n bounces the height has been multiplied n times.')
        lim = r.choice(['0.1', '0.05', '0.2', '0.02', '0.01', '0.25'])
        nn = mp.log(mp.mpf(lim)/F_(h))/mp.log(F_(rr))
        N = int(mp.ceil(nn))
        need(m < N < 45 and .03 < nn - mp.floor(nn) < .97)
        P = q.part(f'<p>Find the least number of bounces after which the maximum height reached is less than ${q.g("lim", lim)}$ m.</p>', 3).ans('value', sp.Integer(N))
        P.step(rf'attempt to solve ${dstr(h)}\times {dstr(rr)}^n{LT}{lim}$', '(M1)').step(f'$n{GT}{dots(nn)}$', '(A1)', (F_(h)*F_(rr)**nn, mp.mpf(lim))).step(f'${N}$', 'A1').slip(sp.Integer(N-1), 'After this many bounces the height is still above the limit. Round up.').note('Solve the equation, then round up, because the height is still too large at the whole number below.', 'Sequences → table of values, or Equations → solver.')
        D = F_(h) + 2*F_(h)*F_(rr)/(1-F_(rr))
        P = q.part('<p>Find the total vertical distance travelled by the ball until it comes to rest, according to this model.</p>', 3).ans('value', D, sf=True)
        P.step('recognises an infinite geometric series in which each bounce gives a distance up and the same distance down', '(M1)').step(rf'${dstr(h)}+2\times\frac{{{dstr(h)}\times {dstr(rr)}}}{{1-{dstr(rr)}}}$', '(A1)').step(f'$={approx(D)}$ (m)', 'A1')
        P.slip(F_(h)/(1-F_(rr)), 'This counts only the downward distances. The ball also travels up after every bounce.').slip(2*F_(h)/(1-F_(rr)), 'The first drop is travelled only once, so do not double it.').note('The first drop happens once. Every later height is travelled twice, up and then down.')
    else:
        who, firm = r.choice(JOBS)
        a = r.int(30, 60)*1000
        d = r.int(10, 32)*100
        b = a - r.int(3, 12)*500
        p = R(r.int(8, 18), 2)
        g_ = 1 + p/100
        diff = lambda j: F_(b)*F_(g_)**(j-1) - (a + (j-1)*d)
        N = next((j for j in range(2, 40) if diff(j) > 0), 0)
        need(4 <= N <= 22 and diff(N) > 25 and diff(N-1) < -25)
        m = r.int(3, 6)
        need(m != N)
        q.stem = (f'<p>{who} is offered two jobs. {firm} $A$ would pay ${q.g("a", a, TH(a))}$ euros in the first year, and the annual salary would increase by ${q.g("d", d, TH(d))}$ euros each year. {firm} $B$ would pay ${q.g("b", b, TH(b))}$ euros in the first year, and the annual salary would increase by ${q.g("p", dstr(p))}\\%$ each year.</p>')
        sa, sb = a + (m-1)*d, F_(b)*F_(g_)**(m-1)
        P = q.part(f'<p>Find the salary in year ${q.g("m", m)}$ at each {firm.lower()}.</p>', 4).ans('value', sp.Integer(sa), TH(sa), names=('A',)).ans('value', sb, sf=True, names=('B',))
        P.step(rf'$A$: ${TH(a)}+{m-1}\times {TH(d)}$', '(M1)', (a + (m-1)*d, sa)).step(f'$={TH(sa)}$ (euros)', 'A1').step(rf'$B$: ${TH(b)}\times {dstr(g_)}^{m-1}$', '(M1)', (F_(b)*F_(g_)**(m-1), sb)).step(f'$={approx(sb)}$ (euros)', 'A1').note('One salary is an arithmetic sequence and the other is geometric. In both, year n has n − 1 increases.')
        P = q.part(f'<p>Find the first year in which the annual salary at {firm} $B$ would be greater than at {firm} $A$.</p>', 3).ans('value', sp.Integer(N))
        P.step(rf'attempt to solve ${TH(b)}\times {dstr(g_)}^{{n-1}}{GT}{TH(a)}+(n-1)\times {TH(d)}$', '(M1)').step(f'compares two years, for example in year ${N-1}$ the difference is ${TH(int(mp.floor(-diff(N-1))))}$ euros in favour of $A$ and in year ${N}$ it is ${TH(int(mp.floor(diff(N))))}$ euros in favour of $B$', '(A1)').step(f'year ${N}$', 'A1').slip(sp.Integer(N-1), 'Check n − 1 against n. In this year A still pays more.').note('Make a table of both sequences and look for the first year when the order changes.', 'Sequences: enter both sequences and read the table.')


@family('alg.complex_calc', 'Complex numbers with a calculator', {'adding_waves': ['AHL1.13', 'AHL1.12', 'SL3.7'], 'turn_and_stretch': ['AHL1.12', 'AHL1.13', 'SL3.2'], 'powers': ['AHL1.14', 'AHL1.13']},
        (2,), 'A', {'adding_waves': 4, 'turn_and_stretch': 3, 'powers': 4}, points='ABO')
def complex_calc(q, r, route):
    ang = lambda c: tx(c*pi)
    if route == 'adding_waves':
        a, b = r.int(2, 12), r.int(2, 12)
        al, be = R(r.int(1, 5), r.choice([6, 5, 8, 7])), R(r.int(1, 5), r.choice([6, 5, 8, 7, 9]))
        need(a != b and al != be and al < R(2, 3) and be < R(2, 3))
        w = r.choice([2, 3, 4, 5, 10, 20])
        z1, z2 = a*mp.expjpi(F_(al)), b*mp.expjpi(F_(be))
        s = z1 + z2
        M, A_ = abs(s), mp.arg(s)
        need(A_ < mp.pi/2 - .15)
        t0 = (mp.pi/2 - A_)/w
        q.stem = T(r'<p>Let $z_1=§\,\mathrm{e}^{§\mathrm{i}}$ and $z_2=§\,\mathrm{e}^{§\mathrm{i}}$.</p>', q.g('a', a), q.g('al', al*pi, ang(al)), q.g('b', b), q.g('be', be*pi, ang(be)))
        P = q.part(T(r'<p>Find the modulus of $z_1+z_2$, and find its argument in radians.</p>'), 4).ans('value', M, sf=True, names=('modulus',)).ans('value', A_, sf=True, names=('argument',))
        P.step(r'attempt to add the real parts and the imaginary parts', '(M1)').step(rf'$z_1+z_2={dots(mp.re(s))}+{dots(mp.im(s))}\,\mathrm{{i}}$', '(A1)').step(rf'modulus $={approx(M)}$', 'A1').step(rf'argument $={approx(A_)}$', 'A1')
        P.note('Numbers in Euler form cannot be added directly. Change to Cartesian form, add, then change back.', 'Type the sum in Calculation with the angle in radians. The additional results show the modulus and argument.')
        what, u, sym = r.choice([('voltages', 'volts', 'V'), ('sound pressures', 'pascals', 'p'), ('displacements', 'cm', 'd')])
        P = q.part(T(r'<p>At time $t$ seconds, two § are $§\sin\left(§t+§\right)$ § and $§\sin\left(§t+§\right)$ §. Hence find the maximum value of their sum, and the first time after $t=0$ at which it occurs.</p>', what, q.g('a', a), q.g('w', w), q.g('al', al*pi, ang(al)), u, q.g('b', b), q.g('w', w), q.g('be', be*pi, ang(be)), u), 4)
        P.ans('value', M, sf=True, names=('maximum value',)).ans('value', t0, sf=True, names=('t',), band=(mp.pi/2 - back(A_))/w)
        P.step(rf'the sum is $\mathrm{{Im}}\left((z_1+z_2)\,\mathrm{{e}}^{{{w}t\mathrm{{i}}}}\right)={dots(M)}\sin\left({w}t+{dots(A_)}\right)$', '(M1)').step(rf'maximum value $={approx(M)}$', 'A1').step(rf'${w}t+{dots(A_)}=\frac{{\pi}}{{2}}$', '(M1)', (w*t0 + A_, mp.pi/2)).step(f'$t={approx(t0)}$', 'A1').note('Each wave is the imaginary part of a complex number that turns at the same speed. So the sum has the modulus and argument from part (a).')
    elif route == 'turn_and_stretch':
        a, b = r.nz(-7, 7), r.nz(-7, 7)
        an = r.choice([v for v in range(20, 160, 5) if v % 30 and v % 45])
        kk = r.choice(['1.2', '1.5', '1.6', '1.8', '2', '2.5', '3', '0.6', '0.8'])
        K = F_(R(kk))
        z, w = mp.mpc(a, b), K*mp.expjpi(mp.mpf(an)/180)
        B_ = z*w
        need(min(abs(mp.re(B_)), abs(mp.im(B_))) > .2 and abs(a) != abs(b))
        m = abs(z)
        q.stem = T(r'<p>In an Argand diagram with origin $O$, the point $A$ represents the complex number $§$. The line segment $[OA]$ is rotated through $§^\circ$ anticlockwise about $O$, and its length is multiplied by $§$, to give the line segment $[OB]$.</p>', q.g('z', a + b*I, cart(a + b*I)), q.g('an', an), q.g('k', kk))
        P = q.part(r'<p>Find the complex number represented by $B$, giving your answer in the form $x+y\mathrm{i}$, where $x,\,y\in\mathbb{R}$.</p>', 4).ans('tuple', (mp.re(B_), mp.im(B_)), rf'x={sf3(mp.re(B_))},\;y={sf3(mp.im(B_))}', sf=True, names=('x', 'y'))
        P.step(rf'multiplies by ${kk}\left(\cos {an}^\circ+\mathrm{{i}}\sin {an}^\circ\right)$', 'M1A1').step(rf'$\left({cart(a + b*I)}\right)\times {kk}\left(\cos {an}^\circ+\mathrm{{i}}\sin {an}^\circ\right)$', '(M1)').step(rf'$x={sf3(mp.re(B_))},\;y={sf3(mp.im(B_))}$ &nbsp; $({dots(mp.re(B_))},\;{dots(mp.im(B_))})$', 'A1')
        c2 = z*K*mp.expjpi(-mp.mpf(an)/180)
        P.slip((mp.re(c2), mp.im(c2)), 'You rotated clockwise. Anticlockwise needs a positive angle.').note('Multiplying by a complex number turns by its argument and stretches by its modulus. Write that number in polar form first.', 'Set the angle unit to degrees, then type the product with i.')
        ar = m*m*K*mp.sin(mp.radians(an))/2
        P = q.part('<p>Find the area of triangle $OAB$.</p>', 2).ans('value', ar, sf=True).step(rf'$\frac{{1}}{{2}}\times\sqrt{{{a*a+b*b}}}\times {kk}\sqrt{{{a*a+b*b}}}\times\sin {an}^\circ$', '(M1)').step(f'$={approx(ar)}$', 'A1', (m*m*K*mp.sin(mp.radians(an))/2, ar)).note('You know two sides and the angle between them: OA, OB and the angle of rotation.')
        AB = abs(B_ - z)
        P = q.part('<p>Find the length of $[AB]$.</p>', 2).ans('value', AB, sf=True, band=abs(mp.mpc(back(mp.re(B_)), back(mp.im(B_))) - z)).step('attempt to use the cosine rule or the modulus of the difference of the two complex numbers', '(M1)').step(f'$AB={approx(AB)}$', 'A1').note('The distance between two points in an Argand diagram is the modulus of the difference.')
    else:
        rho = r.choice(['1.05', '1.08', '1.1', '1.12', '1.15', '1.2', '1.25', '1.3'])
        p_, d_ = r.choice([(1, 9), (2, 9), (4, 9), (1, 10), (3, 10), (1, 12), (5, 12), (2, 15), (4, 15), (1, 8), (3, 8), (1, 7), (2, 7), (3, 7), (2, 5), (1, 5), (3, 5), (5, 9), (7, 12)])
        th = R(p_, d_)
        f = F_(R(rho))
        m = r.int(4, 9)
        zm = f**m*mp.expjpi(F_(th)*m)
        need(abs(mp.re(zm)) > .05 and abs(mp.im(zm)) > .05)
        q.stem = T(r'<p>Let $z=§\left(\cos§+\mathrm{i}\sin§\right)$.</p>', q.g('rho', rho), q.g('th', th*pi, tx(th*pi)), q.g('th', th*pi, tx(th*pi)))
        P = q.part(T('<p>Find $z^{§}$, giving your answer in the form $x+y\\mathrm{i}$, where $x,\\,y\\in\\mathbb{R}$.</p>', q.g('m', m)), 3).ans('tuple', (mp.re(zm), mp.im(zm)), rf'x={sf3(mp.re(zm))},\;y={sf3(mp.im(zm))}', sf=True, names=('x', 'y'))
        P.step(rf'attempt to use De Moivre’s theorem: ${rho}^{m}\left(\cos{tx(th*m*pi)}+\mathrm{{i}}\sin{tx(th*m*pi)}\right)$', 'M1').step(rf'$x={sf3(mp.re(zm))},\;y={sf3(mp.im(zm))}$ &nbsp; $({dots(mp.re(zm))},\;{dots(mp.im(zm))})$', 'A1A1').note('De Moivre: raise the modulus to the power and multiply the argument by the power.', 'Set the angle unit to radians.')
        L = r.choice([5, 10, 20, 50, 100, 500, 1000])
        nn = mp.log(L)/mp.log(f)
        N = int(mp.ceil(nn))
        need(m < N < 95 and .03 < nn - mp.floor(nn) < .97)
        P = q.part(T('<p>Find the least value of $n\\in\\mathbb{Z}^+$ for which $|z^n|>§$.</p>', q.g('L', L)), 2).ans('value', sp.Integer(N)).step(rf'${rho}^n{GT}{L}$, giving $n{GT}{dots(nn)}$', '(M1)', (f**nn, L)).step(f'$n={N}$', 'A1').slip(sp.Integer(N-1), 'At this value the modulus is still too small. Round up.').note('Only the modulus matters here. Solve the inequality and round up.')
        neg = next((j for j in range(1, 200) if (th*j).q == 1 and (th*j).p % 2 == 1), None)
        need(neg is not None)
        P = q.part(T('<p>Find the least value of $n\\in\\mathbb{Z}^+$ for which $z^n$ is a negative real number.</p>'), 2).ans('value', sp.Integer(neg)).step(rf'the argument ${tx(th*n*pi)}$ must be an odd multiple of $\pi$', '(M1)').step(f'$n={neg}$', 'A1')
        P.note('A negative real number has argument π, 3π, 5π and so on. Find the first n that gives one of these.')


AREAS = [lambda r: (sp.exp(-R(r.int(1, 4), r.choice([2, 4, 5]))*x)*r.int(3, 9), R(r.int(1, 5), 2)*x),
         lambda r: (r.int(2, 6)*sp.sin(x/r.int(1, 2)), R(r.int(1, 5), 4)*x),
         lambda r: (r.int(2, 6)*sp.log(x+1), R(r.int(2, 5), 5)*x**2),
         lambda r: (r.int(3, 11) - x**2, sp.exp(R(r.int(1, 5), 2)*x)),
         lambda r: (r.int(2, 7)*sp.cos(x/2), sp.sqrt(x+r.int(1, 6))/r.int(1, 2)),
         lambda r: (r.int(3, 8)*x*sp.exp(-x), R(r.int(1, 4), 5)*x**2)]


@family('calc.areas_calc', 'Areas and accumulated change', {'between_curves': ['SL5.11', 'SL2.10', 'SL5.8'], 'above_and_below': ['SL5.11', 'SL2.4'], 'filling': ['SL5.5', 'SL5.11', 'SL2.10']},
        (2,), 'A', {'between_curves': 3, 'above_and_below': 2, 'filling': 3}, points='P')
def areas_calc(q, r, route):
    if route == 'between_curves':
        f, g = r.choice(AREAS)(r)
        fl, gl = lam(f), lam(g)
        h = lambda v: fl(v) - gl(v)
        need(not f.has(sp.cos) or h(mp.mpf(0)) > 0)
        lo = mp.mpf('-0.9') if (f.has(sp.log) or g.has(sp.log)) else mp.mpf(-6)
        if f.has(sp.exp) and not g.has(sp.exp) and g.is_polynomial(x) and sp.degree(g, x) == 1:
            left = mp.mpf(0)
        else:
            left = None
        N = 240
        pts = [mp.mpf(0) + mp.mpf(12)*i/N for i in range(N+1)] if left is not None or f.has(sp.cos) else [lo + (12-lo)*(i+mp.mpf('.37'))/N for i in range(N+1)]
        vs = [h(p) for p in pts]
        zs = [root(h, pts[i], pts[i+1]) for i in range(N) if vs[i]*vs[i+1] < 0]
        axis = left is not None or f.has(sp.cos)
        if axis:
            need(zs and h(mp.mpf(0)) > 0)
            u, w = mp.mpf(0), zs[0]
            need(w < (6 if f.has(sp.exp) else 3))
        else:
            zs = [mp.mpf(0) if abs(v) < 1e-15 else v for v in zs]
            zs = [v for v in zs if abs(v) < 7]
            need(len(zs) >= 2)
            j = next((j for j in range(len(zs)-1) if h((zs[j]+zs[j+1])/2) > 0), None)
            need(j is not None)
            u, w = zs[j], zs[j+1]
            if f.has(sp.sin):
                need(abs(u) < 1e-12)
        need(w - u > .5)
        ar = mp.quad(h, mp.linspace(u, w, 5))
        i = max(range(1, 200), key=lambda i: h(u + (w-u)*i/200))
        md = h(u + (w-u)*i/200)
        zero = abs(u) < 1e-9
        u = mp.mpf(0) if zero else u
        need(ar > .4 and (axis or 3 < i < 197))
        if not axis:
            c = mp.findroot(lambda s: mp.diff(h, s), u + (w-u)*i/200)
            md = h(c)
        ax = Axes(float(min(u, 0) - (w-u)*.18), float(w + (w-u)*.22), float(min(0, gl(u), fl(w), gl(w)) - .12*max(fl(u + (w-u)*k_/20) for k_ in range(21))), float(1.18*max(max(fl(u + (w-u)*k_/20), gl(u + (w-u)*k_/20)) for k_ in range(21))), w=330, h=230)
        ax.shade(lambda s: float(fl(s)), float(u), float(w), lambda s: float(gl(s))).plot(lambda s: float(fl(s).real), 0 if zero else None).plot(lambda s: float(gl(s).real), 0 if zero else None)
        if zero:
            ax.dot(float(w), float(fl(w)), 'P', 9 if fl(w) > fl(w*mp.mpf('.97')) else -5, 19, 'middle')
        q.figure = ax.svg()
        b_ = next((1/a_.args[0].coeff(x) for a_ in f.atoms(sp.sin, sp.cos)), None)
        dom = f', for ${S("0")}\\leq x\\leq {q.g("hi", b_*pi, tx(b_*pi))}$' if b_ else f', for $x\\geq {S("0")}$' if zero else ''
        need(not b_ or w < b_*mp.pi)
        q.stem = f'<p>Let $f(x)={q.g("f", f)}$ and $g(x)={q.g("g", g)}${dom}. ' + ('The region enclosed by the graphs of $f$ and $g$ and the $y$-axis is shaded in the diagram.' if axis else 'The shaded region in the diagram is enclosed by the graphs of $f$ and $g$.') + '</p>{FIG}'
        if axis:
            P = q.part('<p>The point $P$, where the graphs meet, is marked on the diagram. Find the $x$-coordinate of $P$.</p>', 2).ans('value', w, f'x={sf3(w)}', sf=True).step('attempt to solve $f(x)=g(x)$', '(M1)').step(f'$x={approx(w)}$', 'A1')
        elif zero:
            P = q.part(T('<p>The graphs meet at the origin and at the point $P$. Find the $x$-coordinate of $P$.</p>'), 2).ans('value', w, f'x={sf3(w)}', sf=True).step('attempt to solve $f(x)=g(x)$', '(M1)').step(f'$x={approx(w)}$', 'A1')
        else:
            P = q.part('<p>Find the $x$-coordinates of the two points where the graphs meet at the edge of the shaded region.</p>', 2).ans('set', [u, w], rf'x={sf3(u)},\;x={sf3(w)}', sf=True).step(rf'$x={sf3(u)},\;x={sf3(w)}$ &nbsp; $({dots(u)},\;{dots(w)})$', 'A1A1')
        P.note('Draw both graphs and use the intersection tool. Store the full values for the next part.', 'Grapher → Calculate → Intersection.')
        U = '0' if u == 0 else dots(u)
        band = mp.quad(h, mp.linspace(back(u) if u else u, back(w), 5))
        P = q.part('<p>Find the area of the shaded region.</p>', 3).ans('value', ar, sf=True, band=band).step('attempt to integrate the difference of the two functions', '(M1)').step(rf'$\int_{{{U}}}^{{{dots(w)}}}\left(f(x)-g(x)\right)\mathrm{{d}}x$', '(A1)').step(f'$={approx(ar)}$', 'A1').slip(mp.quad(fl, mp.linspace(u, w, 5)), 'That is the area under the upper graph only. Subtract the lower function.').note('Integrate upper minus lower between the two ends of the region.', 'Grapher → Calculate → Area between curves, or the integral in the toolbox.')
        P = q.part('<p>Find the greatest vertical distance between the graphs in the shaded region.</p>', 2).ans('value', md if not axis else max(md, h(mp.mpf(0))), sf=True)
        need(not axis or (h(mp.mpf(0)) > md and all(h(w*i/60) <= h(mp.mpf(0)) for i in range(61))))
        mv = md if not axis else h(mp.mpf(0))
        P.step(r'attempt to find the maximum of $f(x)-g(x)$', '(M1)').step(f'$={approx(mv)}$', 'A1').note('Graph the difference f(x) − g(x) and find its greatest value between the ends of the region. Check the ends as well.')
    elif route == 'above_and_below':
        a, b, c = r.int(2, 7), r.int(1, 4), r.int(1, 5)
        kind = r.choice(['log', 'exp', 'cos', 'cubic'])
        f, e = {'log': (a*sp.log(x+b) - c, r.int(5, 10)), 'exp': (a*sp.exp(-x/b) - c, r.int(3, 8)), 'cos': (a*sp.cos(x/b) + R(c, 2), r.int(3, 6)), 'cubic': (x**3/R(a) - b*x - c, r.int(3, 6))}[kind]
        fl = lam(f)
        N = 200
        zs = [root(fl, mp.mpf(e)*i/N, mp.mpf(e)*(i+1)/N) for i in range(N) if fl(mp.mpf(e)*(i+mp.mpf(1)/9**9)/N)*fl(mp.mpf(e)*(i+1)/N) < 0 and fl(mp.mpf(e)*i/N) != 0]
        need(len(zs) == 1 and .12*e < zs[0] < .9*e)
        z0 = zs[0]
        I1, I2 = mp.quad(fl, mp.linspace(0, z0, 4)), mp.quad(fl, mp.linspace(z0, e, 4))
        need(min(abs(I1), abs(I2)) > .3 and abs(I1 + I2) > .15)
        q.stem = T('<p>Let $f(x)=§$, for $0\\leq x\\leq§$.</p>', q.g('f', f), q.g('e', e))
        P = q.part(T('<p>Find the value of $x$ for which $f(x)=0$.</p>'), 2).ans('value', z0, f'x={sf3(z0)}', sf=True).step('attempt to find the zero of $f$', '(M1)').step(f'$x={approx(z0)}$', 'A1').note('Graph the function on the given domain and find where it crosses the x-axis.', 'Grapher → Calculate → Zeros.')
        tot = I1 + I2
        P = q.part(T(r'<p>Find the value of $\displaystyle\int_0^{§}f(x)\,\mathrm{d}x$.</p>', q.g('e', e)), 2).ans('value', tot, sf=True).step(r'attempt to evaluate the integral with technology', '(M1)').step(f'${approx(tot)}$', 'A1').note('One calculator integral is enough. The parts below the axis count as negative.', 'Calculation → toolbox → integral.')
        AA = abs(I1) + abs(I2)
        P = q.part(T('<p>Find the total area enclosed by the graph of $f$, the $x$-axis, the $y$-axis and the line $x=§$.</p>', q.g('e', e)), 3).ans('value', AA, sf=True).step('recognises that the region below the $x$-axis gives a negative integral', '(M1)').step(rf'$\int_0^{{{e}}}\left|f(x)\right|\mathrm{{d}}x$, or ${dots(abs(I1))}+{dots(abs(I2))}$', '(A1)', (abs(I1) + abs(I2), AA)).step(f'$={approx(AA)}$', 'A1').slip(abs(tot), 'You used one integral, so the areas above and below the axis cancelled.').note('Area is never negative. Integrate the modulus of the function, or split the integral at the zero.')
    else:
        a, b, c = r.int(6, 30), r.int(2, 9), r.int(2, 12)
        f, what, u, verb = r.choice([(a*t*sp.exp(-t/b), 'Water flows into a tank', 'litres', 'contains'), (a + c*sp.sin(t/b), 'Water flows into a pool', 'm³', 'contains'), (a*sp.sqrt(t+b), 'Oil flows into a storage tank', 'litres', 'contains'), (R(a*10, 1)/(t+b), 'Sand is poured onto a pile', 'kg', 'contains')])
        u_ = 'm$^{' + S('3') + '}$' if u == 'm³' else u
        cont = 'the pile' if 'pile' in what else 'the pool' if 'pool' in what else 'the tank'
        fl = lam(f, t)
        Tm = r.int(4, 14)
        V0 = r.int(4, 40)*5
        add = mp.quad(fl, mp.linspace(0, Tm, 5))
        q.stem = T(r'<p>§ at a rate of $§$ § per minute, where $t$ is the time in minutes after the start. At $t=0$, § already contains $§$ §.</p>', what, q.g('f', f), u_, cont, q.g('V0', V0), u_)
        P = q.part(T('<p>Find the amount added to § during the first $§$ minutes.</p>', cont, q.g('Tm', Tm)), 2).ans('value', add, sf=True).step(rf'$\int_0^{{{Tm}}}\left({tx(f)}\right)\mathrm{{d}}t$', '(M1)').step(f'$={approx(add)}$', 'A1').slip(fl(mp.mpf(Tm)), 'That is the rate at one moment. The total amount is the integral of the rate.').note('The integral of a rate gives the total change. There is no need to find the integral by hand.', 'Calculation → toolbox → integral.')
        amt = V0 + add
        P = q.part(f'<p>Write down the amount in {cont} when $t={q.g("Tm", Tm)}$.</p>', 1).ans('value', amt, sf=True, band=V0 + back(add)).step(f'${approx(amt)}$', 'A1').note('Add the starting amount to the change.')
        goal = int(round(float(V0 + add*r.uniform(1.25, 1.9)), -1))
        need(goal > amt + 3 and V0 + mp.quad(fl, mp.linspace(0, 80, 5)) > goal + 1)
        ts = reach(fl, 0, goal - V0, Tm)
        need(Tm < ts < 80)
        P = q.part(f'<p>Find the time at which {cont} contains ${q.g("goal", goal)}$ {u_}.</p>', 3).ans('value', ts, f't={sf3(ts)}', sf=True).step(rf'attempt to solve ${V0}+\int_0^{{T}}\left({tx(f)}\right)\mathrm{{d}}t={goal}$', 'M1').step(rf'$\int_0^{{T}}\left({tx(f)}\right)\mathrm{{d}}t={goal - V0}$', '(A1)').step(f'$t={approx(ts)}$ (minutes)', 'A1').note('The unknown is the upper limit of the integral. Set the start amount plus the integral equal to the target and solve.', 'Grapher: plot the integral with upper limit x and find where it meets the target.')


@family('calc.de_short', 'Differential equations', {'euler': ['AHL5.18', 'SL5.10'], 'approach': ['AHL5.18', 'SL2.9'], 'integrating_factor': ['AHL5.18', 'AHL5.15']},
        (2,), 'A', {'euler': 4, 'approach': 4, 'integrating_factor': 4}, points='')
def de_short(q, r, route):
    if route == 'euler':
        kind = r.choice(['xy', 'over', 'exp'])
        x0 = r.choice([0, 1])
        a, b = r.int(1, 6), r.int(1, 5)
        y0 = r.int(1, 5)
        h = r.choice(['0.1', '0.2', '0.05', '0.25'])
        H, N = R(h), r.int(3, 5)
        if kind == 'xy':
            c = R(a, r.choice([2, 4, 5]))
            need(c <= 2)
            rhs, sol = c*x*y, y0*sp.exp(c*(x**2-x0**2)/2)
            sep, prim_, K = r'\frac{1}{y}', c*x**2/2, sp.log(y0) - c*sp.Integer(x0)**2/2
            left, inv_ = r'\ln|y|', lambda s: s
        elif kind == 'over':
            rhs = (a*x + b)/y
            Q = sp.expand(a*(x**2 - x0**2) + 2*b*(x - x0) + y0**2)
            sol = sp.sqrt(Q)
            sep, prim_, K = 'y', a*x**2/2 + b*x, R(y0**2, 2) - R(a*x0*x0, 2) - b*x0
            left = r'\frac{y^2}{2}'
        else:
            rhs = (a*x + b)*sp.exp(-y)
            y0 = 0
            sol = sp.log(sp.expand(R(a, 2)*(x**2-x0**2) + b*(x-x0) + 1))
            sep, prim_, K = r'\mathrm{e}^{y}', R(a, 2)*x**2 + b*x, 1 - R(a*x0*x0, 2) - b*x0
            left = r'\mathrm{e}^{y}'
        rl = sp.lambdify((x, y), rhs, 'mpmath')
        X, Y, rows = F_(R(x0)), mp.mpf(y0), []
        for _ in range(N):
            X, Y = X + F_(H), Y + F_(H)*rl(X, Y)
            rows.append(Y)
        xe = R(x0) + N*H
        need(Y < 60 and abs(Y - lam(sol)(F_(xe))) > .002)
        rt = {'xy': tx(rhs), 'over': fr(tx(a*x+b), 'y'), 'exp': rf'\left({tx(a*x+b)}\right)\mathrm{{e}}^{{-y}}'}[kind]
        q.stem = T(r'<p>Consider the differential equation $\dfrac{\mathrm{d}y}{\mathrm{d}x}=§$, where $y=§$ when $x=§$.</p>', q.g('rhs', rhs, rt), q.g('y0', y0), q.g('x0', x0))
        P = q.part(T('<p>Use Euler’s method with a step length of $§$ to find an approximate value of $y$ when $x=§$.</p>', q.g('h', h), q.g('xe', dstr(xe))), 3).ans('value', Y, sf=True)
        P.step(rf'attempt to use $y_{{n+1}}=y_n+{h}\times f(x_n,\,y_n)$', '(M1)').step(rf'first two values: ${dots(rows[0])}$ and ${dots(rows[1])}$', '(A1)').step(f'$y\\approx {approx(Y)}$', 'A1').slip(rows[-2], 'You stopped one step too early. Count the steps from the starting x to the final x.').note('Make a table of x and y. Use the old x and the old y in every step, and keep all the decimals.', 'Sequences: define x and y as two sequences and read the table.')
        P = q.part('<p>Solve the differential equation, giving your answer in the form $y=f(x)$.</p>', 5).ans('expr', sol, f'y={tx(sol)}')
        P.step(rf'attempt to separate the variables: $\int {sep}\,\mathrm{{d}}y=\int ' + (tx(sp.simplify(rhs/y)) if kind == 'xy' else rf'\left({tx(a*x+b)}\right)') + r'\mathrm{d}x$', 'M1').step(f'${left}={tx(prim_)}+c$', 'A1A1').step(rf'uses the given values to find $c={tx(K)}$', 'M1').step(f'$y={tx(sol)}$', 'A1').note('Get all the y terms on one side and all the x terms on the other. Find c as soon as you have integrated.')
    elif route == 'approach':
        what, env, lo, hi = r.choice([('A cup of tea', 'a room', 70, 95), ('A metal block', 'a workshop', 90, 195), ('A steel tool from a cold store', 'a workshop', -18, -2), ('A loaf of bread from an oven', 'a bakery', 82, 98), ('A bottle of juice from a fridge', 'a garden', 2, 7)])
        Ta = r.int(18, 27)
        T0 = r.int(lo, hi)
        t1 = r.int(4, 15)
        T1 = int(round(Ta + (T0 - Ta)*r.uniform(.55, .85)))
        D0, D1 = T0 - Ta, T1 - Ta
        K = -mp.log(mp.mpf(D1)/D0)/t1
        need(T1 not in (T0, Ta) and D0*D1 > 0)
        q.stem = T(r'<p>§ is placed in § where the temperature is always $§\,^\circ$C. Its temperature, $T\,^\circ$C, after $t$ minutes satisfies the differential equation $\dfrac{\mathrm{d}T}{\mathrm{d}t}=-k\left(T-§\right)$, where $k>0$. At $t=0$, its temperature is $§\,^\circ$C.</p>', what, env, q.g('Ta', Ta), q.g('Ta', Ta), q.g('T0', T0))
        e = Ta + D0*sp.exp(-k*t)
        et = rf'{Ta}{signed(D0)}\mathrm{{e}}^{{-kt}}'
        P = q.part(T('<p>Show that $T=§$.</p>', q.g('sol', e, et)), 4).proof()
        P.step(rf'attempt to separate the variables: $\int\frac{{1}}{{T-{Ta}}}\,\mathrm{{d}}T=\int -k\,\mathrm{{d}}t$', 'M1').step(rf'$\ln|T-{Ta}|=-kt+c$', 'A1').step(rf'$T-{Ta}=A\mathrm{{e}}^{{-kt}}$', 'A1').step(rf'uses $T={T0}$ when $t=0$ to find $A={D0}$', 'M1').step(f'$T={et}$', 'AG').note('Separate the variables and integrate. Use the starting temperature to find the constant, and show that step.')
        P = q.part(T('<p>After $§$ minutes the temperature is $§\\,^\\circ$C. Find the value of $k$.</p>', q.g('t1', t1), q.g('T1', T1)), 2).ans('value', K, f'k={sf3(K)}', sf=True).step(rf'${Ta}{signed(D0)}\mathrm{{e}}^{{-{t1}k}}={T1}$', '(M1)', (Ta + D0*mp.exp(-t1*K), T1)).step(f'$k={approx(K)}$', 'A1').note('Substitute the time and the temperature, then solve for k.', 'Equations → solver.')
        T2 = int(round(Ta + D0*r.uniform(.12, .4)))
        need(T2 not in (Ta, T1) and (T2-Ta)*D0 > 0)
        t2 = -mp.log(mp.mpf(T2-Ta)/D0)/K
        P = q.part(T('<p>Find the value of $t$ when the temperature is $§\\,^\\circ$C.</p>', q.g('T2', T2)), 2).ans('value', t2, f't={sf3(t2)}', sf=True, band=-mp.log(mp.mpf(T2-Ta)/D0)/back(K)).step(rf'${Ta}{signed(D0)}\mathrm{{e}}^{{-{dots(K)}\,t}}={T2}$', '(M1)', (Ta + D0*mp.exp(-K*t2), T2)).step(f'$t={approx(t2)}$ (minutes)', 'A1').slip(t2 - t1, 'You measured from the second reading. Time is measured from the start.').note('Use the unrounded value of k. The time is measured from t = 0.')
    else:
        m, p = r.int(1, 4), r.int(1, 4)
        a = r.int(1, 9)
        c0 = R(a, m+p+1)
        x1 = 1
        y1 = r.int(1, 7)
        C = y1 - c0
        need(C != 0 and c0.q <= 5)
        sol = c0*x**(p+1) + C*x**(-m)
        st = lin([(c0, 'x' if p + 1 == 1 else f'x^{{{p+1}}}')]) + ('+' if C > 0 else '-') + fr(tx(abs(C.p)), (str(C.q) if C.q != 1 else '') + ('x' if m == 1 else f'x^{{{m}}}'))
        q.stem = T(r'<p>Consider the differential equation $\dfrac{\mathrm{d}y}{\mathrm{d}x}+§\,y=§$, for $x>0$.</p>', q.g('P', m/x), q.g('Q', a*x**p))
        P = q.part(T('<p>Show that $§$ is an integrating factor for this differential equation.</p>', q.g('mu', x**m)), 2).proof().step(rf'$\mathrm{{e}}^{{\int\frac{{{m}}}{{x}}\,\mathrm{{d}}x}}=\mathrm{{e}}^{{{"" if m == 1 else m}\ln x}}$', 'M1A1').step(f'$={tx(x**m)}$', 'AG').note('The integrating factor is e to the power of the integral of the coefficient of y. Show the integral.')
        P = q.part(T('<p>Given that $y=§$ when $x=§$, find $y$ in terms of $x$.</p>', q.g('y1', y1), q.g('x1', x1)), 5).ans('expr', sol, f'y={st}')
        P.step(rf'$\frac{{\mathrm{{d}}}}{{\mathrm{{d}}x}}\left({"x" if m == 1 else f"x^{{{m}}}"}y\right)={tx(a*x**(p+m))}$', 'M1A1').step(rf'${"x" if m == 1 else f"x^{{{m}}}"}y={tx(c0*x**(p+m+1))}+c$', 'A1', (sp.diff(c0*x**(p+m+1), x), a*x**(p+m))).step(rf'uses $y={y1}$ when $x=1$ to find $c={tx(C)}$', 'M1', (c0 + C, y1)).step(f'$y={st}$', 'A1').note('Multiply every term by the integrating factor. The left side becomes the derivative of a product. Do not forget to divide the constant as well.')


DENS = [lambda r: (x*sp.exp(-x/r.int(1, 4)), 0, r.int(2, 9)), lambda r: (sp.exp(-x**2/r.int(2, 12)), 0, r.int(2, 6)), lambda r: (sp.log(x+r.int(1, 4)), r.choice([0, 1, 2]), r.int(3, 9)), lambda r: (sp.sqrt(x)*sp.exp(-x/r.int(1, 5)), 0, r.int(2, 9)),
        lambda r: (x*sp.sin(x/r.int(1, 3)), 0, r.int(2, 3)), lambda r: (1/(r.int(1, 9)+x**2), 0, r.int(2, 9)), lambda r: (x**2/(x+r.int(1, 6)), 0, r.int(2, 8))]


@family('stat.random_calc', 'Random variables with a calculator', {'density': ['AHL4.14', 'SL5.11', 'SL2.10'], 'unknown_table': ['SL4.7', 'AHL4.14', 'SL2.7'], 'prize': ['SL4.8', 'SL4.7']},
        (2,), 'A', {'density': 4, 'unknown_table': 3, 'prize': 3}, points='')
def random_calc(q, r, route):
    E, Pr = r'\mathrm{E}', r'\mathrm{P}'
    if route == 'density':
        g, a, b = r.choice(DENS)(r)
        gl = lam(g)
        J = lambda f, u, w: mp.quad(f, mp.linspace(u, w, 7))
        W = J(gl, a, b)
        kk, mu = 1/W, J(lambda s: s*gl(s), a, b)/W
        med = reach(gl, a, W/2, mu)
        need(abs(mu - med) > .01 and W > .3)
        gt = tx(g)
        body = 'k' + (rf'\left({gt}\right)' if g.is_Add else gt) if not gt.startswith(r'\frac{1}') else rf'\frac{{k}}{{{tx(sp.denom(g))}}}'
        q.stem = T(r'<p>A continuous random variable $X$ has probability density function</p><p class="eq">$f(x)=\begin{cases}§,&§\leq x\leq§\\0,&\text{otherwise,}\end{cases}$</p><p>where $k$ is a constant.</p>', q.g('f', k*g, body), q.g('a', a), q.g('b', b))
        P = q.part('<p>Find the value of $k$.</p>', 3).ans('value', kk, f'k={sf3(kk)}', sf=True).step(r'recognises that the total area under the graph is $1$', '(M1)').step(rf'$k\int_{{{a}}}^{{{b}}}' + (rf'\left({gt}\right)' if g.is_Add else gt) + rf'\,\mathrm{{d}}x=1$, so $k\times {dots(W)}=1$', '(A1)', (kk*W, 1)).step(f'$k={approx(kk)}$', 'A1').note('The area under a probability density function is 1. Find the integral without k, then divide.', 'Calculation → toolbox → integral.')
        P = q.part(f'<p>Find ${E}(X)$.</p>', 2).ans('value', mu, sf=True, band=back(kk)*J(lambda s: s*gl(s), a, b)).step(rf'$\int_{{{a}}}^{{{b}}}x\,f(x)\,\mathrm{{d}}x$', '(M1)').step(f'$={approx(mu)}$', 'A1').note('Multiply the density by x before you integrate. The answer must lie inside the interval.')
        P = q.part('<p>Find the median of $X$.</p>', 3).ans('value', med, sf=True, band=reach(gl, a, 1/(2*back(kk)), med)).step(rf'attempt to solve $\int_{{{a}}}^{{m}}f(x)\,\mathrm{{d}}x=0.5$', 'M1').step(rf'$\int_{{{a}}}^{{m}}' + (rf'\left({gt}\right)' if g.is_Add else gt) + rf'\,\mathrm{{d}}x={dots(W/2)}$', '(A1)').step(f'$m={approx(med)}$', 'A1').slip(mu, 'That is the mean. The median splits the area into two equal halves.').note('Half of the area is to the left of the median. Solve for the upper limit of the integral.', 'Grapher: plot the integral with upper limit x and find where it is 0.5.')
    elif route == 'unknown_table':
        vs = sorted(r.sample(range(0, 10), 4))
        p = R(r.int(8, 45), 100)
        need(p.q not in (1, 2, 4))
        c1, c2 = R(r.int(5, 30), 100), R(r.int(1, 6), 10)
        d = 1 - c1 - p**2 - c2*p
        need(d == sp.nsimplify(d) and d*10000 % 1 == 0 and R(3, 100) < d < R(6, 10))
        need((d*100).q == 1 or (d*1000).q == 1)
        e = c1 + d
        other = -c2 - p
        need(other < 0)
        q.stem = T(r'<p>The following table shows the probability distribution of a discrete random variable $X$, where $p>0$.</p>') + table(['$x$'] + [f'${q.g(f"v{i}", v)}$' for i, v in enumerate(vs)], [f'${Pr}(X=x)$', f'${q.g("c1", dstr(c1))}$', f'$p^{{{S("2")}}}$', f'${q.g("c2", dstr(c2))}p$', f'${q.g("d", dstr(d))}$'])
        P = q.part('<p>Find the value of $p$.</p>', 3).ans('value', p, dstr(p)).step(r'recognises that the probabilities add up to $1$', '(M1)').step(f'$p^2+{dstr(c2)}p+{dstr(c1+d)}=1$', 'A1').step(f'$p={dstr(p)}$', 'A1').note('The probabilities add up to 1. Solve the quadratic and reject the negative solution.', 'Equations → Add equation → solve.')
        ps = [c1, p*p, c2*p, d]
        mu = sum(v*w for v, w in zip(vs, ps))
        P = q.part(f'<p>Find ${E}(X)$.</p>', 2).ans('value', F_(mu), sf=True).step(r'attempt to use $\sum x\,\mathrm{P}(X=x)$', '(M1)').step(f'$={approx(F_(mu))}$', 'A1').note('Multiply each value by its probability and add. Do not divide by the number of values.', 'Statistics: values in V1, probabilities in N1, then read the mean.')
        va = sum(v*v*w for v, w in zip(vs, ps)) - mu**2
        P = q.part(r'<p>Find $\mathrm{Var}(X)$.</p>', 2).ans('value', F_(va), sf=True, band=F_(sum(v*v*w for v, w in zip(vs, ps))) - back(F_(mu))**2).step(rf'${dstr(sum(v*v*w for v, w in zip(vs, ps)))}-{dots(F_(mu))}^2$', '(M1)', (F_(sum(v*v*w for v, w in zip(vs, ps))) - F_(mu)**2, F_(va))).step(f'$={approx(F_(va))}$', 'A1').slip(F_(sum(v*v*w for v, w in zip(vs, ps))), 'That is E(X²). Subtract the square of the mean.').slip(mp.sqrt(F_(va)), 'That is the standard deviation. The variance is its square.').note('Var(X) = E(X²) − [E(X)]². Square the values, not the probabilities.')
    else:
        game, one, does = r.choice([('throws a dart at a target', 'throw', 'hits the target'), ('kicks a ball at a goal', 'kick', 'scores'), ('throws a ball at a basket', 'throw', 'scores'), ('throws a ring at a post', 'throw', 'gets the ring over the post')])
        N, p = r.int(5, 12), R(r.int(12, 45), 100)
        K = r.int(3, N-1)
        pr = btail(N, F_(p), K)
        need(.02 < pr < .4)
        prize, fee = r.int(4, 24)*5, r.int(2, 8)
        prof = fee - prize*pr
        need(.1 < abs(prof) and prof > -1.5)
        q.stem = T('<p>In a game at a fair, each player § $§$ times. On each §, the probability that the player § is $§$, independently of all the other attempts. A player who § at least $§$ times wins a prize.</p>', game, q.g('N', N), one, does, q.g('p', dstr(p)), does, q.g('K', K))
        P = q.part('<p>Find the probability that a player wins a prize.</p>', 3).ans('value', pr, sf=True).step(rf'recognises $X\sim\mathrm{{B}}({N},\,{dstr(p)})$', '(M1)').step(rf'$\mathrm{{P}}(X\geq {K})$', '(A1)').step(f'$={approx(pr)}$', 'A1').slip(btail(N, F_(p), K+1), 'You found the probability of more than this number. “At least” includes the number itself.').slip(1-pr, 'That is the probability that the player does not win a prize.').note('Fixed number of trials, same probability, independent: use the binomial distribution. “At least” includes the number.', 'Distributions → Binomial → P(X ≥ k).')
        P = q.part(T('<p>A player pays $§$ dollars to play, and the prize is worth $§$ dollars. Find the expected profit for the owner of the game from each player.</p>', q.g('fee', fee), q.g('prize', prize)), 2).ans('value', prof, sf=True, band=fee - prize*back(pr)).step(rf'${fee}-{prize}\times {dots(pr)}$', '(M1)').step(f'$={approx(prof)}$ (dollars)', 'A1').slip(-prof, 'That is the player’s expected profit. The owner receives the fee and pays the prize.').note('Expected profit is the fee minus the prize multiplied by its probability. A negative answer means a loss.')
        M = r.int(4, 12)*10
        w = r.int(max(1, int(M*pr*.7)), int(M*pr*1.4) + 2)
        pw = btail(M, pr, w)
        need(.05 < pw < .95)
        P = q.part(T('<p>One day, $§$ people play the game. Find the probability that at least $§$ of them win a prize, assuming that their results are independent.</p>', q.g('M', M), q.g('w', w)), 3).ans('value', pw, sf=True, band=btail(M, back(pr), w)).step(rf'recognises a new binomial distribution, $\mathrm{{B}}({M},\,{dots(pr)})$', '(M1)(A1)').step(rf'probability $={approx(pw)}$', 'A1').note('Each player is now one trial, and the probability of success is your answer to part (a). Use its unrounded value.', 'Distributions → Binomial, with the stored value for p.')
