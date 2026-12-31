import math
import mpmath as mp
import sympy as sp
from ..core import family, need, root, S, sf3, approx, sig, dots, thousands
from ..tex import tx, signed, lin
from ..fig import Plane

R = sp.Rational
t, n, k = sp.symbols('t n k')
F_ = lambda v: mp.mpf(str(v))
Phi = mp.ncdf
inv = lambda p: mp.sqrt(2) * mp.erfinv(2*mp.mpf(p) - 1)


CONTEXTS = [
    ('The masses of loaves of bread produced by a bakery', 'mass', 'g', (780, 830), (8, 20), 0, 'loaves', 'loaf'),
    ('The lengths of adult trout in a lake', 'length', 'cm', (28, 46), (3, 6), 0, 'trout', 'trout'),
    ('The times taken by students to complete a puzzle', 'time', 'minutes', (18, 34), (3, 6), 0, 'students', 'student'),
    ('The volumes of juice dispensed by a machine', 'volume', 'ml', (248, 256), (2, 5), 0, 'cups', 'cup'),
    ('The lifetimes of a certain type of battery', 'lifetime', 'hours', (36, 60), (4, 9), 0, 'batteries', 'battery'),
    ('The heights of sunflowers grown in a field', 'height', 'cm', (150, 190), (9, 18), 0, 'sunflowers', 'sunflower'),
    ('The wingspans of a species of butterfly', 'wingspan', 'mm', (48, 70), (4, 8), 0, 'butterflies', 'butterfly'),
    ('The masses of melons grown on a farm', 'mass', 'g', (1200, 1600), (90, 170), 0, 'melons', 'melon'),
]


@family('stat.normal', 'Normal and binomial distributions',
        {'find_parameters': ['SL4.9', 'SL4.12'], 'conditional_binomial': ['SL4.9', 'SL4.8', 'SL4.6'],
         'symmetric_interval': ['SL4.9', 'SL4.12', 'SL4.8']}, (2,), 'A', {'find_parameters': 3, 'conditional_binomial': 3, 'symmetric_interval': 4})
def normal(q, r, route):
    sent, var, un, mr, sr, _, pl, sg = r.choice(CONTEXTS)
    mu, sd = r.int(*mr), r.int(*sr)
    U = r'\text{ ' + un + '}'
    N3 = lambda v: float(sf3(v).replace(r'\,', ''))
    if route == 'find_parameters':
        z1, z2 = r.uniform(-1.7, -.5), r.uniform(.5, 1.7)
        a, b = round(mu + z1*sd), round(mu + z2*sd)
        p1, p2 = round(float(Phi((a-mu)/sd)), 2), round(1-float(Phi((b-mu)/sd)), 2)
        need(.04 <= p1 <= .35 and .04 <= p2 <= .35 and p1 != p2 and b - a > 2)
        Z1, Z2 = inv(p1), inv(1 - F_(p2))
        s = (b-a)/(Z2-Z1)
        m = a - Z1*s
        c = round(float(m + r.choice([-1, 1])*r.uniform(.2, .45)*float(s)))
        need(c not in (a, b) and abs(c-m) > .05*s)
        up = c > m
        pr = 1-Phi((c-m)/s) if up else Phi((c-m)/s)
        m3, s3 = N3(m), N3(s)
        band = 1-Phi((c-F_(m3))/s3) if up else Phi((c-F_(m3))/s3)
        q.stem = (f'<p>{sent} are normally distributed with mean $\\mu$ {un} and standard deviation $\\sigma$ {un}.</p>'
                  f'<p>It is found that ${q.g("p1", sp.Integer(round(p1*100)))}\\%$ of the {pl} have a {var} less than ${q.g("a", a, thousands(str(a)))}{U}$ and '
                  f'${q.g("p2", sp.Integer(round(p2*100)))}\\%$ have a {var} greater than ${q.g("b", b, thousands(str(b)))}{U}$.</p>')
        A = q.part('<p>Find the value of $\\mu$ and the value of $\\sigma$.</p>', 5)
        A.ans('tuple', (m, s), rf'\mu={sf3(m)},\;\sigma={sf3(s)}', names=('μ', 'σ'), sf=True)
        A.step(rf'attempt to use an inverse normal value: $z_1={dots(Z1)}$ or $z_2={dots(Z2)}$', '(M1)', (Phi(Z1), F_(p1)), (1-Phi(Z2), F_(p2)))
        A.step(rf'$\frac{{{a}-\mu}}{{\sigma}}={dots(Z1)}$', 'A1', ((a-m)/s, Z1)).step(rf'$\frac{{{b}-\mu}}{{\sigma}}={dots(Z2)}$', 'A1', ((b-m)/s, Z2))
        A.step('attempt to solve the two equations simultaneously', '(M1)')
        A.step(rf'$\mu={sf3(m)},\;\sigma={sf3(s)}$ &nbsp; $({dots(m)},\;{dots(s)})$', 'A1')
        A.slip(((b-a)/(-Z2-Z1)*(-Z1)*0 + (a+b)/2, s), 'You took the mean as the midpoint of the two values. That only works when the two tail probabilities are equal.')
        A.note('Turn each percentage into a z-value (left-hand area!), write z = (x − μ)/σ twice, and solve. A quick sketch prevents sign errors.',
               'In Calculation, use invnorm(area to the left, 0, 1) for each z-value. For the second condition the left area is 1 − p. Then use Equations → system of 2 equations.')
        w = 'greater' if up else 'less'
        B = q.part(f'<p>Find the probability that a randomly chosen {sg} has a {var} {w} than ${q.g("c", c, thousands(str(c)))}{U}$.</p>', 2)
        q.stem += ''
        B.ans('value', pr, sf=True, band=band)
        B.step(rf'recognises the need to find $\mathrm{{P}}(X{">" if up else "<"}{c})$ with their $\mu$ and $\sigma$', '(M1)').step(f'$={approx(pr)}$', 'A1')
        B.slip(1-pr, 'You found the probability on the other side. Check the direction of the inequality.')
        B.note('Keep the unrounded μ and σ in your calculator. Rounded values can change the third figure.', 'Distributions → Normal, enter μ and σ, then choose the shaded side that matches the inequality.')
        q.up = up
    elif route == 'conditional_binomial':
        a = round(mu + r.uniform(-.9, .5)*sd)
        b = round(a + r.uniform(.6, 1.4)*sd)
        need(b > a + 1 and a != mu)
        nn, kk = r.int(6, 15), r.int(2, 5)
        p = 1-Phi(F_(a-mu)/sd)
        need(.25 < p < .85)
        kk = max(2, min(nn-2, round(float(nn*p)) + r.choice([0, 1, 1, 2])))
        pc = (Phi(F_(b-mu)/sd) - Phi(F_(a-mu)/sd))/p
        bt = lambda pp: sum(mp.binomial(nn, i)*pp**i*(1-pp)**(nn-i) for i in range(kk, nn+1))
        pb = bt(p)
        need(.03 < pb < .97)
        p3 = F_(N3(p))
        q.stem = (f'<p>{sent} are normally distributed with mean ${q.g("mu", mu, thousands(str(mu)))}{U}$ and standard deviation ${q.g("sd", sd)}{U}$.</p>')
        A = q.part(f'<p>Find the probability that a randomly chosen {sg} has a {var} greater than ${q.g("a", a, thousands(str(a)))}{U}$.</p>', 2).ans('value', p, sf=True)
        A.step(rf'$\mathrm{{P}}(X>{a})$', '(M1)').step(f'$={approx(p)}$', 'A1').slip(1-p, 'You found P(X < a). The question asks for greater than.')
        A.note('Write the probability statement before you use the calculator: it earns the method mark.', 'Distributions → Normal, enter μ and σ, and choose the right-hand tail.')
        B = q.part(f'<p>Given that a randomly chosen {sg} has a {var} greater than ${q.g("a", a, thousands(str(a)))}{U}$, find the probability that the {var} is less than ${q.g("b", b, thousands(str(b)))}{U}$.</p>', 3).ans('value', pc, sf=True, band=(Phi(F_(b-mu)/sd) - Phi(F_(a-mu)/sd))/p3)
        B.step('recognises conditional probability', '(M1)').step(rf'$\frac{{\mathrm{{P}}({a}&lt;X&lt;{b})}}{{\mathrm{{P}}(X>{a})}}=\frac{{{dots(pc*p)}}}{{{dots(p)}}}$', '(A1)').step(f'$={approx(pc)}$', 'A1')
        B.slip(pc*p, 'You found P(a < X < b) but did not divide by the probability of the condition, P(X > a).').slip(Phi(F_(b-mu)/sd), 'You ignored the condition. “Given that” means divide by P(X > a).')
        B.note('“Given that” always means a fraction, with the condition’s probability underneath.')
        C = q.part(f'<p>A random sample of ${q.g("n", nn)}$ {pl} is selected. Find the probability that at least ${q.g("k", kk)}$ of them have a {var} greater than ${q.g("a", a, thousands(str(a)))}{U}$.</p>', 3)
        C.ans('value', pb, sf=True, band=bt(p3))
        C.step(rf'recognises a binomial distribution: $Y\sim\mathrm{{B}}({nn},\;{dots(p)})$', '(M1)').step(rf'$\mathrm{{P}}(Y\geq {kk})=1-\mathrm{{P}}(Y\leq {kk-1})$', '(M1)').step(f'$={approx(pb)}$', 'A1')
        C.slip(pb - mp.binomial(nn, kk)*p**kk*(1-p)**(nn-kk), f'You found P(Y > {kk}). “At least” includes {kk} itself.')
        C.slip(1-pb, 'You found the complement. Check which end “at least” refers to.')
        C.note('State the distribution, B(n, p), with your unrounded p from part (a). “At least k” is 1 − P(Y ≤ k − 1).', 'Distributions → Binomial, enter n and p, then choose the right-hand option P(k ≤ X).')
    else:
        pp = r.choice([80, 85, 88, 90, 92, 94, 95, 96, 97])
        p = F_(pp)/100
        K = inv((1+p)/2)*sd
        qq = r.choice([90, 95, 99])
        need(qq != pp)
        val = mp.log(1-F_(qq)/100)/mp.log(p)
        N = int(mp.ceil(val))
        need(abs(val - mp.nint(val)) > .02 and N < 160)
        q.stem = (f'<p>{sent} are normally distributed with mean ${q.g("mu", mu, thousands(str(mu)))}{U}$ and standard deviation ${q.g("sd", sd)}{U}$.</p>'
                  f'<p>The probability that a randomly chosen {sg} has a {var} within $w$ {un} of the mean is ${q.g("p", str(p if pp % 10 else F_(pp)/100)[:4])}$.</p>')
        A = q.part('<p>Find the value of $w$.</p>', 3).ans('value', K, sf=True)
        A.step(rf'recognises symmetry: $\mathrm{{P}}(X&lt;{mu}+w)={sig((1+p)/2, 4).rstrip("0")}$ &nbsp; <b>or</b> &nbsp; $\mathrm{{P}}(X&lt;{mu}-w)={sig((1-p)/2, 3).rstrip("0")}$', '(M1)', (Phi(K/sd), (1+p)/2))
        A.step(f'${mu}+w={dots(mu+K, 7)}$', '(A1)').step(f'$w={approx(K)}$', 'A1')
        A.slip(inv(p)*sd, 'You put the whole probability to the left. The middle region leaves equal tails, so the left area is (1 + p)/2.').slip(mu+K, 'That is the upper boundary, μ + w. Subtract the mean to get w.')
        A.note('Sketch the bell curve and shade the middle. The two tails share 1 − p equally.', 'Calculation: invnorm((1 + p)/2, μ, σ), then subtract μ.')
        B = q.part(f'<p>A random sample of $n$ {pl} is selected. Find the least value of $n$ for which the probability that at least one of them has a {var} <b>more</b> than $w$ {un} from the mean is greater than ${q.g("q", str(F_(qq)/100)[:4])}$.</p>', 4)
        ps, qs = str(p)[:4], str(F_(qq)/100)[:4]
        B.ans('value', sp.Integer(N))
        B.step(rf'recognises that $\mathrm{{P}}(\text{{at least one}})=1-\mathrm{{P}}(\text{{none}})$', '(M1)').step(f'$1-{ps}^n>{qs}$', 'A1', lambda: 1-p**N > F_(qq)/100 >= 1-p**(N-1))
        B.step(rf'$n>{dots(val)}$', '(A1)', (p**val, 1-F_(qq)/100)).step(f'least value is $n={N}$', 'A1')
        B.slip(sp.Integer(N-1), 'You rounded down. With n one smaller the probability is still below the target.')
        B.slip(sp.Integer(int(mp.ceil(mp.log(1-F_(qq)/100)/mp.log(1-p)))), 'You used the probability of being inside the interval as the “success”. The question counts those more than w away.')
        B.note('“At least one” = 1 − P(none). Then test the integers on each side of the boundary.', 'Equations → solver, or a Sequences table of 1 − pⁿ.')


@family('calc.kinematics', 'Kinematics',
        {'rest_and_distance': ['SL5.9'], 'furthest_from_origin': ['SL5.9', 'SL5.8'], 'two_particles': ['SL5.9', 'SL5.8']},
        (2,), 'A', {'rest_and_distance': 2, 'furthest_from_origin': 4, 'two_particles': 4}, points='OPQ')
def kinematics(q, r, route):
    f = lambda e: sp.lambdify(t, e, 'mpmath')
    ms, un = r'\text{ m\,s}^{' + S('-1') + '}', r'\text{ m}'
    who = r.choice(['A particle', 'A toy car', 'A robot', 'A bead'])
    unit = '$t$ seconds'
    def zeros(g, T, m=600):
        h = [mp.mpf(T)*i/m for i in range(m+1)]
        v = [g(x) for x in h]
        return [root(g, h[i], h[i+1]) for i in range(m) if v[i]*v[i+1] < 0]
    if route in ('rest_and_distance', 'furthest_from_origin'):
        kind = r.choice(['decay', 'grow', 'esin', 'sqrt', 'poly'])
        a, b, c = r.int(2, 9), r.int(2, 6), r.int(1, 4)
        v, T, vt = {
            'decay': (a*sp.exp(-t/b)*sp.cos(c*t/2), r.int(5, 8), rf'{a}\mathrm{{e}}^{{-\frac{{t}}{{{b}}}}}\cos ' + (rf'\frac{{{"" if c == 1 else c}t}}{{2}}' if c % 2 else ('t' if c == 2 else f'{c//2}t'))),
            'grow': (t*sp.sin(t) - R(c, 2), r.int(5, 8), rf't\sin t-{tx(R(c, 2)) if c % 2 else c//2}'),
            'esin': (sp.exp(sp.sin(t)) - R(b, 4), r.int(6, 10), rf'\mathrm{{e}}^{{\sin t}}-{sp.Float(b/4, 3) if b % 4 else b//4}'.replace('0000', '')),
            'sqrt': (a*sp.cos(sp.sqrt(t)*c) + R(b, 2), r.int(6, 12), rf'{a}\cos\left({"" if c == 1 else c}\sqrt{{t}}\right)+{tx(R(b, 2)) if b % 2 else b//2}'),
            'poly': ((t-c)*sp.log(t+1) - R(b, 4), r.int(4, 7), rf'\left(t-{c}\right)\ln\left(t+1\right)-{tx(R(b, 4))}')}[kind]
        if kind == 'esin':
            need(b != 4)
            vt = rf'\mathrm{{e}}^{{\sin t}}-{str(b/4).rstrip("0").rstrip(".")}'
        g = f(v)
        z = zeros(g, T)
        need(1 <= len(z) <= 2 and all(.35 < x < T-.35 for x in z) and abs(g(mp.mpf(0))) > .1)
        knots = [mp.mpf(0)] + z + [mp.mpf(T)]
        pieces = [mp.quad(g, [knots[i], knots[i+1]]) for i in range(len(knots)-1)]
        need(all(abs(p) > .25 for p in pieces))
        q.stem = (f'<p>{who} moves in a straight line. Its velocity, $v{ms}$, at time {unit} is given by</p><p class="eq">$v(t)={q.g("v", v, vt)}$, for ${S("0")}\\leq t\\leq {q.g("T", T)}$.</p>')
        if route == 'rest_and_distance':
            zt = ',\\;'.join(sf3(x) for x in z)
            A = q.part(f'<p>Find the value{"s" if len(z) > 1 else ""} of $t$ when the {who.split(" ", 1)[1]} is at rest.</p>', 2)
            A.ans('set', z, zt, sf=True).step('recognises that $v=0$', '(M1)').step(f'$t={zt}$ &nbsp; $({",".join(dots(x) for x in z)})$', 'A1', *[(g(x), 0) for x in z])
            A.note('“At rest” means v = 0. Check the graph for every crossing in the given interval.', 'Grapher: enter v(t), plot over the given domain, then Calculate → Zeros.')
            ac = mp.diff(g, z[0])
            need(abs(ac) > .05)
            B = q.part(f'<p>Find the acceleration of the {who.split(" ", 1)[1]} when it is {"first " if len(z) > 1 else ""}at rest.</p>', 2).ans('value', ac, sf=True, band=mp.diff(g, F_(sf3(z[0]))))
            B.step("recognises that $a=v'(t)$", '(M1)').step(rf'$={approx(ac)}\;(\text{{m\,s}}^{{-2}})$', 'A1').slip(-ac, 'Check the sign: the velocity is ' + ('increasing' if ac > 0 else 'decreasing') + ' at that moment.')
            B.note('Acceleration is the gradient of the velocity graph. No algebra is needed in Paper 2.', 'Calculation: use diff(v(x), x, your stored value).')
            D = sum(abs(p) for p in pieces)
            C = q.part(f'<p>Find the total distance travelled by the {who.split(" ", 1)[1]}.</p>', 2).ans('value', D, sf=True)
            C.step(rf'$\int_0^{{{T}}}\left|v(t)\right|\,\mathrm{{d}}t$', '(M1)').step(f'$={approx(D)}\\;(\\text{{m}})$', 'A1', (D, mp.quad(lambda x: abs(g(x)), knots)))
            C.slip(abs(sum(pieces)), 'You found the displacement. For distance, integrate |v| so that backward motion still counts as positive.').slip(sum(pieces), 'You found the displacement. For distance, integrate |v|.')
            C.note('Distance is ∫|v| dt and displacement is ∫v dt. Look for the word “distance”.', 'Calculation: int(abs(v(x)), x, 0, T).')
        else:
            s0 = r.nz(-4, 6)
            pos = [mp.mpf(s0)]
            for p in pieces:
                pos.append(pos[-1] + p)
            order = sorted(range(len(pos)), key=lambda i: -abs(pos[i]))
            best = order[0]
            need(0 < best < len(pos)-1 and abs(pos[best]) - abs(pos[order[1]]) > .1)
            q.stem += f'<p>The displacement of the {who.split(" ", 1)[1]} from a fixed point $O$ is $s$ metres. When $t={S("0")}$, $s={q.g("s0", s0)}$.</p>'
            nm = who.split(" ", 1)[1]
            A = q.part(f'<p>Find the displacement of the {nm} from $O$ when $t={q.g("T", T)}$.</p>', 3).ans('value', pos[-1], sf=True)
            A.step(rf'recognises that $s(t)={s0}+\int_0^{{t}} v\,\mathrm{{d}}t$', '(M1)').step(rf'$\int_0^{{{T}}}v(t)\,\mathrm{{d}}t={dots(sum(pieces))}$', '(A1)').step(f'$s={approx(pos[-1])}\\;(\\text{{m}})$', 'A1')
            A.slip(sum(pieces), 'You found the change in displacement but did not add the starting position.')
            A.note('An integral of velocity gives the change in position. Always add the starting value.', 'Calculation: int(v(x), x, 0, T), then add s(0).')
            B = q.part(f'<p>Find the maximum distance of the {nm} from $O$ for ${S("0")}\\leq t\\leq {q.g("T", T)}$.</p>', 4).ans('value', abs(pos[best]), sf=True)
            B.step('recognises that $s$ has a maximum or minimum when $v=0$', '(M1)').step(f'$t={",\\;".join(dots(x) for x in z)}$', '(A1)', *[(g(x), 0) for x in z])
            B.step('attempt to compare $|s|$ at the turning points and at the end points: ' + ', '.join(f'$s({"0" if i == 0 else (str(T) if i == len(pos)-1 else sf3(knots[i]))})={sf3(p) if i else s0}$' for i, p in enumerate(pos)), '(M1)')
            B.step(f'greatest distance is ${approx(abs(pos[best]))}\\;(\\text{{m}})$', 'A1')
            B.slip(abs(pos[-1]), 'You used only the final position. The particle turns round before the end.').slip(abs(pos[best]-s0), 'You left out the starting position.')
            B.note('Greatest distance from O: check |s| at every rest time and at both ends, then choose the largest.')
    else:
        a, b = r.int(3, 12), r.int(2, 6)
        kind = r.choice(['exp', 'log', 'sqrt'])
        c = R(r.int(3, 16), 10)
        vP, vPt = {'exp': (a*(1-sp.exp(-t/b)), rf'{a}\left(1-\mathrm{{e}}^{{-\frac{{t}}{{{b}}}}}\right)'), 'log': (a*sp.log(t+1), rf'{a}\ln\left(t+1\right)'),
                   'sqrt': (a*sp.sqrt(t), rf'{a}\sqrt{{t}}')}[kind]
        vQ = c*t
        d = f(vP - vQ)
        D = lambda T: mp.quad(d, [0, T/4, T])
        z = [x for x in zeros(d, 40, 400) if x > .01]
        need(len(z) == 1 and z[0] > 1)
        T1 = z[0]
        need(D(mp.mpf(60)) < 0 and T1 < 20)
        T2 = root(D, T1, 60)
        gap = D(T1)
        need(gap > 1)
        ct = str(float(c)) if c.q != 1 else str(c)
        q.stem = (f'<p>Two particles, $P$ and $Q$, start from the same point at time $t={S("0")}$ and move in the same direction along a straight line. '
                  f'Their velocities, in $\\text{{m\\,s}}^{{-{S("1")}}}$, at time {unit}, for $t\\geq {S("0")}$, are given by</p><p class="eq">$v_P={q.g("vP", vP, vPt)}\\quad$ and $\\quad v_Q={q.g("vQ", vQ, ct + "t" if c != 1 else "t")}$.</p>')
        A = q.part(f'<p>Find the value of $t$, for $t>{S("0")}$, at which the particles have the same velocity.</p>', 2).ans('value', T1, sf=True)
        A.step('$v_P=v_Q$', '(M1)').step(f'$t={approx(T1)}$', 'A1', (d(T1), 0)).note('Equal velocity means the two velocity graphs cross.', 'Grapher: plot both velocities, then Calculate → Intersection.')
        B = q.part('<p>Find the greatest distance between the particles before they meet again.</p>', 3).ans('value', gap, sf=True, band=D(F_(sf3(T1))))
        B.step('recognises that the distance between them is greatest when $v_P=v_Q$', '(M1)').step(rf'$\int_0^{{{dots(T1)}}}\left(v_P-v_Q\right)\,\mathrm{{d}}t$', '(A1)').step(f'$={approx(gap)}\\;(\\text{{m}})$', 'A1')
        B.note('The gap grows while P is faster and shrinks once Q is faster, so it peaks when the velocities match.', 'Calculation: int(v_P − v_Q, x, 0, answer to (a)).')
        C = q.part('<p>Find the value of $t$ at which the particles meet again.</p>', 3).ans('value', T2, sf=True)
        C.step(rf'$\int_0^{{T}}\left(v_P-v_Q\right)\,\mathrm{{d}}t=0$', '(M1)').step('attempt to solve for $T$ using a graph or an integrated expression', '(M1)').step(f'$T={approx(T2)}$', 'A1', (D(T2), 0))
        C.slip(T1, 'That is when their velocities are equal. They meet when their displacements are equal.').slip(2*T1, 'The gap doesn’t close at the same rate it opened. Set the integral of v_P − v_Q equal to zero.')
        C.note('“Meet” is about position, so set the integral of the velocity difference to zero.', 'Grapher: plot int(v_P − v_Q, t, 0, x), then Calculate → Zeros.')


@family('geom.triangles_circles', 'Triangles, sectors and segments',
        {'two_triangles': ['SL3.2'], 'segment_equation': ['SL3.4'], 'quadrilateral': ['SL3.2', 'SL3.3']},
        (2,), 'A', {'two_triangles': 3, 'segment_equation': 3, 'quadrilateral': 3}, points='ABCDO')
def geometry(q, r, route):
    rad, deg, cm = mp.radians, mp.degrees, r'\text{ cm}'
    if route == 'two_triangles':
        c, al = r.int(8, 18), r.int(24, 52)
        a = R(r.int(11, 34), 2)
        need(c*mp.sin(rad(al))*mp.mpf('1.08') < float(a) < c*.93)
        a_ = F_(float(a))
        s = c*mp.sin(rad(al))/a_
        C1 = deg(mp.asin(s))
        C2 = 180 - C1
        ar = lambda C: a_*c*mp.sin(rad(180-al-C))/2
        d = ar(C1) - ar(C2)
        at = str(float(a)).rstrip('0').rstrip('.')
        q.stem = (f'<p>In triangle $ABC$, $AB={q.g("c", c)}{cm}$, $BC={q.g("a", at)}{cm}$ and $\\mathrm{{B\\hat{{A}}C}}={q.g("al", al)}^\\circ$.</p>')
        A = q.part('<p>Find the two possible values of $\\mathrm{A\\hat{C}B}$.</p>', 4).ans('set', [C1, C2], rf'{sf3(C1)}^\circ,\;{sf3(C2)}^\circ', sf=True)
        A.step(rf'attempt to use the sine rule: $\frac{{\sin \mathrm{{A\hat{{C}}B}}}}{{{c}}}=\frac{{\sin {al}^\circ}}{{{at}}}$', 'M1', (mp.sin(rad(C1))/c, mp.sin(rad(al))/a_))
        A.step(rf'$\sin \mathrm{{A\hat{{C}}B}}={dots(s)}$', '(A1)').step(rf'${sf3(C1)}^\circ,\;{sf3(C2)}^\circ$ &nbsp; $({dots(C1)}^\circ,\;{dots(C2)}^\circ)$', 'A1A1')
        A.slip([C1], 'You found only the acute angle. Sine is also positive in the second quadrant, so check 180° − C.')
        A.note('Two sides and an angle not between them can give two triangles. Test 180° − C each time.', 'Set the angle unit to degrees in Settings before you start.')
        B = q.part('<p>Find the difference between the areas of the two possible triangles.</p>', 4).ans('value', d, sf=True)
        B.step(rf'attempt to find $\mathrm{{A\hat{{B}}C}}$ for both triangles: ${dots(180-al-C1)}^\circ$ and ${dots(180-al-C2)}^\circ$', '(M1)')
        B.step(rf'attempt to use $\frac{{1}}{{2}}ac\sin B$', '(M1)').step(f'correct areas, subtracted: ${dots(ar(C1))}-{dots(ar(C2))}$', '(A1)', (ar(C1), c*mp.sin(rad(al))/2*(c*mp.cos(rad(al)) + mp.sqrt(a_**2-(c*mp.sin(rad(al)))**2))))
        B.step(rf'$={approx(d)}\;(\text{{cm}}^2)$', 'A1')
        B.slip(ar(C1), 'That is the area of the larger triangle only.').slip(ar(C2), 'That is the area of the smaller triangle only.')
        B.note('For each triangle, find the third angle first, then use ½ac sin B with that angle.')
    elif route == 'segment_equation':
        rr, th0 = r.int(4, 15), r.uniform(.9, 2.6)
        area = sig(rr*rr/2*(th0-math.sin(th0)), 3)
        Aq = F_(area)
        g = lambda x: rr*rr*(x-mp.sin(x))/2 - Aq
        th = root(g, '.3', mp.pi)
        need(th < 2.15)
        P = rr*th + 2*rr*mp.sin(th/2)
        a0, a1 = math.pi/2 - float(th)/2, math.pi/2 + float(th)/2
        p = lambda an: (rr*math.cos(an), rr*math.sin(an))
        q.figure = (Plane(250, 230).region((0, 0), rr, a0, a1).circle((0, 0), rr).seg((0, 0), p(a0)).seg((0, 0), p(a1)).seg(p(a0), p(a1)).dot((0, 0))
                    .angle((0, 0), p(a0), p(a1), 'θ', 15, 1.7).text((0, 0), 'O', 0, 14).text(p(a1), 'A', -11, -5).text(p(a0), 'B', 11, -5).svg())
        q.stem = (f'<p>The following diagram shows a circle with centre $O$ and radius ${q.g("r", rr)}{cm}$. The points $A$ and $B$ lie on the circle and $\\mathrm{{A\\hat{{O}}B}}=\\theta$, where $\\theta$ is measured in radians and ${S("0")}<\\theta<\\pi$.</p>{{FIG}}'
                  f'<p>The region enclosed by the chord $[AB]$ and the minor arc $AB$ is shaded. The area of this region is ${q.g("A", area)}\\text{{ cm}}^{S("2")}$.</p>')
        A = q.part('<p>Find the value of $\\theta$.</p>', 4).ans('value', th, sf=True)
        A.step(rf'attempt to subtract the area of triangle $OAB$ from the area of sector $OAB$', '(M1)').step(rf'$\frac{{1}}{{2}}\left({rr}\right)^2\theta-\frac{{1}}{{2}}\left({rr}\right)^2\sin\theta={area}$', 'A1', (rr*rr*(th-mp.sin(th))/2, Aq))
        A.step('attempt to solve their equation', '(M1)').step(rf'$\theta={approx(th)}$', 'A1').slip(2*Aq/rr**2, 'You used the area of the whole sector. The shaded segment is the sector minus the triangle.')
        A.note('Segment = sector − triangle. The equation θ − sin θ = constant has no algebraic solution, so solve it graphically.', 'Equations → solver, or plot both sides in Grapher. The angle unit must be radians.')
        B = q.part('<p>Find the perimeter of the shaded region.</p>', 3).ans('value', P, sf=True, band=rr*F_(sf3(th)) + 2*rr*mp.sin(F_(sf3(th))/2))
        B.step(rf'arc length $={rr}\theta\;({dots(rr*th)})$', '(A1)').step(rf'attempt to find the chord: $AB=2\times {rr}\sin\frac{{\theta}}{{2}}\;({dots(2*rr*mp.sin(th/2))})$', '(M1)', (2*rr*mp.sin(th/2), mp.sqrt(2*rr*rr*(1-mp.cos(th)))))
        B.step(rf'$={approx(P)}\;(\text{{cm}})$', 'A1').slip(rr*th, 'That is only the arc. The boundary of the shaded region also includes the chord AB.').slip(rr*th+2*rr, 'You added two radii. The straight edge of the shaded region is the chord AB.')
        B.note('Trace the boundary of the shaded region with your finger: here it is one arc and one chord.')
    else:
        AB, BC, be = r.int(5, 13), r.int(5, 13), r.int(62, 118)
        CD, de = r.int(4, 11), r.int(58, 112)
        AC = mp.sqrt(AB*AB + BC*BC - 2*AB*BC*mp.cos(rad(be)))
        need(AC > CD*1.12 and AB != BC)
        sA = CD*mp.sin(rad(de))/AC
        CA = deg(mp.asin(sA))
        g_ = 180 - de - CA
        need(25 < g_ < 110)
        a1, a2 = AB*BC*mp.sin(rad(be))/2, AC*CD*mp.sin(rad(g_))/2
        ac = float(AC)
        A_, C_ = (0, 0), (ac, 0)
        ba = math.acos((AB*AB + ac*ac - BC*BC)/(2*AB*ac))
        B_ = (AB*math.cos(ba), AB*math.sin(ba))
        AD = ac*math.sin(math.radians(float(g_)))/math.sin(math.radians(de))
        D_ = (AD*math.cos(math.radians(float(CA))), -AD*math.sin(math.radians(float(CA))))
        need(D_[0] > .3)
        q.figure = (Plane(280, 230).seg(A_, B_).seg(B_, C_).seg(C_, D_).seg(D_, A_).seg(A_, C_, True).angle(B_, A_, C_, f'{be}°', 18, 1.7).angle(D_, C_, A_, f'{de}°', 18, 1.7)
                    .text(A_, 'A', -13).text(B_, 'B', 0, -12).text(C_, 'C', 13).text(D_, 'D', 0, 13).mid(A_, B_, str(AB)).mid(B_, C_, str(BC)).mid(C_, D_, str(CD)).svg())
        q.stem = (f'<p>The following diagram shows quadrilateral $ABCD$, where $AB={q.g("AB", AB)}{cm}$, $BC={q.g("BC", BC)}{cm}$, $CD={q.g("CD", CD)}{cm}$, '
                  f'$\\mathrm{{A\\hat{{B}}C}}={q.g("B", be)}^\\circ$ and $\\mathrm{{A\\hat{{D}}C}}={q.g("D", de)}^\\circ$.</p>{{FIG}}')
        A = q.part('<p>Find the length of $AC$.</p>', 3).ans('value', AC, sf=True)
        A.step('attempt to use the cosine rule', '(M1)').step(rf'$AC^2={AB}^2+{BC}^2-2({AB})({BC})\cos {be}^\circ$', '(A1)').step(rf'$AC={approx(AC)}\;(\text{{cm}})$', 'A1')
        A.slip(AC**2, 'You found AC². Take the square root.').note('Two sides and the angle between them: cosine rule.', 'Set the angle unit to degrees in Settings.')
        B = q.part('<p>Find the area of quadrilateral $ABCD$.</p>', 5).ans('value', a1+a2, sf=True)
        B.step(rf'attempt to use the sine rule: $\frac{{\sin\mathrm{{C\hat{{A}}D}}}}{{{CD}}}=\frac{{\sin {de}^\circ}}{{{dots(AC)}}}$', '(M1)').step(rf'$\mathrm{{C\hat{{A}}D}}={dots(CA)}^\circ$, so $\mathrm{{A\hat{{C}}D}}={dots(g_)}^\circ$', '(A1)', (CA+de+g_, 180))
        B.step(r'attempt to use $\frac{1}{2}ab\sin C$ for both triangles', 'M1').step(f'${dots(a1)}+{dots(a2)}$', '(A1)').step(rf'$={approx(a1+a2)}\;(\text{{cm}}^2)$', 'A1')
        B.slip(a1, 'That is triangle ABC only.').slip(a2, 'That is triangle ACD only.')
        B.note('Split along AC, find the missing angle in the second triangle, then add two ½ab sin C areas.')


@family('alg.proof', 'Proof by induction and contradiction',
        {'divisibility': ['AHL1.15'], 'series': ['AHL1.15', 'SL1.8'], 'nth_derivative': ['AHL1.15', 'AHL5.12', 'SL5.6'], 'contradiction': ['AHL1.15', 'SL1.6']},
        (1,), 'A', {'divisibility': 3, 'series': 3, 'nth_derivative': 4, 'contradiction': 4})
def proof(q, r, route):
    end = 'Since the statement is true for $n=1$, and its truth for $n=k$ implies its truth for $n=k+1$, it is true for all $n\\in\\mathbb{Z}^+$.'
    note = '<i>Award the final <b>R1</b> only if at least four of the previous marks have been awarded.</i>'
    Zp = f'$n\\in\\mathbb{{Z}}^+$'
    tip = 'Write the assumption for n = k explicitly, use it visibly in the k + 1 step, and finish with the full concluding sentence. That sentence is a mark.'
    if route == 'divisibility':
        if r.random() < .5:
            a, m = r.int(3, 9), r.choice([0, 1, 1, 2])
            d = (a-1)**2
            c = m*d - (a-1)
            j = (a-1)*c//d if (a-1)*c % d == 0 else None
            jj = R((a-1)*c, d)
            need(c != 0 and jj.q == 1)
            e = a**n + c*n - 1
            et = f'{a}^n' + (signed(c) if abs(c) != 1 else ('+' if c > 0 else '-')) + 'n-1'
            P = q.part(f'<p>Prove by mathematical induction that ${q.g("f", e, et)}$ is divisible by ${q.g("d", d)}$ for all {Zp}.</p>', 7).proof()
            P.step(f'when $n=1$: ${a}{signed(c)}-1={a+c-1}$, which is divisible by {d}, so the statement is true for $n=1$', 'R1', ((a+c-1) % d, 0))
            P.step(f'assume true for $n=k$: ${et.replace("n", "k")}={d}M$, where $M\\in\\mathbb{{Z}}$', 'M1')
            P.step(f'consider $n=k+1$: ${a}^{{k+1}}{signed(c)}(k+1)-1$', 'M1')
            P.step(f'$={a}\\left({d}M{signed(-c)}k+1\\right){signed(c)}(k+1)-1$', 'A1', (sp.expand(a*(k*3 - c*n + 1) + c*(n+1) - 1), sp.expand(3*a*k - a*c*n + a + c*n + c - 1)))
            last = lin([(a*d, 'M'), (-(a-1)*c, 'k'), (c+a-1, '')])
            P.step(f'$={last}$', 'A1', (-(a-1)*c, sp.expand(-a*c + c)))
            P.step(f'$={d}\\left({lin([(a, "M"), (-jj, "k"), (R(c+a-1, d), "")])}\\right)$, which is divisible by {d}', 'A1', (jj*d, (a-1)*c), lambda: (c+a-1) % d == 0)
        else:
            y = r.int(2, 6)
            X = r.choice([X for X in range(2, 9) if X*X - y > 1 and (X + y*y) % (X*X - y) == 0] or [0])
            need(X)
            d = X*X - y
            e = X**(2*n+1) + sp.Integer(y)**(n+2)
            P = q.part(f'<p>Prove by mathematical induction that ${q.g("f", e, f"{X}^{{2n+1}}+{y}^{{n+2}}")}$ is divisible by ${q.g("d", d)}$ for all {Zp}.</p>', 7).proof()
            v1 = X**3 + y**3
            P.step(f'when $n=1$: ${X}^3+{y}^3={v1}={d}\\times {v1//d}$, so the statement is true for $n=1$', 'R1', (v1, d*(v1//d)))
            P.step(f'assume true for $n=k$: ${X}^{{2k+1}}+{y}^{{k+2}}={d}M$, where $M\\in\\mathbb{{Z}}$', 'M1')
            P.step(f'consider $n=k+1$: ${X}^{{2k+3}}+{y}^{{k+3}}$', 'M1')
            P.step(f'$={X*X}\\left({d}M-{y}^{{k+2}}\\right)+{y}\\times {y}^{{k+2}}$', 'A1')
            P.step(f'$={X*X*d}M-{d}\\times {y}^{{k+2}}$' if d != 1 else '', 'A1', (y - X*X, -d))
            P.step(f'$={d}\\left({X*X}M-{y}^{{k+2}}\\right)$, which is divisible by {d}', 'A1')
        P.step(end, 'R1').step(note).note(tip)
    elif route == 'series':
        kind = r.choice(['geo', 'geo', 'tele', 'tele', 'fact2'])
        rr = sp.Symbol('r')
        if kind == 'geo':
            a = r.int(2, 6)
            u, U = rr*a**rr, (a + ((a-1)*n - 1)*a**(n+1))/sp.Integer((a-1)**2)
            ut, Ut = f'r\\,{a}^r', (f'(n-1){a}^{{n+1}}+2' if a == 2 else rf'\frac{{{a}+\left({lin([(a-1, "n"), (-1, "")])}\right){a}^{{n+1}}}}{{{(a-1)**2}}}')
            mid = (f'$=(k-1)2^{{k+1}}+2+(k+1)2^{{k+1}}$', f'$=2k\\times 2^{{k+1}}+2$', '$=k\\,2^{k+2}+2$') if a == 2 else (
                rf'$=\frac{{{a}+\left({a-1}k-1\right){a}^{{k+1}}}}{{{(a-1)**2}}}+(k+1){a}^{{k+1}}$',
                rf'$=\frac{{{a}+\left({a-1}k-1+{(a-1)**2}k+{(a-1)**2}\right){a}^{{k+1}}}}{{{(a-1)**2}}}=\frac{{{a}+\left({a*(a-1)}k+{a*(a-2)}\right){a}^{{k+1}}}}{{{(a-1)**2}}}$',
                rf'$=\frac{{{a}+\left({a-1}(k+1)-1\right){a}^{{k+2}}}}{{{(a-1)**2}}}$')
            cl = [(sp.expand((a-1)*k - 1 + (a-1)**2*(k+1)), a*(a-1)*k + a*(a-2)), (a*(a-1)*k + a*(a-2), sp.expand(a*((a-1)*(k+1) - 1)))]
        elif kind == 'tele':
            m, c = r.int(2, 5), r.int(1, 5)
            need(sp.gcd(m, c) == 1 and c != m)
            f1 = lin([(m, 'r'), (c-m, '')])
            u, U = 1/((m*rr - m + c)*(m*rr + c)), n/(c*(m*n + c))
            ut = rf'\frac{{1}}{{\left({f1}\right)\left({m}r+{c}\right)}}'
            Ut = rf'\frac{{n}}{{{"" if c == 1 else c}' + (rf'\left({m}n+{c}\right)}}' if c > 1 else f'{m}n+{c}}}')
            fk = lambda v: rf'\frac{{{v}}}{{{"" if c == 1 else c}\left({m}k+{c}\right)}}'
            mid = (rf'$={fk("k")}+\frac{{1}}{{\left({m}k+{c}\right)\left({m}k+{m+c}\right)}}$',
                   rf'$=\frac{{k\left({m}k+{m+c}\right)+{c}}}{{{"" if c == 1 else c}\left({m}k+{c}\right)\left({m}k+{m+c}\right)}}=\frac{{\left({m}k+{c}\right)\left(k+1\right)}}{{{"" if c == 1 else c}\left({m}k+{c}\right)\left({m}k+{m+c}\right)}}$',
                   rf'$=\frac{{k+1}}{{{"" if c == 1 else c}\left({m}(k+1)+{c}\right)}}$')
            cl = [(sp.expand(k*(m*k+m+c) + c), sp.expand((m*k+c)*(k+1)))]
        else:
            u, U, ut, Ut = rr/sp.factorial(rr+1), 1 - 1/sp.factorial(n+1), r'\frac{r}{(r+1)!}', r'1-\frac{1}{(n+1)!}'
            mid = (r'$=1-\frac{1}{(k+1)!}+\frac{k+1}{(k+2)!}$', r'$=1-\frac{(k+2)-(k+1)}{(k+2)!}$', r'$=1-\frac{1}{(k+2)!}$')
            cl = [(1 - R(1, 720) + R(6, 5040), 1 - R(1, 5040))]
        P = q.part(rf'<p>Prove by mathematical induction that $\displaystyle\sum_{{r={S("1")}}}^{{n}}{q.g("u", u, ut)}={q.g("U", U, Ut)}$ for all {Zp}.</p>', 7).proof()
        P.step(f'when $n=1$: left-hand side $={tx(u.subs(rr, 1))}$ and right-hand side $={tx(sp.simplify(U.subs(n, 1)))}$, so the statement is true for $n=1$', 'R1', (u.subs(rr, 1), U.subs(n, 1)))
        Uk = Ut.replace('n', 'k')
        P.step(rf'assume true for $n=k$: $\sum_{{r=1}}^{{k}}{ut}={Uk}$', 'M1')
        P.step(rf'consider $n=k+1$: add the $(k+1)$th term to both sides', 'M1').step(mid[0], 'A1').step(mid[1], 'A1', *cl).step(mid[2], 'A1')
        P.step(end, 'R1').step(note).note(tip)
    elif route == 'nth_derivative':
        x = sp.Symbol('x')
        kind = r.choice(['xe', 'xe', 'recip'])
        if kind == 'xe':
            a = r.choice([-3, -2, 2, 3, 4, 5])
            y, yn = x*sp.exp(a*x), sp.Integer(a)**(n-1)*(a*x+n)*sp.exp(a*x)
            at = f'{a}' if a > 0 else f'({a})'
            ex = rf'\mathrm{{e}}^{{{a}x}}'
            yt, ynt = 'x' + ex, rf'{at}^{{n-1}}\left({a}x+n\right){ex}'
            s1 = (rf'when $n=1$: $\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={ex}{signed(a)}x{ex}=\left({a}x+1\right){ex}$, and the formula gives ${at}^0\left({a}x+1\right){ex}$, so the statement is true for $n=1$')
            s4 = rf'$={at}^{{k-1}}\left({a}{ex}{signed(a)}\left({a}x+k\right){ex}\right)$'
            s5, s6 = rf'$={at}^{{k-1}}\times {at}\left(1+{a}x+k\right){ex}$', rf'$={at}^{{k}}\left({a}x+(k+1)\right){ex}$'
            ak = rf'{at}^{{k-1}}\left({a}x+k\right){ex}'
        else:
            a, b = r.int(2, 5), r.int(1, 7)
            need(sp.gcd(a, b) == 1)
            y, yn = 1/(a*x+b), (-1)**n*sp.factorial(n)*sp.Integer(a)**n/(a*x+b)**(n+1)
            L = rf'\left({a}x+{b}\right)'
            yt, ynt = rf'\frac{{1}}{{{a}x+{b}}}', rf'\frac{{(-1)^n\,{a}^n\,n!}}{{{L}^{{n+1}}}}'
            s1 = rf'when $n=1$: $\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}=-{a}{L}^{{-2}}$, and the formula gives $\frac{{(-1)^1\,{a}^1\,1!}}{{{L}^2}}$, so the statement is true for $n=1$'
            s4 = rf'$=(-1)^k\,{a}^k\,k!\times\left(-(k+1)\right)\times {a}{L}^{{-(k+2)}}$'
            s5, s6 = rf'$=(-1)^{{k+1}}\,{a}^{{k+1}}\,(k+1)\,k!\,{L}^{{-(k+2)}}$', rf'$=\frac{{(-1)^{{k+1}}\,{a}^{{k+1}}\,(k+1)!}}{{{L}^{{k+2}}}}$'
            ak = ynt.replace('n!', 'k!').replace('^n', '^k').replace('n+1', 'k+1')
        q.stem = f'<p>Consider the function $y={q.g("y", y, yt)}$, where $x\\in\\mathbb{{R}}' + ('' if kind == 'xe' else rf',\;x\neq {S(tx(R(-b, a)))}') + '$.</p>'
        P = q.part(rf'<p>Prove by mathematical induction that $\dfrac{{\mathrm{{d}}^n y}}{{\mathrm{{d}}x^n}}={q.g("yn", yn, ynt)}$ for all {Zp}.</p>', 7).proof()
        at1 = lambda K: (sp.diff(yn.subs(n, K), x).subs(x, R(1, 3)), yn.subs(n, K+1).subs(x, R(1, 3)))
        P.step(s1, 'R1', (sp.diff(y, x).subs(x, R(1, 3)), yn.subs(n, 1).subs(x, R(1, 3))))
        P.step(rf'assume true for $n=k$: $\frac{{\mathrm{{d}}^k y}}{{\mathrm{{d}}x^k}}={ak}$', 'M1')
        P.step(rf'consider $n=k+1$: attempt to differentiate $\frac{{\mathrm{{d}}^k y}}{{\mathrm{{d}}x^k}}$ with respect to $x$', 'M1').step(s4, 'A1', at1(3)).step(s5, 'A1').step(s6, 'A1', at1(4))
        P.step(end, 'R1').step(note).note(tip)
    else:
        if r.random() < .5:
            a, b = r.choice([(2, 3), (2, 5), (3, 5), (2, 7), (3, 7), (5, 7), (3, 2), (5, 2), (5, 3), (7, 2), (7, 5), (3, 10), (2, 9), (5, 6), (7, 10)])
            P = q.part(rf'<p>Prove by contradiction that $\log_{{{q.g("a", a)}}}{q.g("b", b)}$ is an irrational number.</p>', 5).proof()
            P.step(rf'assume that $\log_{{{a}}}{b}$ is rational, so $\log_{{{a}}}{b}=\frac{{p}}{{q}}$ where $p,\,q\in\mathbb{{Z}}^+$' + rf' &nbsp; (positive since $\log_{{{a}}}{b}>0$)', 'M1', lambda: math.log(b)/math.log(a) > 0)
            P.step(rf'${a}^{{\frac{{p}}{{q}}}}={b}$', 'A1').step(f'${a}^p={b}^q$', 'A1')
            pr = min(sp.factorint(a))
            P.step(f'${a}^p$ is a multiple of {pr}, but ${b}^q$ is not a multiple of {pr}' if b % pr else '', 'R1', lambda: a % pr == 0 and b % pr != 0)
            P.step(rf'this is a contradiction, so $\log_{{{a}}}{b}$ is irrational', 'R1')
            P.note('Begin with “Assume that … is rational”, say what p and q are, and state clearly which fact is contradicted.')
        else:
            c = r.choice([4*i + j for i in range(1, 30) for j in (2, 3)] + [4*i + j for i in range(500, 508) for j in (2, 3)])
            P = q.part(f'<p>Prove by contradiction that there are no integers $x$ and $y$ such that ${q.g("f", sp.Symbol("x")**2 - 4*sp.Symbol("y"), "x^2-4y")}={q.g("c", c, thousands(str(c)))}$.</p>', 5).proof()
            P.step(f'assume that there exist integers $x$ and $y$ such that $x^2-4y={c}$', 'M1')
            if c % 2 == 0:
                P.step(f'$x^2=4y+{c}=2\\left(2y+{c//2}\\right)$, so $x^2$ is even and therefore $x$ is even', 'R1', (c, 2*(c//2)))
                P.step(f'let $x=2m$, where $m\\in\\mathbb{{Z}}$: $4m^2-4y={c}$', 'A1').step(rf'$m^2-y=\frac{{{c//2}}}{{2}}$', 'A1', (R(c, 4), R(c//2, 2)))
                P.step(f'$m^2-y$ is an integer but $\\frac{{{c//2}}}{{2}}$ is not. This is a contradiction, so no such integers exist', 'R1', lambda: (c//2) % 2 == 1)
            else:
                P.step(f'$x^2=4y+{c}$ is odd, so $x$ is odd', 'R1', lambda: c % 2 == 1)
                P.step(f'let $x=2m+1$, where $m\\in\\mathbb{{Z}}$: $4m^2+4m+1-4y={c}$', 'A1').step(rf'$m^2+m-y=\frac{{{(c-1)//2}}}{{2}}$', 'A1', (R(c-1, 4), R((c-1)//2, 2)))
                P.step(f'$m^2+m-y$ is an integer but $\\frac{{{(c-1)//2}}}{{2}}$ is not. This is a contradiction, so no such integers exist', 'R1', lambda: ((c-1)//2) % 2 == 1)
            P.note('Decide whether x must be odd or even, write it as 2m or 2m + 1, and look for an “integer = non-integer” clash.')
