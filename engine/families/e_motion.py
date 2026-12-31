import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin

R = sp.Rational
t, v = sp.symbols('t v')
LT, GT = '&lt;', '&gt;'
F_ = lambda u: mp.mpf(str(sp.N(u, 30))) if isinstance(u, sp.Basic) else mp.mpf(u)
dec = lambda q: tx(q) if sp.sympify(q).q == 1 else str(float(q))
co = lambda c: '' if c == 1 else dec(c)
ms, ms2 = r'\;(\text{m s}^{-1})', r'\;(\text{m s}^{-2})'


@family('calc.motion_study', 'Motion in a straight line',
        {'terminal_velocity': ['AHL5.18', 'SL5.9', 'SL2.10', 'AHL5.13'], 'braking': ['AHL5.18', 'SL5.9', 'AHL5.15', 'SL2.10'], 'oscillation': ['SL5.9', 'SL5.8', 'SL5.11', 'SL2.10']},
        (2,), 'B', {'terminal_velocity': 4, 'braking': 5, 'oscillation': 3}, points='OPQ')
def motion_study(q, r, route):
    if route == 'terminal_velocity':
        B = r.choice([R(2, 5), R(1, 2), R(4, 5), R(1, 4), R(1, 5), R(5, 4)])
        c = r.int(3, 30)
        A = B*c
        need(A*10 == int(A*10) and 1 <= A <= 10)
        v0 = r.choice([0, 0, r.int(1, max(1, c//3))])
        T = r.int(2, 6)
        A_, B_, c_ = F_(A), F_(B), F_(c)
        K = c - v0
        vel = lambda u: c_ - K*mp.exp(-B_*u)
        dist = lambda u: c_*u - K/B_*(1 - mp.exp(-B_*u))
        body, medium, bottom = r.choice([('A streamlined probe', 'a deep lake', 'lake'), ('A heavy anchor', 'the sea', 'sea'), ('A diving probe', 'the sea', 'sea')])
        nm = body.split(' ')[-1]
        H = int(dist(mp.mpf(r.int(5, 11)))) + 1
        verb = 'is released from rest' if v0 == 0 else f'enters with a downward velocity of ${q.g("v0", v0)}$ m s<sup>−</sup>'
        q.stem = (f'<p>{body} falls vertically through {medium}. ' + (f'It is released from rest at the surface.' if v0 == 0 else f'It passes through the surface with velocity ${q.g("v0", v0)}\\text{{ m s}}^{{-{S("1")}}}$ downwards.')
                  + f' Its velocity, $v\\text{{ m s}}^{{-{S("1")}}}$ downwards, $t$ seconds later satisfies the differential equation</p><p class="eq">$\\dfrac{{\\mathrm{{d}}v}}{{\\mathrm{{d}}t}}={q.g("rate", A - B*v, f"{dec(A)}-{dec(B)}v")}$.</p>')
        sol = c - K*sp.exp(-B*t)
        Kc = '' if K == 1 else str(K)
        st = (rf'{c}\left(1-\mathrm{{e}}^{{-{co(B)}t}}\right)' if v0 == 0 else rf'{c}-{Kc}\mathrm{{e}}^{{-{co(B)}t}}')
        a = q.part(f'<p>By solving the differential equation, show that $v={q.g("sol", sol, st)}$.</p>', 6).proof()
        a.step(rf'attempt to separate the variables: $\int\frac{{1}}{{{dec(A)}-{dec(B)}v}}\,\mathrm{{d}}v=\int\mathrm{{d}}t$', 'M1').step(rf'$-\frac{{1}}{{{dec(B)}}}\ln\left|{dec(A)}-{dec(B)}v\right|=t+C$', 'A1A1', (sp.diff(-sp.log(A - B*v)/B, v), 1/(A - B*v)))
        a.step(f'attempt to use $v={v0}$ when $t=0$', 'M1').step(rf'$C=-\frac{{1}}{{{dec(B)}}}\ln {dec(A - B*v0)}$', 'A1').step(rf'${dec(A)}-{dec(B)}v={dec(A - B*v0)}\mathrm{{e}}^{{-{co(B)}t}}$', 'A1', (A - B*sol, (A - B*v0)*sp.exp(-B*t))).step(f'$v={st}$', 'AG')
        a.note('The marks are for separating, for the logarithm with its factor, for the constant, and for removing the logarithm. Show each line.')
        b = q.part(f'<p>Write down the value that $v$ approaches as $t$ increases.</p>', 1).ans('value', sp.Integer(c)).step(f'${c}{ms}$', 'A1', (A - B*c, 0)).note('The exponential tends to 0. You can also set dv/dt = 0.')
        pc = r.choice([80, 90, 95, 98, 99])
        w = c_*pc/100
        tt = mp.log(K/(c_ - w))/B_
        need(dist(tt) < .9*H)
        d = q.part(f'<p>Find the time taken for the {nm} to reach ${q.g("pc", pc)}\\%$ of this limiting velocity.</p>', 3).ans('value', tt, sf=True)
        d.step(f'${st}={dec(R(c*pc, 100))}$', 'M1A1', (vel(tt), w)).step(f'$t={approx(tt)}\\;(\\text{{s}})$', 'A1').note('Turn the percentage into a velocity first, then solve for t.', 'Equations → solver, or Grapher: intersect v(t) with a horizontal line.')
        s1 = dist(mp.mpf(T))
        e = q.part(f'<p>Find the distance travelled by the {nm} in the first ${q.g("T", T)}$ seconds.</p>', 3).ans('value', s1, sf=True)
        e.step(rf'attempt to integrate $v$', 'M1').step(rf'$\int_0^{{{T}}}\left({st}\right)\mathrm{{d}}t$', 'A1').step(f'$={approx(s1)}\\;(\\text{{m}})$', 'A1').slip(vel(mp.mpf(T))*T, 'The velocity is not constant, so distance is not velocity × time. Integrate.').note('Distance is the integral of velocity when the direction does not change. Write the integral down: it carries marks.', 'Calculation → Toolbox → integral.')
        tb = root(lambda u: dist(u) - H, mp.mpf('.01'), mp.mpf(60))
        f = q.part(f'<p>The {bottom} is ${q.g("H", H)}$ m deep at this point. Find the time taken for the {nm} to reach the bottom.</p>', 3).ans('value', tb, sf=True)
        disp = rf'{c}t-{dec(R(K)/B) if (R(K)/B).q in (1, 2, 4, 5, 8) else tx(R(K)/B)}\left(1-\mathrm{{e}}^{{-{co(B)}t}}\right)'
        f.step(rf'displacement after $t$ seconds is ${disp}$', '(A1)', (sp.diff(c*t - R(K)/B*(1 - sp.exp(-B*t)), t), sol)).step(f'attempt to solve ${disp}={H}$', 'M1', (dist(tb), H)).step(f'$t={approx(tb)}\\;(\\text{{s}})$', 'A1')
        f.slip(H/c_, 'You used the limiting velocity for the whole fall. It takes time to reach it.').note('Find the displacement as a function of t, put it equal to the depth, and solve.', 'Grapher: intersect the displacement curve with the horizontal line at the depth.')
        ac = A_ - B_*vel(tb)
        need(ac > mp.mpf('.0005'))
        g = q.part(f'<p>Find the acceleration of the {nm} at the instant when it reaches the bottom.</p>', 2).ans('value', ac, sf=True, band=A_ - B_*vel(mp.mpf(sf3(tb)))).step(rf'attempt to substitute into $\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}t}}$: ${dec(K*B)}\mathrm{{e}}^{{-{dec(B)}\times {dots(tb)}}}$', 'M1').step(f'$={approx(ac)}{ms2}$', 'A1').note('Differentiate v, or put v into the differential equation. Use the unrounded time.')
    elif route == 'braking':
        p, qq, u = R(r.int(10, 60), 10), R(r.choice([2, 4, 5, 8, 10, 12, 15, 20]), 1000), r.int(18, 45)
        p_, q_ = F_(p), F_(qq)
        need(mp.mpf('.15') < q_*u*u/p_ < 6)
        s = lambda w: mp.log((p_ + q_*u*u)/(p_ + q_*w*w))/(2*q_)
        D = s(0)
        Tm = mp.atan(u*mp.sqrt(q_/p_))/mp.sqrt(p_*q_)
        car = r.choice(['racing car', 'sports car', 'motorcycle', 'delivery van'])
        need(car != 'delivery van' or u <= 35)
        rt = f'{dec(p)}+{dec(qq)}v^2'
        q.stem = (f'<p>A {car} is moving along a straight horizontal track at ${q.g("u", u)}\\text{{ m s}}^{{-{S("1")}}}$ when the brakes are applied. While the {car} is slowing down, its velocity $v\\text{{ m s}}^{{-{S("1")}}}$ and its displacement $s$ m from the point where the brakes were applied satisfy</p>'
                  f'<p class="eq">$v\\dfrac{{\\mathrm{{d}}v}}{{\\mathrm{{d}}s}}=-\\left({q.g("res", p + qq*v**2, rt)}\\right)$.</p>')
        top = p + qq*u*u
        st = rf'{dec(1/(2*qq)) if (1/(2*qq)).q in (1, 2, 4, 5, 8) else tx(1/(2*qq))}\ln\left(\frac{{{dec(top)}}}{{{rt}}}\right)'
        a = q.part(f'<p>Show that $s={q.g("s", sp.log(top/(p + qq*v**2))/(2*qq), st)}$.</p>', 6).proof()
        half = dec(1/(2*qq)) if (1/(2*qq)).q in (1, 2, 4, 5, 8) else tx(1/(2*qq))
        a.step(rf'attempt to separate the variables: $\int\frac{{v}}{{{rt}}}\,\mathrm{{d}}v=-\int\mathrm{{d}}s$', 'M1').step(rf'${half}\ln\left({rt}\right)=-s+C$', 'A1A1', (sp.diff(sp.log(p + qq*v**2)/(2*qq), v), v/(p + qq*v**2))).step(f'attempt to use $v={u}$ when $s=0$', 'M1').step(rf'$C={half}\ln {dec(top)}$', 'A1', (p + qq*u*u, top)).step(rf'$s={half}\ln {dec(top)}-{half}\ln\left({rt}\right)$', 'A1').step(f'$s={st}$', 'AG')
        a.note('The top of the fraction is a multiple of the derivative of the bottom, so the integral is a logarithm. Then use the starting speed to find the constant.')
        b = q.part(f'<p>Find the distance travelled by the {car} from the point where the brakes are applied until it stops.</p>', 2).ans('value', D, sf=True).step(f'attempt to use $v=0$', '(M1)').step(f'$s={approx(D)}\\;(\\text{{m}})$', 'A1').note('“Stops” means v = 0.')
        c = q.part(rf'<p>Use $\dfrac{{\mathrm{{d}}v}}{{\mathrm{{d}}t}}=-\left({q.g("res", p + qq*v**2, rt)}\right)$ to find the time taken for the {car} to stop.</p>', 4).ans('value', Tm, sf=True)
        c.step(rf'attempt to separate the variables: $\int\mathrm{{d}}t=-\int\frac{{1}}{{{rt}}}\,\mathrm{{d}}v$', 'M1').step(rf'time $=\int_0^{{{u}}}\frac{{1}}{{{rt}}}\,\mathrm{{d}}v$', 'A1A1', (mp.quad(lambda w: 1/(p_ + q_*w*w), [0, u]), Tm)).step(f'$={approx(Tm)}\\;(\\text{{s}})$', 'A1')
        c.slip(D/u, 'The speed is not constant, so time is not distance ÷ initial speed.').slip(2*D/u, 'That would be right for a constant deceleration. Here the deceleration changes.').note('Turn the equation over to get dt/dv, then integrate between the two speeds. The calculator can evaluate the definite integral.', 'Calculation → Toolbox → integral.')
        w = mp.sqrt(((p_ + q_*u*u)*mp.exp(-q_*D) - p_)/q_)
        d = q.part(f'<p>Find the speed of the {car} when it has travelled half of its stopping distance.</p>', 3).ans('value', w, sf=True)
        d.step(rf'${st}={dots(D/2)}$', 'M1A1', (s(w), D/2)).step(f'$v={approx(w)}{ms}$', 'A1').slip(mp.mpf(u)/2, 'Half the distance is not half the speed. Use the formula for s.').note('Put half of your unrounded distance into the formula and solve for v.', 'Equations → solver, with the unrounded distance stored.')
        k = mp.mpf(u)**2/(2*D)
        e = q.part(f'<p>A second vehicle, moving with the same initial velocity, brakes with constant deceleration and stops in the same distance. Find its deceleration, and determine which of the two vehicles takes less time to stop.</p>', 4).ans('value', k, sf=True)
        T2 = 2*D/u
        e.step(rf'attempt to use $v^2=u^2+2as$, or the area under a velocity–time graph', 'M1').step(f'deceleration $={approx(k)}{ms2}$', 'A1', (2*k*D, u*u)).step(rf'time for the second vehicle is $\frac{{{u}}}{{{dots(k)}}}={approx(T2)}\;(\text{{s}})$', 'A1', (mp.mpf(u)/k, T2)).step(f'${sf3(Tm)}{LT if Tm < T2 else GT}{sf3(T2)}$, so the {"first" if Tm < T2 else "second"} vehicle takes less time', 'R1', lambda: abs(Tm - T2) > .02*T2)
        need(abs(Tm - T2) > .02*T2 and sf3(Tm) != sf3(T2))
        e.note('Constant deceleration means the average speed is half the initial speed. That gives the time, and then the deceleration.')
    else:
        a, c, b = r.int(3, 15), R(r.int(1, 5), 10), R(r.choice([5, 8, 10, 12, 15, 20]), 10)
        a_, b_, c_ = mp.mpf(a), F_(b), F_(c)
        need(c < b)
        z = [mp.pi*(2*i+1)/(2*b_) for i in range(4)]
        T = int(mp.floor(z[1] + (z[2] - z[1])*mp.mpf(r.choice(['.45', '.7']))))
        need(z[1] + mp.mpf('.3') < T < z[2] - mp.mpf('.2'))
        vf = lambda u: a_*mp.exp(-c_*u)*mp.cos(b_*u)
        dd = b_*b_ + c_*c_
        sf_ = lambda u: a_*(mp.exp(-c_*u)*(b_*mp.sin(b_*u) - c_*mp.cos(b_*u)) + c_)/dd
        ve = a*sp.exp(-c*t)*sp.cos(b*t)
        vt = rf'{a}\mathrm{{e}}^{{-{dec(c)}t}}\cos\left({dec(b)}t\right)' if b != 1 else rf'{a}\mathrm{{e}}^{{-{dec(c)}t}}\cos t'
        vx = rf'{a}\mathrm{{e}}^{{-{dec(c)}x}}\cos' + (' x' if b == 1 else rf'\left({dec(b)}x\right)')
        q.stem = f'<p>A particle $P$ moves in a straight line. Its velocity, $v\\text{{ m s}}^{{-{S("1")}}}$, at time $t$ seconds is given by $v={q.g("v", ve, vt)}$, for ${S("0")}\\leq t\\leq {q.g("T", T)}$. When $t={S("0")}$, $P$ is at the point $O$.</p>'
        A = q.part('<p>Find the two values of $t$ at which $P$ is instantaneously at rest.</p>', 3).ans('set', [z[0], z[1]], f't={sf3(z[0])},\\;t={sf3(z[1])}', sf=True)
        A.step(rf'$\cos{"t" if b == 1 else chr(92) + "left(" + dec(b) + "t" + chr(92) + "right)"}=0$ &nbsp; <b>or</b> &nbsp; uses the graph of $v$'.replace(r'\cost', r'\cos t'), '(M1)').step(f'$t={sf3(z[0])},\\;t={sf3(z[1])}$', 'A1A1', (mp.cos(b_*z[0]), 0), (mp.cos(b_*z[1]), 0)).note('At rest means v = 0. Check that both values are inside the time interval, and use radians.', 'Grapher: Calculate → Zeros, in radian mode.')
        t0 = R(r.int(2, max(3, int(z[0]*10) - 1)), 10)
        ac = mp.diff(vf, F_(t0))
        need(abs(ac) > .05)
        B = q.part(f'<p>Find the acceleration of $P$ when $t={q.g("t0", dec(t0))}$.</p>', 2).ans('value', ac, sf=True).step(rf"attempt to find $v'({dec(t0)})$", '(M1)').step(f'${approx(ac)}{ms2}$', 'A1').slip(vf(F_(t0)), 'That is the velocity. Acceleration is its derivative.').note('Acceleration is the derivative of velocity. The calculator can find it at one value of t.', 'Calculation → Toolbox → derivative at a point.')
        lows = root(lambda u: mp.diff(vf, u), z[0] + mp.mpf('1e-6'), z[1])
        mx = -vf(lows)
        C = q.part('<p>Find the greatest speed of $P$ while it is moving in the negative direction.</p>', 2).ans('value', mx, sf=True).step(f'attempt to find the minimum point of the graph of $v$, at $t={dots(lows)}$', '(M1)').step(f'greatest speed $={approx(mx)}{ms}$', 'A1').slip(-mx, 'Speed is the magnitude of velocity, so it is positive.').note('Moving in the negative direction means v < 0. The greatest speed is at the lowest point of the graph. Give a positive answer.', 'Grapher: Calculate → Minimum.')
        d1, d2, d3 = sf_(z[0]), sf_(z[1]) - sf_(z[0]), sf_(mp.mpf(T)) - sf_(z[1])
        tot = d1 - d2 + d3
        need(d1 > 0 > d2 and d3 > 0)
        D = q.part(f'<p>Find the total distance travelled by $P$ for ${S("0")}\\leq t\\leq {q.g("T", T)}$.</p>', 3).ans('value', tot, sf=True).step(rf'recognises that the distance is $\int|v|\,\mathrm{{d}}t$', 'M1').step(rf'$\int_0^{{{T}}}\left|{vt}\right|\mathrm{{d}}t$', 'A1').step(f'$={approx(tot)}\\;(\\text{{m}})$', 'A1').slip(d1 + d2 + d3, 'That is the final displacement. P turns round, so integrate |v|.').note('Distance needs the modulus of v. Displacement does not.', 'Calculation → integral of abs(v).')
        fin = d1 + d2 + d3
        E = q.part(f'<p>Find the displacement of $P$ from $O$ when $t={q.g("T", T)}$.</p>', 2).ans('value', fin, sf=True).step(rf'$\int_0^{{{T}}}{vt}\,\mathrm{{d}}t$', '(M1)').step(f'$={approx(fin)}\\;(\\text{{m}})$', 'A1').slip(tot, 'That is the distance. Displacement allows the movements in opposite directions to cancel.').note('Integrate v itself, without the modulus.')
        far = max(d1, abs(d1 + d2), abs(fin))
        need(far == d1)
        G = q.part('<p>Find the greatest distance of $P$ from $O$ during this time, justifying your answer.</p>', 3).ans('value', d1, sf=True).step('recognises that the greatest distance occurs when $P$ is at rest, or at the end of the time interval', 'M1')
        G.step(f'displacements are ${dots(d1)}$, ${dots(d1+d2)}$ and ${dots(fin)}$ at $t={sf3(z[0])}$, $t={sf3(z[1])}$ and $t={T}$', 'R1', lambda: d1 > abs(d1+d2) and d1 > abs(fin)).step(f'greatest distance is ${approx(d1)}\\;(\\text{{m}})$', 'A1').note('Find the displacement at each time when P changes direction and at the end, then compare their sizes.')
        w = R(r.int(2, 12), 10)
        D0 = r.int(int(mp.ceil(d1)) + 1, int(mp.ceil(d1)) + 9)
        h = lambda u: sf_(u) - (D0 - F_(w)*u)
        us = [mp.mpf(T)*i/200 for i in range(1, 201)]
        hs = [h(u) for u in us]
        cr = [i for i in range(199) if hs[i]*hs[i+1] < 0]
        need(len(cr) == 1 and hs[0] < 0)
        m = root(h, us[cr[0]], us[cr[0]+1])
        need(abs(mp.diff(h, m)) > .15)
        K = q.part(f'<p>A second particle, $Q$, moves along the same line. When $t={S("0")}$ its displacement from $O$ is ${q.g("D0", D0)}$ m, and it moves towards $O$ with constant speed ${q.g("w", dec(w))}\\text{{ m s}}^{{-{S("1")}}}$. Find the value of $t$ when $P$ and $Q$ meet.</p>', 4).ans('value', m, sf=True)
        K.step(f'displacement of $Q$ is ${D0}-{co(w)}t$', 'A1').step(rf'displacement of $P$ is $\int_0^t{vx}\,\mathrm{{d}}x$', '(A1)').step('attempt to set the two displacements equal', 'M1', (sf_(m), D0 - F_(w)*m)).step(f'$t={approx(m)}$', 'A1')
        K.note('Write both displacements from the same origin at the same time t. Then solve graphically.', 'Grapher: plot the integral of v from 0 to x, and the straight line, then find the intersection.')
