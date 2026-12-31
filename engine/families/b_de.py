import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, thousands
from ..tex import tx, signed, lin

R = sp.Rational
t, x, y, v, k, Q, P_ = sp.symbols('t x y v k S P')
F_ = lambda u: mp.mpf(str(sp.N(u, 30)))
dec = lambda q: tx(q) if sp.sympify(q).q == 1 else str(float(q))


def euler(f, x0, y0, h, n):
    rows = [(mp.mpf(x0), mp.mpf(y0))]
    for _ in range(n):
        a, b = rows[-1]
        rows.append((a+h, b + h*f(a, b)))
    return rows


@family('calc.differential_equations', 'Differential equations',
        {'mixing_tank': ['AHL5.18', 'AHL5.14'], 'logistic': ['AHL5.18', 'AHL1.11', 'SL5.8', 'SL2.9'], 'homogeneous': ['AHL5.18', 'AHL5.15', 'SL5.7']},
        (2,), 'B', {'mixing_tank': 4, 'logistic': 3, 'homogeneous': 4})
def de(q, r, route):
    if route == 'mixing_tank':
        p, m = r.int(1, 3), r.int(1, 5)
        out, inn = p*m, (p+1)*m
        w = r.choice([10, 20, 25, 30, 40, 50])
        c, V0 = r.int(2, 9), m*w
        S0 = r.choice([0, 0, 1])*r.int(2, 9)*10
        need(V0 >= 40 and out <= 12 and S0 != c*V0 and S0 < .8*c*V0)
        full = V0 + m*r.choice([10, 15, 20, 30, 40])
        sub, vessel, liquid = r.choice([('salt', 'tank', 'salt solution'), ('sugar', 'vat', 'sugar solution'), ('dye', 'container', 'dye solution')])
        L, gm = r'\text{ litres}', r'\text{ g}'
        C = (S0 - c*V0)*sp.Integer(w)**p
        rate = sp.Integer(c*inn) - p*Q/(w+t)
        sol = c*m*(t+w) + C/(t+w)**p
        ratet = rf'{c*inn}-\frac{{{"" if p == 1 else p}S}}{{{w}+t}}'
        start = f'pure water' if S0 == 0 else f'water in which ${q.g("S0", S0)}{gm}$ of {sub} is dissolved'
        q.stem = (f'<p>A {vessel} with a capacity of ${q.g("full", full)}{L}$ initially contains ${q.g("V0", V0)}{L}$ of {start}.</p>'
                  f'<p>A {liquid} containing ${q.g("c", c)}{gm}$ of {sub} per litre flows into the {vessel} at a rate of ${q.g("inn", inn)}{L}$ per minute. '
                  f'The mixture is kept uniform by stirring and flows out at a rate of ${q.g("out", out)}{L}$ per minute.</p>'
                  f'<p>Let $S$ grams be the amount of {sub} in the {vessel} $t$ minutes after the {liquid} starts to flow in. The flow stops when the {vessel} is full.</p>')
        a = q.part(rf'<p>Show that $\dfrac{{\mathrm{{d}}S}}{{\mathrm{{d}}t}}={q.g("rate", rate, ratet)}$.</p>', 4).proof()
        a.step(f'rate in is ${c}\\times {inn}={c*inn}\\;(\\text{{g min}}^{{-1}})$', 'A1', (c*inn, c*inn)).step(f'volume after $t$ minutes is ${V0}+{"" if m == 1 else m}t$', 'A1', (inn-out, m))
        a.step(rf'attempt to use rate out $=\text{{concentration}}\times\text{{outflow}}$: $\frac{{S}}{{{V0}+{"" if m == 1 else m}t}}\times {out}$', 'M1', (out*Q/(V0+m*t), p*Q/(w+t)))
        a.step(rf'$=\frac{{{"" if p == 1 else p}S}}{{{w}+t}}$ and uses $\frac{{\mathrm{{d}}S}}{{\mathrm{{d}}t}}=\text{{rate in}}-\text{{rate out}}$', 'A1').step(rf'$\frac{{\mathrm{{d}}S}}{{\mathrm{{d}}t}}={ratet}$', 'AG')
        a.note('Every mixing question starts the same way: (rate in) − (rate out), with the outflow concentration S ÷ current volume.')
        b = q.part('<p>By solving the differential equation, find an expression for $S$ in terms of $t$.</p>', 8)
        pw = lambda b_, e: b_ if e == 1 else rf'{b_}^{{{e}}}'
        T = rf'\left(t+{w}\right)'
        cm = c*m
        st = ('' if cm == 1 else str(cm)) + T + '-' + rf'\frac{{{thousands(str(-C))}}}{{{pw(T, p) if p > 1 else f"t+{w}"}}}'
        b.ans('expr', sol, 'S=' + st)
        b.step(rf'$\frac{{\mathrm{{d}}S}}{{\mathrm{{d}}t}}+\frac{{{p}}}{{t+{w}}}S={c*inn}$; attempt to find an integrating factor', '(M1)')
        b.step(rf'$\mathrm{{e}}^{{\int\frac{{{p}}}{{t+{w}}}\mathrm{{d}}t}}={pw(T, p)}$', 'A1', (sp.exp(p*sp.log(t+w)), (t+w)**p))
        b.step(rf'$\frac{{\mathrm{{d}}}}{{\mathrm{{d}}t}}\left(S{pw(T, p)}\right)={c*inn}{pw(T, p)}$', 'M1')
        b.step(rf'$S{pw(T, p)}={R(c*inn, p+1)}{pw(T, p+1)}+C$', 'A1A1', (R(c*inn, p+1), cm))
        b.step(f'attempt to use $S={S0}$ when $t=0$', 'M1').step(rf'$C={"-" if C < 0 else ""}{thousands(str(abs(C)))}$', 'A1', (S0*sp.Integer(w)**p - cm*sp.Integer(w)**(p+1), C)).step(f'$S={st}$', 'A1', (sol.subs(t, 0), S0), (sp.diff(sol, t), rate.subs(Q, sol)))
        b.slip(sp.Integer(cm)*(t+w), 'You left out the constant of integration, or set it to zero. Use the initial amount to find it.')
        b.note('Integrating factor steps earn marks one at a time: standard form, factor, product form, integrate, constant. Show each line.')
        tf = R(full - V0, m)
        c_ = q.part(f'<p>Find the amount of {sub} in the {vessel} at the instant when the {vessel} becomes full.</p>', 3).ans('value', sol.subs(t, tf), sf=True)
        c_.step(f'${V0}+{"" if m == 1 else m}t={full}$, so $t={tf}$', '(A1)', (V0 + m*tf, full)).step('attempt to substitute their value of $t$ into their expression', '(M1)').step(f'$S={approx(F_(sol.subs(t, tf)))}\\;(\\text{{g}})$', 'A1')
        c_.slip(c*full, 'That assumes the whole tank has the inflow concentration. The original contents dilute it.')
        n = 3
        h = r.choice([1, 2, R(1, 2)]) if tf >= 6 else R(1, 2)
        rows = euler(lambda a_, b_: F_(c*inn) - p*b_/(w+a_), 0, S0, F_(h), n)
        ev, tv = rows[-1][1], F_(sol.subs(t, n*h))
        pe = abs(ev-tv)/tv*100
        need(pe > .3)
        d = q.part(f"<p>Use Euler's method with a step length of ${q.g('h', dec(h))}$ to find an approximate value of $S$ when $t={q.g('te', dec(n*h))}$.</p>", 3, sub='i').ans('value', ev, sf=True)
        d.step(rf"attempt to use Euler's method: $S_{{n+1}}=S_n+{dec(h)}\left({c*inn}-\frac{{{'' if p == 1 else p}S_n}}{{{w}+t_n}}\right)$", '(M1)')
        d.step('at least two correct values: ' + ', '.join(f'${dots(b_) if b_ != int(b_) else int(b_)}$' for _, b_ in rows[1:3]), '(A1)').step(f'$S\\approx {approx(ev)}$', 'A1')
        d.note("Set up the recurrence once and let the calculator iterate. Write down the intermediate values: they carry marks.", 'Sequences app: define both tₙ₊₁ and Sₙ₊₁, then read the table.')
        e = q.part('<p>Find the difference between this approximation and the exact value of $S$ at this time.</p>', 2, sub='ii').ans('value', abs(ev-tv), sf=True, band=abs(F_(sf3(ev).replace(r'\,', ''))-tv))
        e.step(rf'exact value is ${dots(tv)}$', '(A1)').step(rf'difference is ${approx(abs(ev-tv))}\;(\text{{g}})$', 'A1').note('Use your unrounded values here. Subtracting two rounded numbers that are close together loses most of the accuracy.')

    elif route == 'logistic':
        N, y0 = r.choice([120, 150, 200, 240, 300, 400, 500, 600, 800, 900]), None
        Aa = r.choice([2, 3, 4, 5, 7, 9, 11, 14, 19])
        need(N % (Aa+1) == 0)
        P0 = N//(Aa+1)
        who, unit = r.choice([('deer on an island', 'years'), ('fish in a lake', 'months'), ('wild rabbits in a nature reserve', 'months'), ('seals in a colony', 'years')])
        t1 = r.int(2, 8)
        P1 = round(N/(1 + Aa*float(mp.exp(-r.uniform(.5, 1.4)))))
        need(P0 + 5 < P1 < .8*N)
        kv = mp.log(F_(Aa)*P1/(N-P1))/t1
        pc = r.choice([80, 85, 90, 95])
        q.stem = (f'<p>The number of {who}, $P$, at time $t$ {unit}, where $t\\geq {S("0")}$, is modelled by the differential equation</p><p class="eq">$\\dfrac{{\\mathrm{{d}}P}}{{\\mathrm{{d}}t}}={q.g("rate", k*P_*(1-P_/N), f"kP{chr(92)}left(1-{chr(92)}frac{{P}}{{{N}}}{chr(92)}right)")}$,</p>'
                  f'<p>where $k$ is a positive constant and ${S("0")}<P<{S(N)}$. When $t={S("0")}$ there are ${q.g("P0", P0)}$ {who.split(" ")[0] if who.split(" ")[0] != "wild" else "rabbits"}.</p>')
        a = q.part(rf'<p>Show that $\dfrac{{{S(N)}}}{{P\left({S(N)}-P\right)}}={q.g("pf", 1/P_ + 1/(N-P_), rf"{chr(92)}frac{{1}}{{P}}+{chr(92)}frac{{1}}{{{N}-P}}")}$.</p>', 2).proof()
        a.step('attempt to write the right-hand side as a single fraction, or to use partial fractions', 'M1').step(rf'$\frac{{{N}-P+P}}{{P\left({N}-P\right)}}$ &nbsp; <b>or</b> &nbsp; $A=B=1$ from ${N}=A\left({N}-P\right)+BP$', 'A1', (sp.together(1/P_+1/(N-P_)), N/(P_*(N-P_))))
        a.step(rf'$=\frac{{{N}}}{{P\left({N}-P\right)}}$', 'AG')
        sol = N/(1 + Aa*sp.exp(-k*t))
        solt = rf'\frac{{{N}}}{{1+{Aa}\mathrm{{e}}^{{-kt}}}}'
        b = q.part(f'<p>Hence, by solving the differential equation, show that $P={q.g("sol", sol, solt)}$.</p>', 7).proof()
        b.step(rf'attempt to separate the variables: $\int\frac{{{N}}}{{P\left({N}-P\right)}}\,\mathrm{{d}}P=\int k\,\mathrm{{d}}t$', 'M1')
        b.step(rf'$\ln P-\ln\left({N}-P\right)=kt+C$', 'A1A1', (sp.diff(sp.log(P_)-sp.log(N-P_), P_), N/(P_*(N-P_)))).step(f'attempt to use $P={P0}$ when $t=0$', 'M1')
        b.step(rf'$C=\ln\frac{{{P0}}}{{{N-P0}}}=-\ln {Aa}$', 'A1', (R(P0, N-P0), R(1, Aa))).step(rf'$\frac{{P}}{{{N}-P}}=\frac{{\mathrm{{e}}^{{kt}}}}{{{Aa}}}$', 'A1', (sol/(N-sol), sp.exp(k*t)/Aa))
        b.step(rf'${Aa}P={N}\mathrm{{e}}^{{kt}}-P\mathrm{{e}}^{{kt}}$, so $P=\frac{{{N}\mathrm{{e}}^{{kt}}}}{{{Aa}+\mathrm{{e}}^{{kt}}}}$', 'A1', (N*sp.exp(k*t)/(Aa+sp.exp(k*t)), sol)).step(f'$P={solt}$', 'AG')
        b.note('In a “show that” the given answer is worth nothing. The marks are for separation, both logs, the constant, and rearranging with every line visible.')
        c = q.part(f'<p>When $t={q.g("t1", t1)}$ there are ${q.g("P1", P1)}$ {who.split(" ")[0] if who.split(" ")[0] != "wild" else "rabbits"}. Find the value of $k$.</p>', 2).ans('value', kv, sf=True)
        c.step(rf'${P1}=\frac{{{N}}}{{1+{Aa}\mathrm{{e}}^{{-{t1}k}}}}$', '(M1)', (N/(1+Aa*mp.exp(-t1*kv)), P1)).step(f'$k={approx(kv)}$', 'A1').note('', 'Equations → solver, or Grapher: intersect the curve with the constant.')
        tm = mp.log(Aa)/kv
        d = q.part(f'<p>Find the value of $t$ when the population is increasing most rapidly.</p>', 3).ans('value', tm, sf=True, band=mp.log(Aa)/F_(sf3(kv)))
        d.step(rf'recognises that $\frac{{\mathrm{{d}}P}}{{\mathrm{{d}}t}}$ is greatest when $P=\frac{{{N}}}{{2}}$ &nbsp; <b>or</b> &nbsp; uses the graph of $\frac{{\mathrm{{d}}P}}{{\mathrm{{d}}t}}$', '(M1)').step(rf'${Aa}\mathrm{{e}}^{{-kt}}=1$', '(A1)', (Aa*mp.exp(-kv*tm), 1)).step(f'$t={approx(tm)}$', 'A1')
        d.note('kP(1 − P/N) is a quadratic in P with zeros at 0 and N, so growth peaks exactly half way, at P = N/2.')
        g = mp.log(Aa*F_(pc)/(100-pc))/kv
        e = q.part(f'<p>As $t$ increases, the population approaches a limiting value.</p><p>Find the time taken for the population to reach ${q.g("pc", pc)}\\%$ of this limiting value.</p>', 3).ans('value', g, sf=True, band=mp.log(Aa*F_(pc)/(100-pc))/F_(sf3(kv)))
        e.step(f'recognises that the limiting value is {N}', '(A1)').step(rf'attempt to solve $\frac{{{N}}}{{1+{Aa}\mathrm{{e}}^{{-kt}}}}={dec(R(pc*N, 100))}$', '(M1)', (N/(1+Aa*mp.exp(-kv*g)), F_(R(pc*N, 100)))).step(f'$t={approx(g)}$ ({unit})', 'A1')
        e.slip(-mp.log(1-F_(pc)/100)/kv, 'You used simple exponential growth towards a limit. Substitute into the logistic formula instead.')

    else:
        kind = r.choice(['tan', 'sqrt', 'log'])
        a = r.int(1, 4)
        h, n = r.choice([(R(1, 10), 3), (R(1, 10), 4), (R(1, 5), 3), (R(1, 20), 4)])
        xe = 1 + n*h
        if kind == 'tan':
            y0, C, Ct = r.choice([(0, 0, ''), (a, sp.pi/4, r'+\frac{\pi}{4}')])
            f = (y**2 + x*y + a*a*x**2)/x**2
            ft = rf'\frac{{y^2+xy+{"" if a == 1 else a*a}x^2}}{{x^2}}'
            rhs, rhst = v**2 + a*a, f'v^2+{a*a}'
            sol = a*x*sp.tan(a*sp.log(x) + C)
            solt = rf'{"" if a == 1 else a}x\tan\left({"" if a == 1 else a}\ln x{Ct}\right)'
            need(a*float(sp.log(xe)) + float(C) < 1.25)
            sep, integ = rf'\int\frac{{1}}{{v^2+{a*a}}}\,\mathrm{{d}}v=\int\frac{{1}}{{x}}\,\mathrm{{d}}x', rf'{"" if a == 1 else rf"{chr(92)}frac{{1}}{{{a}}}"}\arctan {"v" if a == 1 else rf"{chr(92)}frac{{v}}{{{a}}}"}=\ln x+C'
            Cval, Cv = (rf'C=0', 0) if y0 == 0 else (rf'C={tx(sp.pi/(4*a))}', sp.pi/(4*a))
            back = rf'\frac{{y}}{{x}}={"" if a == 1 else a}\tan\left({"" if a == 1 else a}\ln x{Ct}\right)'
            Gv = sp.atan(v/a)/a
        elif kind == 'sqrt':
            y0 = r.int(1, 4)
            f = y/x + a*x/y
            ft = rf'\frac{{y}}{{x}}+\frac{{{"" if a == 1 else a}x}}{{y}}'
            rhs, rhst = a/v, rf'\frac{{{a}}}{{v}}'
            sol = x*sp.sqrt(2*a*sp.log(x) + y0**2)
            solt = rf'x\sqrt{{{2*a}\ln x+{y0**2}}}'
            sep, integ = rf'\int v\,\mathrm{{d}}v=\int\frac{{{a}}}{{x}}\,\mathrm{{d}}x', rf'\frac{{v^2}}{{2}}={"" if a == 1 else a}\ln x+C'
            Cval, Cv = rf'C={tx(R(y0**2, 2))}', R(y0**2, 2)
            back = rf'\frac{{y^2}}{{x^2}}={2*a}\ln x+{y0**2}'
            Gv = v**2/(2*a)
        else:
            y0 = 0
            f = y/x + a*sp.exp(-y/x)
            ft = rf'\frac{{y}}{{x}}+{"" if a == 1 else a}\mathrm{{e}}^{{-\frac{{y}}{{x}}}}'
            rhs, rhst = a*sp.exp(-v), rf'{"" if a == 1 else a}\mathrm{{e}}^{{-v}}'
            sol = x*sp.log(a*sp.log(x) + 1)
            solt = rf'x\ln\left({"" if a == 1 else a}\ln x+1\right)'
            sep, integ = rf'\int\mathrm{{e}}^v\,\mathrm{{d}}v=\int\frac{{{a}}}{{x}}\,\mathrm{{d}}x', rf'\mathrm{{e}}^v={"" if a == 1 else a}\ln x+C'
            Cval, Cv = 'C=1', 1
            back = rf'\mathrm{{e}}^{{\frac{{y}}{{x}}}}={"" if a == 1 else a}\ln x+1'
            Gv = sp.exp(v)/a
        ff = sp.lambdify((x, y), f, 'mpmath')
        rows = euler(ff, 1, y0, F_(h), n)
        ev, tv = rows[-1][1], F_(sol.subs(x, xe))
        pe = abs(ev-tv)/tv*100
        s2 = sp.lambdify(x, sp.diff(sol, x, 2), 'mpmath')
        sg = [s2(1 + (F_(xe)-1)*i/20) for i in range(21)]
        need(all(s > .02 for s in sg) or all(s < -.02 for s in sg))
        up = sg[0] > 0
        need(pe > .4 and (ev < tv) == up)
        q.stem = rf'<p>Consider the differential equation $\dfrac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}={q.g("f", f, ft)}$, for $x\geq {S("1")}$, where $y={q.g("y0", y0)}$ when $x={S("1")}$.</p>'
        A = q.part(f"<p>Use Euler's method with a step length of ${q.g('h', dec(h))}$ to find an approximate value of $y$ when $x={q.g('xe', dec(xe))}$.</p>", 4).ans('value', ev, sf=True)
        A.step(rf"attempt to use Euler's method: $y_{{n+1}}=y_n+{dec(h)}\,f(x_n,\,y_n)$", '(M1)')
        for i in (1, 2):
            b_ = rows[i][1]
            A.step(rf'$y_{i}={dots(b_) if abs(b_*1000 - mp.nint(b_*1000)) > 1e-9 else mp.nstr(b_, 5)}$', '(A1)')
        A.step(rf'$y\approx {approx(ev)}$', 'A1').note("Write the recurrence and the first two values. Then the method marks are safe even if a key-press slips.", 'Sequences app: xₙ₊₁ = xₙ + h and yₙ₊₁ = yₙ + h·f(xₙ, yₙ).')
        B = q.part(rf'<p>Use the substitution $y=vx$, where $v$ is a function of $x$, to show that $x\dfrac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}={q.g("rhs", rhs, rhst)}$.</p>', 3).proof()
        B.step(r'$\frac{\mathrm{d}y}{\mathrm{d}x}=v+x\frac{\mathrm{d}v}{\mathrm{d}x}$', 'A1').step('attempt to substitute $y=vx$ into the right-hand side of the differential equation', 'M1')
        B.step(rf'$v+x\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}={"v^2+v+" + str(a*a) if kind == "tan" else "v+" + rhst}$', 'A1', (f.subs(y, v*x), v + rhs)).step(rf'$x\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}x}}={rhst}$', 'AG')
        C_ = q.part('<p>Hence solve the differential equation, giving your answer in the form $y=g(x)$.</p>', 6).ans('expr', sol, 'y=' + solt)
        C_.step(f'attempt to separate the variables: ${sep}$', 'M1').step(f'${integ}$', 'A1A1', (sp.diff(Gv, v), 1/rhs)).step(f'attempt to use $y={y0}$ when $x=1$, so $v={y0}$', 'M1').step(f'${Cval}$', 'A1')
        C_.step(f'${back}$, so $y={solt}$', 'A1', (sol.subs(x, 1), y0), (sp.diff(sol, x), f.subs(y, sol)))
        C_.note('Find the constant while the equation is still in v and x. It is easier than after rearranging.')
        D = q.part(f'<p>Find the difference between the approximation found in part (a) and the exact value of $y$ when $x={S(dec(xe))}$.</p>', 2).ans('value', abs(ev-tv), sf=True, band=abs(F_(sf3(ev))-tv))
        D.step(rf'exact value is ${dots(tv)}$', '(A1)').step(f'difference is ${approx(abs(ev-tv))}$', 'A1').note('Use your unrounded values here. Subtracting two rounded numbers that are close together loses most of the accuracy.')
        E_ = q.part('<p>By considering the concavity of the graph of $y=g(x)$, explain why the approximation found in part (a) is ' + ('less' if up else 'greater') + ' than the exact value.</p>', 2).proof()
        E_.step(f'the gradient of the solution curve is {"increasing" if up else "decreasing"} on the interval (the curve is concave {"up" if up else "down"})', 'R1', lambda: up == (ev < tv))
        E_.step(f"each step of Euler's method follows a tangent, which lies {'below' if up else 'above'} the curve", 'R1').note('Euler follows tangents. Concave up: tangents lie below, so it underestimates. Concave down: the opposite.')
