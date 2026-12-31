import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes

x, n, p_, k = sp.symbols('x n p k')
R, pi = sp.Rational, sp.pi
F_ = lambda v: mp.mpf(str(v))
LT, GT, LE = '&lt;', '&gt;', r'\leq '
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'


def table(*rows):
    return '<table class="data">' + ''.join('<tr><th>' + str(w[0]) + '</th>' + ''.join(f'<td>{c}</td>' for c in w[1:]) + '</tr>' for w in rows) + '</table>'


def d1(v, m=1):
    s = f'{float(v):.{m}f}'
    return s.rstrip('0').rstrip('.') if '.' in s else s


def stats(v, w=None):
    w = w or [1]*len(v)
    N = sum(w)
    m = sum(mp.mpf(a)*b for a, b in zip(v, w))/N
    return m, mp.sqrt(sum(b*(mp.mpf(a)-m)**2 for a, b in zip(v, w))/N)


@family('stat.data', 'Averages, spread and outliers', {'grouped': ['SL4.2', 'SL4.3'], 'outliers': ['SL4.3', 'SL4.1', 'SL4.2'], 'combined': ['SL4.3']}, (2,), 'A', {'grouped': 2, 'outliers': 2, 'combined': 3})
def data(q, r, route):
    if route == 'grouped':
        who, var, u, w0, st, ch = r.choice([('The times taken by a group of students to complete a puzzle', 't', 'minutes', 5, 0, None), ('The masses of a sample of parcels', 'm', 'kg', 4, 0, None),
                                        ('The lengths of phone calls made to a help desk', 't', 'minutes', 3, 0, None), ('The heights of a sample of young trees', 'h', 'cm', 20, 40, None), ('The distances that a group of employees travel to work', 'd', 'km', 6, 0, None)])
        c = 5
        f = [r.int(3, 9), r.int(8, 22), r.int(14, 34), r.int(6, 20), r.int(2, 9)]
        i = f.index(max(f))
        need(sorted(f)[-2] < f[i])
        lo = [st + j*w0 for j in range(c+1)]
        mid = [R(lo[j]+lo[j+1], 2) for j in range(c)]
        m, sd = stats([float(v) for v in mid], f)
        q.stem = f'<p>{who} are shown in the following table.</p>' + table(
            [f'${var}$ ({u})'] + [f'${q.g(f"l{j}", lo[j])}\\leq {var}<{q.g(f"l{j+1}", lo[j+1])}$' for j in range(c)], ['Frequency'] + [f'${q.g(f"f{j}", f[j])}$' for j in range(c)])
        A = q.part('<p>Write down the modal class.</p>', 1).ans('interval', (sp.Integer(lo[i]), sp.Integer(lo[i+1])), rf'{lo[i]}\leq {var}{LT}{lo[i+1]}').step(rf'${lo[i]}\leq {var}{LT}{lo[i+1]}$', 'A1').note('The modal class is the interval with the greatest frequency. Give the interval, not the frequency.')
        B = q.part('<p>Find an estimate for the mean and an estimate for the standard deviation of the data.</p>', 3).ans('tuple', (m, sd), rf'\bar{{{var}}}={sf3(m)},\;\sigma={sf3(sd)}', sf=True, names=(rf'\bar{{{var}}}', r'\sigma'))
        B.step(f'attempt to use the midpoints ${",".join(chr(92)+";"+tx(v) if j else tx(v) for j, v in enumerate(mid))}$', '(M1)').step(rf'$\bar{{{var}}}={sf3(m)},\;\sigma={sf3(sd)}$ &nbsp; $({dots(m)},\;{dots(sd)})$', 'A1A1')
        N = sum(f)
        B.slip((m, sd*mp.sqrt(mp.mpf(N)/(N-1))), 'You gave the sample standard deviation. IB uses σ, the population value.').note('Use the middle of each class with its frequency. Give σ, not s.', 'Statistics: put midpoints in V1 and frequencies in N1, then read Mean and Standard deviation σ in the Stats tab.')
        later = {'t': ('Each time',), 'm': ('Each mass',), 'h': ('Each height',), 'd': ('Each distance',)}[var]
        a, b = r.choice([(R(6, 5), 0), (R(11, 10), 2), (R(9, 10), 3), (2, 5), (R(5, 4), 1), (R(4, 5), 6)])
        pc = (a-1)*100
        q_how = f'{"increased" if pc > 0 else "decreased"} by ${q.g("pc", abs(pc))}\\%$'
        C = q.part(f'<p>{later[0]} is {q_how}' + (f' and then by a further ${q.g("b", b)}$ {u}' if b else '') + f'. Find an estimate for the new mean and the new standard deviation.</p>', 3)
        am, bs = F_(d1(a, 2))*m + b, F_(d1(a, 2))*sd
        C.ans('tuple', (am, bs), rf'\bar{{{var}}}={sf3(am)},\;\sigma={sf3(bs)}', sf=True, names=(rf'\bar{{{var}}}', r'\sigma'))
        C.step(f'multiplies both values by ${d1(a, 2)}$', '(M1)').step(rf'$\bar{{{var}}}={sf3(am)},\;\sigma={sf3(bs)}$ &nbsp; $({dots(am)},\;{dots(bs)})$', 'A1A1')
        if b:
            C.slip((am, bs + b), 'Adding a constant moves every value equally, so the spread does not change.')
        C.note('Multiplying changes both the mean and the standard deviation. Adding a constant changes only the mean.')
    elif route == 'outliers':
        N = r.choice([11, 15])
        what, u = r.choice([('The numbers of goals scored by the players in a handball club', ''), ('The numbers of books read in one year by a group of students', ''), ('The waiting times, in minutes, of a group of patients', ''), ('The ages, in years, of the members of a choir', ''), ('The numbers of messages sent in one day by a group of friends', '')])
        lo = r.int(8, 30)
        v = sorted(lo + r.int(0, 16) for _ in range(N-1))
        i1, i3 = (N+1)//4 - 1, 3*(N+1)//4 - 1
        q1, q3 = v[i1], v[i3]
        iqr = q3 - q1
        need(iqr >= 4)
        big = q3 + int(mp.ceil(1.5*iqr)) + r.int(-3, 6)
        v = v + [big]
        need(big > v[-2])
        q1, q2, q3 = v[i1], v[(N+1)//2 - 1], v[i3]
        fence = R(3, 2)*(q3-q1) + q3
        need(q1 - R(3, 2)*(q3-q1) <= v[0] and big != fence)
        out = big > fence
        sh = v[:]
        r.shuffle(sh)
        q.stem = f'<p>{what} are listed below.</p><p class="eq">$' + r',\;'.join(q.g(f'v{j}', a) for j, a in enumerate(sh)) + '$</p>'
        A = q.part('<p>Find the median.</p>', 1).ans('value', sp.Integer(q2)).step(f'${q2}$', 'A1').slip(sp.Integer(sh[(N+1)//2 - 1]), 'Put the values in order before you take the middle one.').note('Order the values first. With n values the median is in position (n + 1)/2.', 'Statistics → enter the list in V1 → Stats → Median.')
        B = q.part('<p>Find the interquartile range.</p>', 3).ans('value', sp.Integer(q3-q1)).step('attempt to find the quartiles', '(M1)').step(f'$Q_1={q1}$ and $Q_3={q3}$', '(A1)').step(f'${q3-q1}$', 'A1').slip(sp.Integer(max(v)-min(v)), 'That is the range. The interquartile range is Q3 − Q1.').note('Interquartile range = Q3 − Q1.', 'Statistics → Stats → First quartile, Third quartile.')
        C = q.part(f'<p>Determine whether the value ${q.g("big", big)}$ is an outlier. Justify your answer.</p>', 3).proof()
        C.step(rf'attempt to use $Q_3+1.5\times\text{{IQR}}$', 'M1').step(rf'${q3}+1.5\times {q3-q1}={d1(fence)}$', 'A1').step(f'${big}{GT if out else LT}{d1(fence)}$, so ${big}$ is {"" if out else "not "}an outlier', 'R1', out == (big > fence)).note('Show the boundary value, compare, then state the conclusion. The mark is for the comparison.')
        q.out = out
    else:
        n1, n2 = r.int(8, 24), r.int(8, 24)
        whole = lambda n, lo, hi: (lambda st: R(r.int(-(-lo//st), hi//st)*st, 10))(10//math.gcd(n, 10))
        m1, m2 = whole(n1, 520, 780), whole(n2, 520, 780)
        need(n1 != n2 and abs(m1-m2) > 3)
        M = (n1*m1 + n2*m2)/(n1+n2)
        mv = F_(str(sp.N(M, 25)))
        q.stem = f'<p>Two classes take the same test. The ${q.g("n1", n1)}$ students in class A have a mean score of ${q.g("m1", d1(m1))}$. The ${q.g("n2", n2)}$ students in class B have a mean score of ${q.g("m2", d1(m2))}$.</p>'
        A = q.part('<p>Find the mean score of all the students.</p>', 3).ans('value', mv, sf=True).step('attempt to find the total of the scores', '(M1)').step(rf'$\frac{{{n1}\times {d1(m1)}+{n2}\times {d1(m2)}}}{{{n1+n2}}}$', '(A1)').step(f'$={approx(mv)}$', 'A1').slip((m1+m2)/2, 'You averaged the two means. The classes have different sizes, so use the totals.')
        A.note('A mean always gives a total: total = mean × number. Combine totals, never means.')
        e = r.int(3, 12)
        old = r.int(41, 69)
        new = old + e*r.choice([1, -1])
        mm = m1 + R(new-old, n1)
        m_ = F_(str(sp.N(mm, 25)))
        B = q.part(f'<p>A score of ${q.g("new", new)}$ in class A was recorded by mistake as ${q.g("old", old)}$. Find the correct mean score of class A.</p>', 2).ans('value', m_, sf=True).step(rf'$\frac{{{n1}\times {d1(m1)}-{old}+{new}}}{{{n1}}}$', '(M1)').step(f'$={approx(m_)}$', 'A1').slip(m1 - R(new-old, n1), 'You changed the total in the wrong direction.').note('Take the wrong value out of the total and put the correct one in. The number of students is unchanged.')
        t = d1(whole(n2 + 1, int(10*m2) - 25, int(10*m2) + 25))
        need(F_(t) != m2)
        T = R(t)
        need(abs(T - m2) < 3 and T != m2)
        s0 = T*(n2+1) - n2*m2
        need(s0.is_integer)
        need(0 <= s0 <= 100)
        s_ = F_(str(sp.N(s0, 25)))
        C = q.part(f'<p>A new student joins class B and takes the test. The mean score of class B is now ${q.g("T", t)}$. Find the score of the new student.</p>', 2).ans('value', s0, d1(s0, 2)).step(rf'${n2+1}\times {t}-{n2}\times {d1(m2)}$', '(M1)').step(f'$={d1(s0, 2)}$', 'A1').note('New total minus old total gives the value that was added. The number of students has gone up by one.')


PAIRS = [('the number of hours, $x$, that each of $N$ students spent revising and their score, $y$, in a test', (2, 20), (2.4, 4.1), (28, 40), 'test score', ('for each extra hour of revision', ' marks')),
         ('the age, $x$ years, of $N$ used cars of the same model and their price, $y$ hundred dollars', (1, 12), (-13, -8), (170, 220), 'price', ('for each extra year of age', ' hundred dollars')),
         ('the mean daily temperature, $x$ °C, on $N$ days and the number of ice creams, $y$, sold by a shop', (12, 34), (5, 9), (-40, 0), 'number of ice creams sold', ('for each increase of $1$ °C in temperature', '')),
         ('the height, $x$ cm, and the arm span, $y$ cm, of $N$ athletes', (155, 200), (.85, 1.1), (0, 12), 'arm span', ('for each extra cm of height', ' cm')),
         ('the distance, $x$ km, of $N$ deliveries and the time, $y$ minutes, that each delivery took', (2, 26), (1.8, 3.2), (6, 15), 'delivery time', ('for each extra km of distance', ' minutes'))]


@family('stat.regression', 'Correlation and regression', {'predict': ['SL4.4'], 'x_on_y': ['SL4.10', 'SL4.4'], 'missing_value': ['SL4.4', 'SL4.3']}, (2,), 'A', {'predict': 2, 'x_on_y': 3, 'missing_value': 3})
def regression(q, r, route):
    desc, (x0, x1), sl, ic, yname, unit = r.choice(PAIRS)
    N = r.choice([6, 7, 8])
    xs = r.sample(range(x0, x1+1), N) if x1 - x0 >= N else need(False)
    m0, c0 = r.uniform(*sl), r.uniform(*ic)
    sp_ = abs(m0)*(x1-x0)
    ys = [int(round(m0*v + c0 + r.gauss(0, .09*sp_))) for v in xs]
    need(min(ys) > 0 and len(set(ys)) == N and max(xs) - min(xs) > .6*(x1-x0))
    fx, fy = [mp.mpf(v) for v in xs], [mp.mpf(v) for v in ys]
    mx, my = sum(fx)/N, sum(fy)/N
    sxx, syy, sxy = sum((a-mx)**2 for a in fx), sum((b-my)**2 for b in fy), sum((a-mx)*(b-my) for a, b in zip(fx, fy))
    rr = sxy/mp.sqrt(sxx*syy)
    a, b = sxy/sxx, my - sxy/sxx*mx
    need(.8 < abs(rr) < .985 and abs(b) > .05)
    if 'price' in yname:
        need(a < 0)
    inside = [v for v in range(min(xs)+1, max(xs)) if v not in xs]
    need(inside)
    line = lambda a, b, y='y', x='x': f'{y}={sf3(a)}{x}{"+" if b > 0 else ""}{sf3(b)}'
    gd = 'Regression: x in X1, y in Y1. The Stats tab shows r, a and b.'
    if route != 'missing_value':
        q.stem = f'<p>The following table shows {desc.replace("$N$", chr(36)+q.g("N", N)+chr(36))}.</p>' + table(['$x$'] + [f'${q.g(f"x{j}", v)}$' for j, v in enumerate(xs)], ['$y$'] + [f'${q.g(f"y{j}", v)}$' for j, v in enumerate(ys)])
    if route == 'predict':
        A = q.part('<p>Find the value of the Pearson’s product-moment correlation coefficient, $r$.</p>', 2).ans('value', rr, f'r={sf3(rr)}', sf=True).step(f'$r={approx(rr)}$', 'A2').note('Enter the data carefully and check the number of pairs.', gd)
        A.slip(rr*rr, 'That is r². The question asks for r.')
        B = q.part('<p>The regression line of $y$ on $x$ has equation $y=ax+b$. Find the value of $a$ and the value of $b$.</p>', 2)
        at = f'a={sf3(a)},\\;b={sf3(b)}'
        B.ans('tuple', (a, b), at, sf=True, names=('a', 'b')).step(f'${at}$ &nbsp; $({dots(a)},\\;{dots(b)})$', 'A1A1').slip((b, a), 'You swapped a and b. In y = ax + b, a is the gradient.').note('Write both to three significant figures, but keep the full values for the next part.', gd)
        v = r.choice(inside)
        y = a*v + b
        C = q.part(f'<p>Use the regression line to estimate the value of $y$ when $x={q.g("v", v)}$.</p>', 2).ans('value', y, sf=True, band=F_(sf3(a).replace(r'\,', ''))*v + F_(sf3(b).replace(r'\,', '')))
        C.step(rf'${dots(a)}\times {v}{"+" if b > 0 else ""}{dots(b)}$', '(M1)').step(f'$={approx(y)}$', 'A1').note('Substitute into the unrounded equation. Predicting y from x uses the y on x line.', 'Regression → Graph → Prediction given X.')
        far = max(xs) + r.int(max(3, (x1-x0)//3), max(6, (x1-x0)//2))
        D = q.part(f'<p>State, with a reason, whether it is appropriate to use the regression line to estimate $y$ when $x={q.g("far", far)}$.</p>', 1).proof()
        D.step(f'it is not appropriate, because ${far}$ is outside the range of the data (extrapolation)', 'R1', far > max(xs)).note('Estimates are reliable only inside the range of the data. Use the word “extrapolation”.')
    elif route == 'x_on_y':
        c, d = sxy/syy, mx - sxy/syy*my
        need(abs(d) > .05)
        ins = [v for v in range(min(ys)+1, max(ys)) if v not in ys]
        need(ins)
        v = r.choice(ins)
        X = c*v + d
        wrong = (v-b)/a
        need(abs(wrong - X) > .02*abs(X) and min(xs) < X < max(xs))
        A = q.part('<p>Find the equation of the regression line of $x$ on $y$, giving your answer in the form $x=cy+d$.</p>', 3)
        at = line(c, d, 'x', 'y')
        A.ans('tuple', (c, d), f'c={sf3(c)},\\;d={sf3(d)}', sf=True, names=('c', 'd'))
        A.step('recognises that the variables must be interchanged', '(M1)').step(f'$c={sf3(c)},\\;d={sf3(d)}$ &nbsp; $({dots(c)},\\;{dots(d)})$', 'A1A1').step(f'<i>Accept ${at}$.</i>').slip((1/a, -b/a), 'You rearranged the y on x line. The x on y line is a different line, found by swapping the lists.')
        A.note('The x on y line is a separate line. Swap the two lists; do not rearrange y = ax + b.', 'Regression: put the y values in X1 and the x values in Y1. NumWorks then shows a = c and b = d.')
        B = q.part(f'<p>Use this line to estimate the value of $x$ when $y={q.g("v", v)}$.</p>', 2).ans('value', X, sf=True, band=F_(sf3(c).replace(r'\,', ''))*v + F_(sf3(d).replace(r'\,', '')))
        B.step(rf'${dots(c)}\times {v}{"+" if d > 0 else ""}{dots(d)}$', '(M1)').step(f'$={approx(X)}$', 'A1').slip(wrong, 'You used the line of y on x. To estimate x from y, use the line of x on y.').note('Known y, unknown x: use x on y.')
        C = q.part('<p>Explain why the regression line of $y$ on $x$ should not be used for this estimate.</p>', 1).proof().step('the line of $y$ on $x$ is used to predict $y$ from a given $x$, not $x$ from a given $y$', 'R1').note('Say what each line is for: y on x predicts y; x on y predicts x.')
    else:
        i = r.int(0, N-1)
        at, bt = f'{float(a):.2f}', f'{float(b):.1f}'
        A_, B_ = F_(at), F_(bt)
        est = N*(A_*mx + B_) - (sum(fy) - fy[i])
        need(abs(est - ys[i]) < .45 and abs(float(at)) > .3)
        for e in (-2, -1, 1, 2):
            a2 = a + e*(fx[i]-mx)/sxx
            need(abs(a2 - A_) > .00501 or abs(my + mp.mpf(e)/N - a2*mx - B_) > .0501)
        q.stem = (f'<p>The following table shows {desc.replace("$N$", chr(36)+q.g("N", N)+chr(36))}. One value, $k$, is missing.</p>' + table(['$x$'] + [f'${q.g(f"x{j}", v)}$' for j, v in enumerate(xs)], ['$y$'] + ['$k$' if j == i else f'${q.g(f"y{j}", v)}$' for j, v in enumerate(ys)])
                  + f'<p>The regression line of $y$ on $x$ for the complete data has equation $y={q.g("a", at)}x{"+" if B_ > 0 else "-"}{q.g("b", bt.lstrip("-"))}$, where the coefficients have been rounded.</p>')
        P = q.part('<p>Find the mean of the values of $x$.</p>', 1).ans('value', mx, None if mx != mp.nint(mx) else str(int(mx)), sf=True).step(f'$\\bar{{x}}={approx(mx) if mx != mp.nint(mx) else int(mx)}$', 'A1').note('Add the x values and divide by the number of pairs.')
        rest = int(sum(ys) - ys[i])
        Q = q.part('<p>Given that $k$ is an integer, find the value of $k$.</p>', 4).ans('value', sp.Integer(ys[i]), f'k={ys[i]}')
        Q.step(r'recognises that the line passes through $(\bar{x},\,\bar{y})$', '(M1)').step(f'$\\bar{{y}}={dots(A_*mx+B_)}$', '(A1)').step(rf'$\frac{{{rest}+k}}{{{N}}}=\bar{{y}}$', '(M1)').step(f'$k={ys[i]}$ &nbsp; (from ${dots(est)}$)', 'A1')
        Q.slip(sp.Integer(int(mp.nint(A_*xs[i]+B_))), 'You read the value off the line. The missing point does not have to be on the line; only the mean point is.')
        Q.note('A regression line always passes through the mean point. Find the mean of y from the line, then the missing value from the total.')
        T = q.part('<p>Interpret, in context, the meaning of the gradient of the regression line.</p>', 1).proof().step(f'{unit[0]}, the {yname} {"increases" if float(at) > 0 else "decreases"} by about ${at.lstrip("-")}${unit[1]} on average', 'R1').note('Say “for each extra unit of x, y increases (or decreases) by … on average”, with both quantities named.')


@family('stat.events', 'Probability of combined events', {'venn': ['SL4.6', 'SL4.5', 'SL4.11'], 'independent': ['SL4.11', 'SL4.6'], 'without_replacement': ['SL4.6', 'SL4.5', 'SL4.11'], 'alternate_turns': ['SL4.6', 'SL1.8', 'SL4.11']},
        (1,), 'A', {'venn': 2, 'independent': 3, 'without_replacement': 3, 'alternate_turns': 5})
def events(q, r, route):
    if route == 'venn':
        D = r.choice([10, 12, 15, 20, 24])
        a, b, i = r.int(3, D-3), r.int(3, D-3), r.int(1, D//2)
        need(i < min(a, b) and a + b - i < D and a != b)
        A_, B_, I_, U_ = R(a, D), R(b, D), R(i, D), R(a+b-i, D)
        ind = A_*B_ == I_
        q.stem = f'<p>Events $A$ and $B$ are such that $\\mathrm{{P}}(A)={q.g("A", A_)}$, $\\mathrm{{P}}(B)={q.g("B", B_)}$ and $\\mathrm{{P}}(A\\cup B)={q.g("U", U_)}$.</p>'
        P = q.part(r'<p>Find $\mathrm{P}(A\cap B)$.</p>', 2).ans('value', I_).step(f'${tx(A_)}+{tx(B_)}-{tx(U_)}$', '(M1)').step(f'$={tx(I_)}$', 'A1').slip(A_*B_, 'You multiplied the probabilities. That is only allowed when you know the events are independent.').note('P(A ∪ B) = P(A) + P(B) − P(A ∩ B). Rearrange it.')
        Q = q.part(r"<p>Find $\mathrm{P}(A\mid B')$.</p>", 3).ans('value', (A_-I_)/(1-B_))
        Q.step(r"$\frac{\mathrm{P}(A\cap B')}{\mathrm{P}(B')}$", '(M1)').step(rf"$\mathrm{{P}}(A\cap B')={tx(A_-I_)}$ and $\mathrm{{P}}(B')={tx(1-B_)}$", '(A1)', (A_-I_, U_-B_)).step(f'${tx((A_-I_)/(1-B_))}$', 'A1').slip(I_/B_, 'You found P(A | B). The condition here is that B does not happen.').note('Conditional probability: divide by the probability of the condition. A Venn diagram helps with “not B”.')
        W = q.part('<p>Determine whether $A$ and $B$ are independent.</p>', 2).proof().step(rf'$\mathrm{{P}}(A)\times\mathrm{{P}}(B)={tx(A_*B_)}$', 'M1').step(f'this is {"equal" if ind else "not equal"} to ${tx(I_)}$, so $A$ and $B$ are {"" if ind else "not "}independent', 'R1', ind == (A_*B_ == I_)).note('Compare P(A)P(B) with P(A ∩ B), show both numbers, then conclude.')
    elif route == 'independent':
        kind = r.choice(['shift', 'multiple', 'given'])
        if kind == 'given':
            a, d = R(r.int(1, 7), r.int(4, 12)), None
            b = R(r.int(1, 7), r.int(4, 12))
            need(a < 1 and b < 1 and a != b and a.q <= 10 and b.q <= 10)
            U_ = a + b - a*b
            q.stem = f'<p>Events $A$ and $B$ are independent. $\\mathrm{{P}}(A)={q.g("a", a)}$ and $\\mathrm{{P}}(A\\cup B)={q.g("U", U_)}$.</p>'
            P = q.part(r'<p>Find $\mathrm{P}(B)$.</p>', 3).ans('value', b).step(r'$\mathrm{P}(A\cap B)=\mathrm{P}(A)\,\mathrm{P}(B)$ used in the union formula', 'M1').step(rf'${tx(a)}+b-{tx(a)}b={tx(U_)}$', 'A1', (a+b-a*b, U_)).step(f'$b={tx(b)}$', 'A1' if True else '').step('<i>Here $b$ stands for $\\mathrm{P}(B)$.</i>')
            P.slip(U_-a, 'You treated the events as if they could not happen together. Independent events can overlap.')
        else:
            a = R(r.int(1, 6), r.choice([5, 6, 7, 8, 9, 10]))
            if kind == 'shift':
                h = R(r.int(1, 5), r.choice([5, 10, 6, 8]))
                b, tb, given = a + h, f'p+{tx(h)}', h
            else:
                h = r.choice([2, 3])
                b, tb, given = h*a, f'{h}p', sp.Integer(h)
            need(b < 1)
            U_ = sp.nsimplify(a + b - a*b)
            tbp = f'p+{q.g("h", given)}' if kind == 'shift' else f'{q.g("h", given)}p'
            q.stem = f'<p>Events $A$ and $B$ are independent, with $\\mathrm{{P}}(A)=p$, $\\mathrm{{P}}(B)={tbp}$ and $\\mathrm{{P}}(A\\cup B)={q.g("U", U_)}$.</p>'
            ex = p_ + (p_ + h if kind == 'shift' else h*p_)
            e = sp.expand(p_ + (p_+h if kind == 'shift' else h*p_) - p_*(p_+h if kind == 'shift' else h*p_) - U_)
            pl = sp.Poly(sp.numer(sp.together(-e)), p_)
            ro = sp.roots(pl)
            need(all(v.is_rational for v in ro) and max(abs(c) for c in pl.all_coeffs()) < 200 and U_.q <= 100)
            oth = [v for v in ro if v != a]
            need(oth and not (0 <= oth[0] and (oth[0]*h if kind == 'multiple' else oth[0]+h) <= 1))
            P = q.part('<p>Find the value of $p$.</p>', 5).ans('value', a, f'p={tx(a)}')
            P.step(r'attempt to use $\mathrm{P}(A\cap B)=\mathrm{P}(A)\,\mathrm{P}(B)$ in the union formula', 'M1').step(f'$p+{tb if kind == "multiple" else "("+tb+")"}-p\\left({tb}\\right)={tx(U_)}$', 'A1').step(f'${tx(pl.as_expr())}=0$', 'A1', (pl.eval(a), 0)).step('attempt to solve the quadratic', 'M1').step(f'$p={tx(a)}$, rejecting $p={tx(oth[0])}$, since probabilities lie between $0$ and $1$', 'A1').slip(oth[0], 'This solution makes a probability greater than 1 or negative.')
        P.note('Independent means P(A ∩ B) = P(A)P(B). Put that into the union formula and solve. Check that every probability is between 0 and 1.')
        need(U_ != 1)
        Q = q.part(r"<p>Find $\mathrm{P}(A'\cap B)$.</p>", 2).ans('value', (1-a)*b).step(r"$\mathrm{P}(A')\times\mathrm{P}(B)$ &nbsp; <b>or</b> &nbsp; $\mathrm{P}(A\cup B)-\mathrm{P}(A)$", '(M1)').step(f'${tx((1-a)*b)}$', 'A1').slip(1-a*b, 'You found the probability that A and B do not both happen. Here A does not happen and B does.').note('If A and B are independent, so are A′ and B.')
    elif route == 'without_replacement':
        w, b = r.int(3, 9), r.int(3, 9)
        need(w != b)
        T = w + b
        thing, c1, c2 = r.choice([('bag', 'white', 'black'), ('box', 'red', 'green'), ('jar', 'blue', 'yellow'), ('drawer', 'grey', 'navy')])
        item = {'bag': 'counters', 'box': 'pencils', 'jar': 'sweets', 'drawer': 'socks'}[thing]
        q.stem = f'<p>A {thing} contains ${q.g("w", w)}$ {c1} {item} and ${q.g("b", b)}$ {c2} {item}. Two {item} are taken at random, one after the other, without replacement.</p>'
        same = R(w*(w-1) + b*(b-1), T*(T-1))
        P = q.part(f'<p>Find the probability that the two {item} are the same colour.</p>', 3).ans('value', same).step('attempt to add two products along a tree diagram', 'M1').step(rf'${fr(w, T)}\times{fr(w-1, T-1)}+{fr(b, T)}\times{fr(b-1, T-1)}$', 'A1').step(f'$={tx(same)}$', 'A1').slip(R(w*w+b*b, T*T), 'You put the first one back. Without replacement, the numbers change for the second one.').note('Draw a tree. After the first is taken, both the total and one of the colours go down by one.')
        kind = r.choice(['first', 'both'])
        if kind == 'first':
            v = R(w*(w-1), w*(w-1) + b*(b-1))
            Q = q.part(f'<p>Given that the two {item} are the same colour, find the probability that they are both {c1}.</p>', 2).ans('value', v).step(rf'$\frac{{{fr(w*(w-1), T*(T-1))}}}{{{tx(same)}}}$', '(M1)').step(f'$={tx(v)}$', 'A1').slip(R(w*(w-1), T*(T-1)), 'That is the probability that both are this colour, without using the condition.')
        else:
            v = R(w-1, T-1)
            Q = q.part(f'<p>Given that the second one taken is {c1}, find the probability that the first one taken is also {c1}.</p>', 3).ans('value', v).step(f'P(second is {c1}) $={fr(w, T)}\\times{fr(w-1, T-1)}+{fr(b, T)}\\times{fr(w, T-1)}={tx(R(w, T))}$', '(A1)').step(rf'$\frac{{{fr(w*(w-1), T*(T-1))}}}{{{tx(R(w, T))}}}$', '(M1)').step(f'$={tx(v)}$', 'A1').slip(R(w, T), 'That ignores the condition. Knowing the second one changes the probability for the first.')
        Q.note('Conditional probability: P(both happen) ÷ P(the condition). Take both from your tree.')
        m = r.int(1, 3)
        W = q.part(f'<p>All the {item} are returned to the {thing}, and $n$ more {c1} {item} are added. One of the {item} is then taken at random. The probability that it is {c1} is ${q.g("pr", R(w+m, T+m))}$. Find the value of $n$.</p>', 2).ans('value', sp.Integer(m), f'n={m}').step(rf'$\frac{{{w}+n}}{{{T}+n}}={tx(R(w+m, T+m))}$', 'M1').step(f'$n={m}$', 'A1').note('Adding items changes both the number of that colour and the total.')
    else:
        a, b = R(1, r.int(3, 7)), R(1, r.int(2, 7))
        if r.random() < .5:
            a = R(r.int(1, 3), r.int(4, 7))
        nm1, nm2 = r.sample(['Ana', 'Bilal', 'Clara', 'Deniz', 'Hugo', 'Ines', 'Kaya', 'Mateo'], 2)
        game, hit = r.choice([('take turns to throw a ball at a target', 'hits the target'), ('take turns to shoot at a basket', 'scores'), ('take turns to try to open a lock by guessing a code', 'opens the lock')])
        q.stem = f'<p>{nm1} and {nm2} {game}. {nm1} goes first. The game ends as soon as one of them {hit}, and that person wins. On each turn, {nm1} succeeds with probability ${q.g("a", a)}$ and {nm2} succeeds with probability ${q.g("b", b)}$. All turns are independent.</p>'
        ra = (1-a)*(1-b)
        two = ra*a
        A = q.part(f'<p>Find the probability that {nm1} wins on their second turn.</p>', 2).ans('value', two).step(rf'${tx(1-a)}\times{tx(1-b)}\times{tx(a)}$', '(M1)').step(f'$={tx(two)}$', 'A1').slip((1-a)*a, f'{nm2} also has a turn in between, and must fail.').note('Write out the order of turns: fail, fail, succeed.')
        W = sp.simplify(a/(1-ra))
        B = q.part(f'<p>Find the probability that {nm1} wins the game.</p>', 4).ans('value', W).step('attempt to add the probabilities of winning on the first, second, third, … turn', 'M1').step(f'recognises an infinite geometric series with first term ${tx(a)}$ and common ratio ${tx(ra)}$', 'A1').step(rf'$\frac{{{tx(a)}}}{{1-{tx(ra)}}}$', 'M1').step(f'$={tx(W)}$', 'A1').slip(1-W, f'That is the probability that {nm2} wins.')
        B.note('The game can go on for any number of rounds, so the total is an infinite geometric series. The ratio is the probability that both fail once.')
        C = q.part(f'<p>Hence write down the probability that {nm2} wins the game.</p>', 1).ans('value', 1-W).step(f'${tx(1-W)}$', 'A1').note('Someone wins eventually, so the two probabilities add to 1.')


@family('stat.discrete', 'Discrete random variables', {'two_unknowns': ['SL4.7', 'AHL4.14'], 'fair_game': ['SL4.7'], 'transform': ['AHL4.14', 'SL4.7']}, (1,), 'A', {'two_unknowns': 3, 'fair_game': 3, 'transform': 3})
def discrete(q, r, route):
    if route == 'two_unknowns':
        D = r.choice([10, 12, 20])
        st, gap = r.int(0, 2), r.choice([1, 1, 2])
        xs = [st + gap*i for i in range(4)] if r.random() < .6 else sorted(r.sample(range(0, 8), 4))
        w = [r.int(1, D//2) for _ in range(4)]
        w[3] = D - sum(w[:3])
        need(w[3] > 0)
        i, j = sorted(r.sample(range(4), 2))
        need(w[i] != w[j])
        P_ = [R(v, D) for v in w]
        E = sum(a*b for a, b in zip(xs, P_))
        V = sum(a*a*b for a, b in zip(xs, P_)) - E*E
        need(V.q <= 400)
        cell = lambda m: '$a$' if m == i else '$b$' if m == j else f'${q.g(f"p{m}", P_[m])}$'
        q.stem = '<p>The discrete random variable $X$ has the following probability distribution, where $a$ and $b$ are constants.</p>' + table(['$x$'] + [f'${q.g(f"x{m}", v)}$' for m, v in enumerate(xs)], [r'$\mathrm{P}(X=x)$'] + [cell(m) for m in range(4)]) + f'<p>It is given that $\\mathrm{{E}}(X)={q.g("E", E)}$.</p>'
        s = 1 - sum(P_[m] for m in range(4) if m not in (i, j))
        e = E - sum(P_[m]*xs[m] for m in range(4) if m not in (i, j))
        A = q.part('<p>Find the value of $a$ and the value of $b$.</p>', 5).ans('tuple', (P_[i], P_[j]), f'a={tx(P_[i])},\\;b={tx(P_[j])}', names=('a', 'b'))
        A.step('uses the fact that the probabilities add to $1$', 'M1').step(f'$a+b={tx(s)}$', 'A1', (P_[i]+P_[j], s)).step(f'${lin([(xs[i], "a"), (xs[j], "b")])}={tx(e)}$', 'M1A1', (xs[i]*P_[i]+xs[j]*P_[j], e)).step(f'$a={tx(P_[i])},\\;b={tx(P_[j])}$', 'A1').note('Two unknowns need two equations: total probability 1, and the formula for E(X).')
        B = q.part(r'<p>Find $\mathrm{Var}(X)$.</p>', 3).ans('value', V).step(rf'$\mathrm{{E}}(X^2)={tx(V+E*E)}$', '(A1)', (sum(a*a*b for a, b in zip(xs, P_)), V+E*E)).step(rf'${tx(V+E*E)}-\left({tx(E)}\right)^2$', '(M1)').step(f'$={tx(V)}$', 'A1').slip(V+E*E, 'That is E(X²). Subtract the square of the mean.').note('Var(X) = E(X²) − [E(X)]². Square the x values, not the probabilities.')
    elif route == 'fair_game':
        N = r.choice([6, 8, 10, 12])
        shape = {6: 'six', 8: 'eight', 10: 'ten', 12: 'twelve'}[N]
        w1 = r.int(1, 2)
        w2 = r.int(2, N//2 - 1) if N > 6 else 2
        need(w1 < w2 and w1 + w2 < N - 1)
        z1, z2 = r.int(8, 30), r.int(2, 7)
        lose = N - w1 - w2
        E0 = w1*z1 + w2*z2
        L = R(E0, lose)
        need(L.is_integer and 1 < L < 15)
        q.stem = (f'<p>A fair spinner has ${q.g("N", N)}$ equal sections. ${q.g("w1", w1)}$ of the sections {"is" if w1 == 1 else "are"} gold, ${q.g("w2", w2)}$ are silver and the rest are black. '
                  f'A player spins once. The player wins ${q.g("z1", z1)}$ dollars for gold, wins ${q.g("z2", z2)}$ dollars for silver, and loses $k$ dollars for black. Let $X$ be the player’s gain, in dollars.</p>')
        A = q.part('<p>Given that the game is fair, find the value of $k$.</p>', 4).ans('value', sp.Integer(L), f'k={L}').step(r'recognises that $\mathrm{E}(X)=0$', '(M1)').step(rf'$\frac{{{w1}}}{{{N}}}\times {z1}+\frac{{{w2}}}{{{N}}}\times {z2}-\frac{{{lose}}}{{{N}}}k=0$', 'A1A1').step(f'$k={L}$', 'A1').note('A fair game has an expected gain of zero. Include losses as negative values.')
        K = int(L) + r.choice([-1, 1, 2])
        need(K > 0)
        m = N*r.int(3, 12)
        g_ = R(E0 - lose*K, N)*m
        B = q.part(f'<p>The value of $k$ is changed to ${q.g("K", K)}$. Find the player’s expected total gain from ${q.g("m", m)}$ spins.</p>', 3).ans('value', sp.sympify(g_))
        B.step(rf'$\mathrm{{E}}(X)={tx(R(E0-lose*K, N))}$', 'A1', (R(w1*z1+w2*z2-lose*K, N), R(E0-lose*K, N))).step(rf'${m}\times\left({tx(R(E0-lose*K, N))}\right)$', '(M1)').step(f'$={tx(sp.sympify(g_))}$ (dollars)', 'A1').slip(-g_, 'Check the sign: a negative expected gain means the player loses on average.').note('Expected total = number of games × expected gain for one game. Keep the negative sign if the player loses on average.')
    else:
        mu, v = r.int(2, 12), r.int(1, 9)
        a, b = r.choice([-3, -2, 2, 3, 4]), r.nz(-9, 12)
        kind = r.choice(['direct', 'find'])
        q.stem = f'<p>The random variable $X$ has $\\mathrm{{E}}(X)={q.g("mu", mu)}$ and $\\mathrm{{Var}}(X)={q.g("v", v)}$.</p>'
        A = q.part(rf'<p>Find $\mathrm{{E}}(X^{S("2")})$.</p>', 2).ans('value', sp.Integer(v+mu*mu)).step(rf'$\mathrm{{Var}}(X)=\mathrm{{E}}(X^2)-\left[\mathrm{{E}}(X)\right]^2$', '(M1)').step(f'${v}+{mu}^2={v+mu*mu}$', 'A1').slip(sp.Integer(mu*mu), 'E(X²) is not the square of E(X). Add the variance.').note('Rearrange Var(X) = E(X²) − [E(X)]².')
        if kind == 'direct':
            y = q.g('Y', a*x + b, f'{a if abs(a) != 1 else ""}X{signed(b)}')
            q.given['Y'] = a*sp.Symbol('X') + b
            B = q.part(f'<p>The random variable $Y$ is defined by $Y={y}$. Find $\\mathrm{{E}}(Y)$ and $\\mathrm{{Var}}(Y)$.</p>', 3).ans('tuple', (sp.Integer(a*mu+b), sp.Integer(a*a*v)), rf'\mathrm{{E}}(Y)={a*mu+b},\;\mathrm{{Var}}(Y)={a*a*v}', names=(r'\mathrm{E}(Y)', r'\mathrm{Var}(Y)'))
            B.step(r'attempt to use $\mathrm{E}(aX+b)$ or $\mathrm{Var}(aX+b)$', '(M1)').step(rf'$\mathrm{{E}}(Y)={a*mu+b},\;\mathrm{{Var}}(Y)={a*a*v}$', 'A1A1', (a*mu+b, a*mu+b)).slip((sp.Integer(a*mu+b), sp.Integer(a*a*v+b)), 'Adding a constant does not change the variance.').slip((sp.Integer(a*mu+b), sp.Integer(a*v)), 'The variance is multiplied by a², not by a.')
            B.note('E(aX + b) = aE(X) + b, but Var(aX + b) = a²Var(X).')
        else:
            a = abs(a)
            m2, v2 = a*mu + b, a*a*v
            B = q.part(f'<p>The random variable $Y$ is defined by $Y=aX+b$, where $a>{S("0")}$. Given that $\\mathrm{{E}}(Y)={q.g("m2", m2)}$ and $\\mathrm{{Var}}(Y)={q.g("v2", v2)}$, find the value of $a$ and the value of $b$.</p>', 4).ans('tuple', (sp.Integer(a), sp.Integer(b)), f'a={a},\\;b={b}', names=('a', 'b'))
            B.step(f'${"" if v == 1 else v}a^2={v2}$', 'M1', (v*a*a, v2)).step(f'$a={a}$', 'A1').step(f'${mu}a+b={m2}$', 'M1', (mu*a+b, m2)).step(f'$a={a},\\;b={b}$', 'A1').slip((R(v2, v), m2 - mu*R(v2, v)), 'The variance is multiplied by a², not by a.')
            B.note('Start with the variance, because it does not involve b. Then use the mean.')
        q.given.pop('Z', None)
        s, m = r.int(1, 4), r.int(3, 9)
        pr = R(r.int(1, 4), 5)
        W = q.part(f'<p>The random variable $W$ takes only the values ${S("0")}$ and ${q.g("m", m)}$, with $\\mathrm{{P}}(W={q.g("m", m)})={q.g("pr", pr)}$. Find $\\mathrm{{Var}}(W)$.</p>', 2).ans('value', m*m*pr*(1-pr)).step(rf'${m}^2\times{tx(pr)}-\left({m}\times{tx(pr)}\right)^2$', '(M1)').step(f'$={tx(m*m*pr*(1-pr))}$', 'A1').slip(m*pr, 'That is the mean of W.').note('Find E(W) and E(W²) from the two values, then subtract.')


@family('stat.bayes', 'Conditional probability and Bayes’ theorem', {'screening': ['AHL4.13', 'SL4.11', 'SL4.6'], 'three_sources': ['AHL4.13', 'SL4.6'], 'unknown_rate': ['AHL4.13', 'SL4.11']}, (2,), 'A', {'screening': 3, 'three_sources': 3, 'unknown_rate': 4})
def bayes(q, r, route):
    pc = lambda v: d1(v, 2)
    if route == 'screening':
        D, s, f = R(r.int(5, 90), 1000), R(r.int(880, 990), 1000), R(r.int(10, 90), 1000)
        pop, cond, test, good, badw = r.choice([('people in a town', 'have a certain condition', 'medical test', 'a person has the condition', 'a person does not have the condition'), ('light sensors made by a company', 'are faulty', 'quality check', 'a sensor is faulty', 'a sensor is not faulty'),
                                          ('emails received by a company', 'are spam', 'filter', 'an email is spam', 'an email is not spam')])
        q.stem = (f'<p>It is known that ${q.g("D", pc(100*D))}\\%$ of the {pop} {cond}. A {test} gives a positive result with probability ${q.g("s", d1(s, 3))}$ when {good}, and with probability ${q.g("f", d1(f, 3))}$ when {badw}.</p>')
        one = {'people in a town': 'person', 'light sensors made by a company': 'sensor', 'emails received by a company': 'email'}[pop]
        P = D*s + (1-D)*f
        A = q.part(f'<p>Find the probability that the result for a randomly chosen {one} is positive.</p>', 3).ans('value', F_(str(sp.N(P, 25))), sf=True)
        A.step('attempt to add two products along a tree diagram', '(M1)').step(rf'${d1(D, 4)}\times {d1(s, 3)}+{d1(1-D, 4)}\times {d1(f, 3)}$', '(A1)').step(f'$={approx(P)}$', 'A1').slip(D*s, 'You left out the positive results from the other branch.').note('A tree diagram: first the true state, then the result. Add every branch that ends in “positive”.')
        B_ = D*s/P
        neg = {'person': 'has the condition', 'sensor': 'is faulty', 'email': 'is spam'}[one]
        B = q.part(f'<p>Given that the result is positive, find the probability that the {one} {neg}.</p>', 3).ans('value', F_(str(sp.N(B_, 25))), sf=True, band=D*s/R(sf3(P))).step('attempt to use Bayes’ theorem, or a conditional probability', '(M1)').step(rf'$\frac{{{d1(D, 4)}\times {d1(s, 3)}}}{{{dots(P)}}}$', '(A1)').step(f'$={approx(B_)}$', 'A1').slip(s, 'That is the probability of a positive result given the state. The condition is the other way round.').note('Divide the branch you want by the total probability of the condition. The order of the condition matters.')
        m = r.int(4, 15)
        v = 1 - (1-P)**m
        need(v < R(98, 100))
        C = q.part(f'<p>Results for ${q.g("m", m)}$ randomly chosen {one}s are independent. Find the probability that at least one of them is positive.</p>', 2).ans('value', F_(str(sp.N(v, 25))), sf=True).step(rf'$1-\left(1-{dots(P)}\right)^{{{m}}}$', '(M1)').step(f'$={approx(v)}$', 'A1').slip(m*P*(1-P)**(m-1), 'That is the probability of exactly one.').note('“At least one” = 1 − “none”.', 'Toolbox → Probability → Binomial → 1 − binompdf(0, n, p).')
    elif route == 'three_sources':
        w = sorted([r.int(15, 45) for _ in range(2)], reverse=True)
        w.append(100 - sum(w))
        need(12 <= w[2] <= 60 and len(set(w)) == 3)
        d = [R(r.int(5, 90), 1000) for _ in range(3)]
        need(len(set(d)) == 3)
        what, src, bad = r.choice([('light bulbs', 'machine', 'faulty'), ('parcels', 'depot', 'delivered late'), ('phones', 'factory', 'returned for repair')])
        q.stem = (f'<p>A company’s {what} come from three {"factories" if src == "factory" else src + "s"}, $A$, $B$ and $C$. Of all the {what}, ${q.g("w0", w[0])}\\%$ come from $A$, ${q.g("w1", w[1])}\\%$ from $B$ and the rest from $C$. '
                  f'The percentages that are {bad} are ${q.g("d0", pc(100*d[0]))}\\%$ for $A$, ${q.g("d1", pc(100*d[1]))}\\%$ for $B$ and ${q.g("d2", pc(100*d[2]))}\\%$ for $C$.</p>')
        one = {'light bulbs': 'light bulb', 'parcels': 'parcel', 'phones': 'phone'}[what]
        W = [R(v, 100) for v in w]
        P = sum(a*b for a, b in zip(W, d))
        A = q.part(f'<p>Find the probability that a randomly chosen {one} is {bad}.</p>', 3).ans('value', P, sf3(P) if len(d1(P, 6).lstrip('0.')) > 3 else d1(P, 6), sf=True)
        A.step('attempt to add three products', '(M1)').step('$' + '+'.join(rf'{d1(a, 2)}\times {d1(b, 4)}' for a, b in zip(W, d)) + '$', '(A1)').step(f'$={A.answers[0].tex}$' + (f' &nbsp; $({d1(P, 6)})$' if A.answers[0].tex != d1(P, 6) else ''), 'A1').slip(sum(d)/3, 'You averaged the three percentages. The sources have different sizes, so weight them.').note('Tree diagram with three first branches. Multiply along, add down.')
        i = r.int(0, 2)
        v = W[i]*d[i]/P
        B = q.part(f'<p>Given that a {one} is {bad}, find the probability that it came from ${"ABC"[i]}$.</p>', 3).ans('value', F_(str(sp.N(v, 25))), sf=True).step('attempt to use Bayes’ theorem', '(M1)').step(rf'$\frac{{{d1(W[i], 2)}\times {d1(d[i], 4)}}}{{{d1(P, 6)}}}$', '(A1)').step(f'$={approx(v)}$', 'A1').slip(d[i], 'That is the probability of the condition for this source. The question asks the other way round.').note('One branch divided by the total from the first part.')
        c = 1 - P
        v2 = W[i]*(1-d[i])/c
        C = q.part(f'<p>Given that a {one} is not {bad}, find the probability that it came from ${"ABC"[i]}$.</p>', 2).ans('value', F_(str(sp.N(v2, 25))), sf=True).step(rf'$\frac{{{d1(W[i], 2)}\times {d1(1-d[i], 4)}}}{{1-{d1(P, 6)}}}$', '(M1)').step(f'$={approx(v2)}$', 'A1').slip(1-v, 'The condition has changed, so this is not 1 minus the last answer.').note('Both the top and the bottom change when the condition changes.')
    else:
        s, f = R(r.int(80, 97), 100), R(r.int(4, 25), 100)
        D = R(r.int(12, 60), 100)
        P = D*s + (1-D)*f
        given = r.choice(['total', 'posterior'])
        q.stem = f'<p>A proportion $p$ of the students in a school take part in a sport. A survey asks each student a question. The probability of the answer “yes” is ${q.g("s", d1(s, 2))}$ for a student who takes part in a sport, and ${q.g("f", d1(f, 2))}$ for a student who does not.</p>'
        e = sp.expand(p_*s + (1-p_)*f)
        A = q.part('<p>Find an expression, in terms of $p$, for the probability that a randomly chosen student answers “yes”.</p>', 2).ans('expr', e, f'{d1(f, 2)}+{d1(s-f, 2)}p').step(f'${d1(s, 2)}p+{d1(f, 2)}(1-p)$', '(M1)').step(f'$={d1(f, 2)}+{d1(s-f, 2)}p$', 'A1', (e, s*p_ + f*(1-p_))).note('Tree diagram with p and 1 − p on the first branches.')
        if given == 'total':
            Pt = d1(P, 4)
            B = q.part(f'<p>In a large sample, the proportion of students who answer “yes” is ${q.g("P", Pt)}$. Find the value of $p$.</p>', 2).ans('value', D, d1(D, 2)).step(f'${d1(f, 2)}+{d1(s-f, 2)}p={Pt}$', 'M1').step(f'$p={d1(D, 2)}$', 'A1')
            B.slip(R(Pt)/s, 'You left out the “yes” answers from students who do not take part.').note('Set the expression equal to the proportion and solve.')
            v = D*s/P
            C = q.part('<p>Find the probability that a student who answers “yes” takes part in a sport.</p>', 3).ans('value', F_(str(sp.N(v, 25))), sf=True).step('recognises a conditional probability', '(M1)').step(rf'$\frac{{{d1(D, 2)}\times {d1(s, 2)}}}{{{Pt}}}$', '(A1)').step(f'$={approx(v)}$', 'A1').slip(s, 'This is the probability in the other order: “yes” given sport.').note('Bayes: the wanted branch over the total.')
        else:
            v = d1(mp.nint(F_(str(sp.N(D*s/P, 25)))*100)/100, 2)
            V = R(v)
            p0 = V*f/(s - V*(s-f))
            pv = F_(str(sp.N(p0, 25)))
            B = q.part(f'<p>A student who answers “yes” takes part in a sport with probability ${q.g("V", v)}$. Find the value of $p$.</p>', 4).ans('value', pv, sf=True).step(rf'$\frac{{{d1(s, 2)}p}}{{{d1(f, 2)}+{d1(s-f, 2)}p}}={v}$', 'M1A1').step('attempt to solve for $p$', '(M1)').step(f'$p={approx(pv)}$', 'A1').note('Write Bayes’ theorem with p still unknown, set it equal to the given probability and solve.', 'Equations → solver, with p between 0 and 1.')
            w = (1-p0)*(1-f)/(1 - (p0*s + (1-p0)*f))
            C = q.part('<p>Find the probability that a student who does not answer “yes” does not take part in a sport.</p>', 3).ans('value', F_(str(sp.N(w, 25))), sf=True, band=(1-R(sf3(pv)))*(1-f)/(1-(R(sf3(pv))*s+(1-R(sf3(pv)))*f)))
            C.step('recognises a conditional probability', '(M1)').step(rf'$\frac{{{d1(1-f, 2)}\left(1-{dots(pv)}\right)}}{{1-\left({d1(f, 2)}+{d1(s-f, 2)}\times {dots(pv)}\right)}}$', '(A1)').step(f'$={approx(w)}$', 'A1').slip(1-f, 'This is the probability in the other order: not “yes” given no sport.').note('Now the condition is “does not answer yes”. Change both the top and the bottom.')


@family('stat.density', 'Continuous random variables', {'polynomial': ['AHL4.14', 'SL5.11'], 'piecewise': ['AHL4.14', 'SL5.11'], 'reciprocal': ['AHL4.14', 'SL5.11', 'SL5.10']}, (1,), 'A', {'polynomial': 3, 'piecewise': 4, 'reciprocal': 3})
def density(q, r, route):
    if route == 'polynomial':
        a, m = r.int(2, 9), r.choice([(1, 1), (2, 1), (1, 2), (3, 1)])
        g = x**m[0]*(a-x)**m[1]
        I0 = sp.integrate(sp.expand(g), (x, 0, a))
        K = 1/I0
        need(K.q <= 1500)
        gt = ('x' if m[0] == 1 else f'x^{m[0]}') + f'\\left({a}-x\\right)' + ('' if m[1] == 1 else '^2')
        q.stem = f'<p>The continuous random variable $X$ has probability density function</p><p class="eq">$f(x)=\\begin{{cases}}k{q.g("g", g, gt)},&{S("0")}\\leq x\\leq {q.g("a", a)}\\\\{S("0")},&\\text{{otherwise,}}\\end{{cases}}$</p><p>where $k$ is a constant.</p>'
        P = sp.integrate(sp.expand(g), x)
        A = q.part('<p>Find the value of $k$.</p>', 3).ans('value', K, f'k={tx(K)}').step(rf'$k\int_0^{{{a}}}\left({tx(sp.expand(g))}\right)\mathrm{{d}}x=1$', 'M1').step(rf'$k\left[{tx(P)}\right]_0^{{{a}}}=1$', 'A1').step(f'${tx(I0)}k=1$', '', (P.subs(x, a), I0)).step(f'$k={tx(K)}$', 'A1').slip(I0, 'That is the integral without k. k is its reciprocal.').note('The total area under a density is 1. Expand before integrating.')
        if m == (1, 1):
            h = r.choice([v for v in range(1, a)])
            pr = K*P.subs(x, h)
            B = q.part('<p>Write down the value of $\\mathrm{E}(X)$, giving a reason for your answer.</p>', 2).ans('value', R(a, 2)).step('the graph of $f$ is symmetric about the middle of the interval', 'R1').step(f'${tx(R(a, 2))}$', 'A1', (sp.integrate(sp.expand(x*g*K), (x, 0, a)), R(a, 2))).note('If the density is symmetric, the mean, the median and the mode are all at the centre.')
            C = q.part(f'<p>Find $\\mathrm{{P}}(X<{q.g("h", h)})$.</p>', 2).ans('value', pr).step(rf'${tx(K)}\left[{tx(P)}\right]_0^{{{h}}}$', '(M1)').step(f'$={tx(pr)}$', 'A1').slip(1-pr, 'That is the probability of the other side.').note('A probability is the area under the density. Use the value of k you found.')
        else:
            mode = R(a*m[0], sum(m))
            B = q.part('<p>Find the mode of $X$.</p>', 3).ans('value', mode).step("attempt to solve $f'(x)=0$", 'M1').step(f'${tx(sp.expand(sp.diff(g, x)))}=0$', 'A1', (sp.diff(g, x).subs(x, mode), 0)).step(f'$x={tx(mode)}$', 'A1').slip(K*g.subs(x, mode), 'That is the greatest value of f. The mode is the value of x where it occurs.').note('The mode is where the density is greatest. Differentiate; k does not matter.')
            E = sp.integrate(sp.expand(x*g*K), (x, 0, a))
            C = q.part(r'<p>Find $\mathrm{E}(X)$.</p>', 3).ans('value', E).step(rf'${tx(K)}\int_0^{{{a}}}\left({tx(sp.expand(x*g))}\right)\mathrm{{d}}x$', 'M1').step(rf'$={tx(K)}\left[{tx(sp.integrate(sp.expand(x*g), x))}\right]_0^{{{a}}}$', 'A1').step(f'$={tx(E)}$', 'A1').slip(mode, 'That is the mode. The mean is the integral of x f(x).').note('E(X) = ∫ x f(x) dx over the whole interval.')
    elif route == 'piecewise':
        a, c = r.int(1, 8), r.int(3, 14)
        need(c > a and (c != 2*a))
        m = R(a, c-a)
        K = R(2, a*c)
        need(m.p <= 5 and m.q <= 5)
        dt = f'{"" if m == 1 else tx(m)}k\\left({c}-x\\right)'
        q.stem = (f'<p>The continuous random variable $X$ has probability density function</p><p class="eq">$f(x)=\\begin{{cases}}kx,&{S("0")}\\leq x\\leq {q.g("a", a)}\\\\{q.g("f2", m*k*(c-x), dt)},&{q.g("a", a)}<x\\leq {q.g("c", c)}\\\\{S("0")},&\\text{{otherwise,}}\\end{{cases}}$</p><p>where $k$ is a positive constant.</p>')
        A = q.part('<p>Sketch the graph of $y=f(x)$.</p>', 2).proof()
        ax = Axes(-.12*c, 1.12*c, -.12*a, 1.35*a, w=300, h=180)
        ax.plot(lambda v: v, 0, a).plot(lambda v: float(m)*(c-v), a, c).xtick(a, str(a)).xtick(c, str(c)).line(a, 0, a, a).ytick(a, 'k' if a == 1 else f'{a}k')
        A.figure = ax.svg()
        A.step('{FIG}').step(f'two line segments that meet at $x={a}$', 'A1').step(f'meets the $x$-axis at $(0,\\,0)$ and $({c},\\,0)$', 'A1').note('Work out f at the ends of each piece. Here the two pieces join, so the graph is a triangle.')
        B = q.part('<p>Find the value of $k$.</p>', 2).ans('value', K, f'k={tx(K)}').step(rf'area of the triangle: $\frac{{1}}{{2}}\times {c}\times {"" if a == 1 else a}k=1$', 'M1').step(f'$k={tx(K)}$', 'A1').slip(R(1, a*c), 'You left out the ½ in the area of the triangle.').note('The area under the graph is 1. Using the triangle is quicker than integrating twice.')
        left = R(a, c)
        if left < R(1, 2):
            med = c - sp.sqrt(R(c*(c-a), 2))
            steps = (rf'$\frac{{1}}{{2}}\times\left({c}-m\right)\times{tx(m*K)}\left({c}-m\right)=\frac{{1}}{{2}}$', f'$\\left({c}-m\\right)^2={tx(R(c*(c-a), 2))}$')
            chk = ((c-med)**2, R(c*(c-a), 2))
        else:
            med = sp.sqrt(R(a*c, 2))
            steps = (rf'$\frac{{1}}{{2}}\times m\times{tx(K)}m=\frac{{1}}{{2}}$', f'$m^2={tx(R(a*c, 2))}$')
            chk = (med**2, R(a*c, 2))
        need(left != R(1, 2))
        C = q.part('<p>Find the median of $X$.</p>', 5).ans('value', med, f'm={tx(med)}')
        C.step(f'$\\mathrm{{P}}(X\\leq {a})={tx(left)}$', 'A1', (K*a*a/2, left)).step(f'this is {"less" if left < R(1, 2) else "greater"} than $\\frac{{1}}{{2}}$, so the median is {"greater" if left < R(1, 2) else "less"} than ${a}$', 'R1').step(steps[0], 'M1').step(steps[1], 'A1', chk).step(f'$m={tx(med)}$', 'A1')
        C.note('First find how much probability is in the first piece. That tells you which piece contains the median. Then set an area equal to ½.')
    else:
        a, m = r.int(1, 4), r.choice([2, 3, 4, 5, 6, 7, 8, 9, 16, 25])
        a = r.int(1, 9)
        e_end = r.random() < .5
        b = a*sp.E**r.int(1, 4) if e_end else sp.Integer(a*m)
        L = sp.simplify(sp.log(b/a)) if e_end else sp.log(m)
        K = 1/L
        q.stem = f'<p>The continuous random variable $X$ has probability density function</p><p class="eq">$f(x)=\\begin{{cases}}\\dfrac{{k}}{{x}},&{q.g("a", a)}\\leq x\\leq {q.g("b", b)}\\\\{S("0")},&\\text{{otherwise,}}\\end{{cases}}$</p><p>where $k$ is a constant.</p>'
        A = q.part('<p>Find the exact value of $k$.</p>', 3).ans('value', K, f'k={tx(K)}').step(rf'$k\left[\ln x\right]_{{{a}}}^{{{tx(b)}}}=1$', 'M1A1').step(f'$k={tx(K)}$', 'A1').slip(L, 'That is the integral without k. k is its reciprocal.').note('Total area 1. The integral of 1/x is ln x, and ln p − ln q = ln(p/q).')
        E = sp.simplify(K*(b-a))
        B = q.part(r'<p>Find the exact value of $\mathrm{E}(X)$.</p>', 2).ans('value', E, tx(E)).step(rf'$\int_{{{a}}}^{{{tx(b)}}}x\times\frac{{k}}{{x}}\,\mathrm{{d}}x=k\left({tx(b)}-{a}\right)$', 'M1').step(f'$={tx(E)}$', 'A1').note('Here x f(x) is just the constant k, so the integral is k times the width.')
        M = sp.sqrt(a*b) if not e_end else a*sp.exp(L/2)
        M = sp.simplify(M)
        C = q.part('<p>Find the exact median of $X$.</p>', 3).ans('value', M).step(rf'$k\left(\ln m-\ln {a}\right)=\frac{{1}}{{2}}$' if a > 1 else r'$k\ln m=\frac{1}{2}$', 'M1').step(rf'$\ln m={tx(sp.simplify(sp.log(a)+L/2))}$', 'A1').step(f'$m={tx(M)}$', 'A1').slip((a+b)/2, 'That is the middle of the interval. The median splits the area in half, not the length.').note('Set the area from the lower end to m equal to ½ and solve for m.')


@family('stat.binomial', 'Binomial distribution', {'least_trials': ['SL4.8'], 'find_p': ['SL4.8', 'SL2.10'], 'nested': ['SL4.8', 'SL4.11']}, (2,), 'A', {'least_trials': 3, 'find_p': 4, 'nested': 4})
def binomial(q, r, route):
    bp = lambda N, j, p: mp.binomial(N, j)*p**j*(1-p)**(N-j)
    ctx = r.choice([('A seed company claims that each seed germinates with probability', 'seeds', 'germinate'), ('Each ticket in a lottery wins a prize with probability', 'tickets', 'win a prize'), ('Each call made by a sales team leads to a sale with probability', 'calls', 'lead to a sale'),
                    ('Each arrow fired by an archer hits the centre of the target with probability', 'arrows', 'hit the centre'), ('Each component made by a machine is defective with probability', 'components', 'are defective')])
    if route == 'least_trials':
        p = R(r.int(4, 45), 100)
        P = F_(d1(p, 2))
        N, j = r.int(12, 40), None
        mean = N*P
        j = int(mean) + r.int(0, 2)
        q.stem = f'<p>{ctx[0]} ${q.g("p", d1(p, 2))}$, independently of all the others.</p>'
        v = bp(N, j, P)
        A = q.part(f'<p>For ${q.g("N", N)}$ {ctx[1]}, find the probability that exactly ${q.g("j", j)}$ {ctx[2]}.</p>', 2).ans('value', v, sf=True).step(rf'$X\sim\mathrm{{B}}\left({N},\,{d1(p, 2)}\right)$', '(M1)').step(f'$\\mathrm{{P}}(X={j})={approx(v)}$', 'A1').note('State the distribution with its two parameters: that is the method mark.', 'Probability → Binomial → P(X = k), or binompdf(k, n, p).')
        w = sum(bp(N, i, P) for i in range(j, N+1))
        B = q.part(f'<p>For ${q.g("N", N)}$ {ctx[1]}, find the probability that at least ${q.g("j", j)}$ {ctx[2]}.</p>', 2).ans('value', w, sf=True).step(rf'$1-\mathrm{{P}}(X\leq {j-1})$', '(M1)').step(f'$={approx(w)}$', 'A1').slip(w - v, 'You left out the value itself. “At least” includes it.').slip(1-w, 'That is the probability of fewer.').note('“At least k” includes k: 1 − P(X ≤ k − 1).', 'Probability → Binomial, and choose the interval type with the lower limit only.')
        need(j >= 1)
        t = r.choice([R(9, 10), R(95, 100), R(99, 100)])
        k_ = mp.log(1 - F_(d1(t, 2)))/mp.log(1-P)
        M = int(mp.floor(k_)) + 1
        need(abs(k_-mp.nint(k_)) > .01)
        C = q.part(f'<p>Find the least number of {ctx[1]} needed so that the probability that at least ${S("1")}$ {ctx[2].replace("germinate", "germinates").replace("win a", "wins a").replace("lead to", "leads to").replace("hit the", "hits the").replace("are defective", "is defective")} is greater than ${q.g("t", d1(t, 2))}$.</p>', 4).ans('value', sp.Integer(M))
        C.step(rf'$1-{d1(1-p, 2)}^n>{d1(t, 2)}$', 'M1').step(rf'${d1(1-p, 2)}^n<{d1(1-t, 2)}$', 'A1').step(f'$n>{dots(k_)}$', '(A1)').step(f'$n={M}$', 'A1').slip(sp.Integer(M-1), 'Round up. With one fewer the probability is still too small.').note('“At least one” = 1 − (1 − p)ⁿ. Solve and round up, or use a table.', 'Sequences or Grapher table of 1 − (1 − p)^x.')
    elif route == 'find_p':
        N = r.int(5, 14)
        kind = r.choice(['none', 'atleast'])
        p0 = r.uniform(.08, .4)
        v = 1 - bp(N, 0, mp.mpf(p0)) if kind == 'atleast' else bp(N, 0, mp.mpf(p0))
        vt = f'{float(v):.3f}'
        need(.05 < float(vt) < .97 and not vt.endswith('0'))
        base = F_(vt) if kind == 'none' else 1 - F_(vt)
        p = 1 - base**(mp.mpf(1)/N)
        a0 = ctx[0].replace(' with probability', ' with probability $p$')
        q.stem = f'<p>{a0}, independently of all the others. For ${q.g("N", N)}$ {ctx[1]}, the probability that {"at least one of them" if kind == "atleast" else "none of them"} {(ctx[2]) if kind == "none" else {"germinate": "germinates", "win a prize": "wins a prize", "lead to a sale": "leads to a sale", "hit the centre": "hits the centre", "are defective": "is defective"}[ctx[2]]} is ${q.g("v", vt)}$.</p>'
        A = q.part('<p>Find the value of $p$.</p>', 3).ans('value', p, sf=True).step((rf'$1-(1-p)^{{{N}}}={vt}$' if kind == 'atleast' else rf'$(1-p)^{{{N}}}={vt}$'), 'M1').step(f'$1-p={dots(1-p)}$', '(A1)').step(f'$p={approx(p)}$', 'A1').slip(1-p, 'That is the probability of failure, 1 − p.').note('“None” means every trial fails: (1 − p)ⁿ. “At least one” is 1 minus that.')
        N2 = r.int(20, 60)
        m, sd = N2*p, mp.sqrt(N2*p*(1-p))
        B = q.part(f'<p>For ${q.g("N2", N2)}$ {ctx[1]}, find the mean and the variance of the number that {ctx[2]}.</p>', 2).ans('tuple', (m, sd**2), rf'\mu={sf3(m)},\;\sigma^2={sf3(sd**2)}', sf=True, names=(r'\mu', r'\sigma^2'), band=(N2*F_(sf3(p)), N2*F_(sf3(p))*(1-F_(sf3(p)))))
        B.step(rf'$\mu={sf3(m)},\;\sigma^2={sf3(sd**2)}$ &nbsp; $({dots(m)},\;{dots(sd**2)})$', 'A1A1').slip((m, sd), 'You gave the standard deviation. The variance is its square.').note('Mean np, variance np(1 − p). Both are in the formula booklet.')
        lo = int(mp.floor(m)) + 1
        w = sum(bp(N2, i, p) for i in range(lo, N2+1))
        need(abs(m - mp.nint(m)) > .03)
        C = q.part(f'<p>For ${q.g("N2", N2)}$ {ctx[1]}, find the probability that the number that {ctx[2]} is greater than the mean.</p>', 3).ans('value', w, sf=True, band=sum(bp(N2, i, F_(sf3(p))) for i in range(lo, N2+1)))
        C.step(f'recognises that the number must be at least ${lo}$', '(M1)').step(rf'$1-\mathrm{{P}}(X\leq {lo-1})$', '(A1)').step(f'$={approx(w)}$', 'A1').note('The number is a whole number, so “greater than the mean” starts at the next integer.', 'Probability → Binomial with the unrounded p.')
        need(int(mp.floor(N2*F_(sf3(p)))) + 1 == lo)
    else:
        what, box, u = r.choice([('eggs', 'box', 'cracked'), ('batteries', 'pack', 'faulty'), ('apples', 'bag', 'bruised'), ('tiles', 'carton', 'chipped')])
        N, p = r.choice([6, 10, 12, 20]), R(r.int(2, 14), 100)
        c = r.int(1, 2)
        P = F_(d1(p, 2))
        s = sum(bp(N, i, P) for i in range(c+1))
        need(.55 < s < .985)
        q.stem = f'<p>{what.capitalize()} are sold in {box}{"es" if box == "box" else "s"} of ${q.g("N", N)}$. Each of the {what} is {u} with probability ${q.g("p", d1(p, 2))}$, independently of the others. A {box} is accepted by a shop if it contains at most ${q.g("c", c)}$ {u} {what}.</p>'.replace('at most $⟦c¦1⟧$ ' + u + ' ' + what, 'at most $⟦c¦1⟧$ ' + u + ' ' + {'eggs': 'egg', 'batteries': 'battery', 'apples': 'apple', 'tiles': 'tile'}[what])
        A = q.part(f'<p>Find the probability that a randomly chosen {box} is accepted.</p>', 3).ans('value', s, sf=True).step(rf'$X\sim\mathrm{{B}}\left({N},\,{d1(p, 2)}\right)$', '(M1)').step(rf'$\mathrm{{P}}(X\leq {c})$', '(A1)').step(f'$={approx(s)}$', 'A1').slip(sum(bp(N, i, P) for i in range(c)), '“At most” includes the value itself.').note('“At most c” means X ≤ c.', 'Probability → Binomial → P(X ≤ c), or binomcdf(c, n, p).')
        M, j = r.int(6, 16), None
        j = M - r.int(1, 3)
        b3 = F_(sf3(s))
        w = sum(bp(M, i, s) for i in range(j, M+1))
        need(.02 < w < .985)
        B = q.part(f'<p>The shop receives ${q.g("M", M)}$ {box}{"es" if box == "box" else "s"}. Find the probability that at least ${q.g("j", j)}$ of them are accepted.</p>', 3).ans('value', w, sf=True, band=sum(bp(M, i, b3) for i in range(j, M+1)))
        B.step(rf'recognises $Y\sim\mathrm{{B}}\left({M},\,{dots(s)}\right)$', '(M1)').step(rf'$\mathrm{{P}}(Y\geq {j})$', '(A1)').step(f'$={approx(w)}$', 'A1').note('A binomial inside a binomial: the first answer becomes the p of the second distribution. Keep it unrounded.', 'Store the first answer before using it.')
        t = bp(N, 0, P)/s
        C = q.part(f'<p>Given that a {box} is accepted, find the probability that it contains no {u} {what}.</p>', 2).ans('value', t, sf=True).step(rf'$\frac{{{dots(bp(N, 0, P))}}}{{{dots(s)}}}$', '(M1)').step(f'$={approx(t)}$', 'A1').slip(bp(N, 0, P), 'You did not use the condition. Divide by the probability that it is accepted.').note('Conditional probability: P(X = 0) ÷ P(accepted).')
