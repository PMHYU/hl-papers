import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root, thousands
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_statistics import back, F_, inv, bpmf, btail
from .d_statistics import table
from .i_calculator import dstr, TH, lam, nth
from .j_calculator import zeros, L1, br, fr, DASH, LT, GT
from .k_exact import R, pi, x, y, n, k, t, cf

Pr = r'\mathrm{P}'
deg = lambda v: mp.mpf(v)*mp.pi/180
D = lambda v: v*180/mp.pi


@family('alg.money', 'Inflation, accounts and rates', {'inflation': ['SL1.4', 'SL1.3'], 'two_accounts': ['SL1.4', 'SL2.10'], 'find_rate': ['SL1.4', 'SL2.10', 'SL1.7']}, (2,), 'A', {'inflation': 3, 'two_accounts': 3, 'find_rate': 2}, points='AB')
def money(q, r, route):
    who = r.choice(['Ana', 'Ben', 'Clara', 'David', 'Elif', 'Farid', 'Grace', 'Hugo', 'Ines', 'Jun'])
    if route == 'inflation':
        A, m = r.int(20, 180)*100, r.choice([(4, 'quarterly'), (12, 'monthly'), (2, 'half-yearly')])
        p, i = R(r.int(30, 68), 10), R(r.int(12, 28), 10)
        N = r.int(4, 12)
        need(p > i + 1)
        fv = F_(A)*(1 + F_(p)/(100*m[0]))**(m[0]*N)
        q.stem = T(r'<p>§ invests $§$ euros in an account that pays a nominal annual interest rate of $§\%$, compounded §. No money is taken out of the account.</p>', who, q.g('A', A, TH(A)), q.g('p', p, dstr(p)), m[1])
        P = q.part(T('<p>Find the amount in the account after $§$ years.</p>', q.g('N', N)), 3).ans('value', fv, sf=True)
        P.step(rf'${TH(A)}\left(1+\frac{{{dstr(p)}}}{{100\times{m[0]}}}\right)^{{{m[0]}\times{N}}}$', '(M1)(A1)', (F_(A)*(1 + F_(p)/(100*m[0]))**(m[0]*N), fv)).step(f'$={approx(fv)}$ (euros)', 'A1').slip(F_(A)*(1+F_(p)/100)**N, f'This compounds once a year. Here interest is added {m[0]} times a year.').note('Divide the rate by the number of periods in a year and multiply the years by it.')
        rv = fv/(1+F_(i)/100)**N
        P = q.part(T(r'<p>During these $§$ years there is inflation of $§\%$ per year. Find the real value of the amount in part (a), in terms of today’s prices.</p>', q.g('N', N), q.g('i', i, dstr(i))), 2).ans('value', rv, sf=True, band=back(fv)/(1+F_(i)/100)**N)
        P.step(rf'$\frac{{{dots(fv)}}}{{\left(1+\frac{{{dstr(i)}}}{{100}}\right)^{{{N}}}}}$', '(M1)').step(f'$={approx(rv)}$ (euros)', 'A1').slip(fv*(1-F_(i)/100)**N, 'Prices grow by this factor, so divide by it. Taking the percentage off each year is not the same.').note('Prices are multiplied by the inflation factor each year. Divide the amount by that factor to compare it with today.')
        e = 100*((rv/A)**(mp.mpf(1)/N) - 1)
        P = q.part(T('<p>Find the average annual percentage increase in the real value of the investment.</p>'), 2).ans('value', e, sf3(e) + r'\%', sf=True, band=100*((back(rv)/A)**(mp.mpf(1)/N) - 1))
        P.step(rf'${TH(A)}\left(1+\frac{{r}}{{100}}\right)^{{{N}}}={dots(rv)}$', '(M1)', (F_(A)*(1+e/100)**N, rv)).step(f'$r={approx(e, chr(92)+"%")}$', 'A1').note('Find the one yearly rate that takes the original amount to the real value.', 'Equations → solver, or take the root on the calculator.')
        need(e > mp.mpf('0.3'))
    elif route == 'two_accounts':
        A, B = r.int(30, 90)*100, 0
        p1, p2 = R(r.int(38, 62), 10), R(r.int(15, 36), 10)
        B = A + r.int(6, 30)*100
        m1, m2 = r.sample([(1, 'annually'), (2, 'half-yearly'), (4, 'quarterly'), (12, 'monthly')], 2)
        f1 = lambda s: F_(A)*(1+F_(p1)/(100*m1[0]))**(m1[0]*s)
        f2 = lambda s: F_(B)*(1+F_(p2)/(100*m2[0]))**(m2[0]*s)
        need(f1(40) > f2(40))
        T0 = root(lambda s: f1(s)-f2(s), 0, 40)
        N = int(mp.ceil(T0))
        need(3 < T0 < 28 and .08 < T0 - mp.floor(T0) < .92)
        j = r.int(2, N-1)
        q.stem = T(r'<p>§ puts $§$ euros in account $A$, which pays a nominal annual interest rate of $§\%$, compounded §. At the same time, § puts $§$ euros in account $B$, which pays a nominal annual interest rate of $§\%$, compounded §.</p>', who, q.g('A', A, TH(A)), q.g('p1', p1, dstr(p1)), m1[1], who, q.g('B', B, TH(B)), q.g('p2', p2, dstr(p2)), m2[1])
        gap = f2(j) - f1(j)
        need(gap > 5)
        P = q.part(T('<p>Find the difference between the amounts in the two accounts after $§$ years.</p>', q.g('j', j)), 4).ans('value', gap, sf=True)
        ft = lambda A_, p_, m_, e_: rf'{TH(A_)}\left(1+\frac{{{dstr(p_)}}}{{{100*m_[0]}}}\right)^{{{e_}}}'
        P.step('attempt to use the compound interest formula for at least one account', '(M1)').step(f'$A$: ${dots(f1(j))}$', '(A1)', (F_(A)*(1+F_(p1)/(100*m1[0]))**(m1[0]*j), f1(j))).step(f'$B$: ${dots(f2(j))}$', '(A1)').step(f'difference ${approx(gap)}$ (euros)', 'A1', (f2(j)-f1(j), gap)).note('Work out both amounts without rounding, and round only the difference.')
        P = q.part(T('<p>Find the least number of complete years after which there is more money in account $A$ than in account $B$.</p>'), 3).ans('value', sp.Integer(N))
        e = lambda m_: 'n' if m_[0] == 1 else f'{m_[0]}n'
        P.step(f'attempt to solve ${ft(A, p1, m1, e(m1))}{GT}{ft(B, p2, m2, e(m2))}$', '(M1)').step(f'$n{GT}{dots(T0)}$', '(A1)').step(f'${N}$ years', 'A1').slip(sp.Integer(N-1), 'After this many years account A still has less money. Round up.').note('Solve for the time when the amounts are equal. Then go up to the next whole year.', 'Grapher → draw both amounts → Calculate → Intersection.')
    else:
        what, unit, up = r.choice([('The value of a painting', 'euros', 1), ('The population of a town', 'people', 1), ('The value of a rare stamp', 'euros', 1), ('The price of a house', 'euros', 1)])
        A = r.int(12, 95)*(1000 if 'house' not in what else 5000)
        e = r.uniform(2.2, 7.5)
        N = r.int(5, 14)
        B = int(round(A*(1+e/100)**N, -2))
        e = 100*((mp.mpf(B)/A)**(mp.mpf(1)/N) - 1)
        q.stem = T('<p>§ increases by the same percentage each year. It was $§$ § at the start of $§$ and $§$ § at the start of $§$.</p>', what, q.g('A', A, TH(A)), unit, q.g('y0', 2010, '2010'), q.g('B', B, TH(B)), unit, q.g('y1', 2010+N, str(2010+N)))
        P = q.part('<p>Find the annual percentage increase.</p>', 3).ans('value', e, sf3(e) + r'\%', sf=True).step(rf'${TH(A)}\left(1+\frac{{r}}{{100}}\right)^{{{N}}}={TH(B)}$', '(M1)(A1)', (F_(A)*(1+e/100)**N, B)).step(f'$r={approx(e, chr(92)+"%")}$', 'A1').slip(100*(mp.mpf(B)/A-1)/N, 'This spreads the total increase evenly. The percentage applies to a larger amount each year.').note('Count the number of years between the two dates. Then solve for the rate.')
        m = r.choice([2, 2, 3])
        need(B < m*A)
        t2 = mp.log(m)/mp.log(1+e/100)
        yr = 2010 + int(mp.floor(t2))
        need(.05 < t2 - mp.floor(t2) < .95)
        tb = mp.log(m)/mp.log(1+back(e)/100)
        need(int(mp.floor(tb)) == int(mp.floor(t2)))
        P = q.part(T('<p>The increase continues in the same way, all through each year. Find the calendar year during which the § reaches § its amount at the start of $§$.</p>', what[4:].split(' of ')[0], {2: 'twice', 3: 'three times'}[m], q.g('y0', 2010, '2010')), 3).ans('value', sp.Integer(yr), str(yr))
        P.step(rf'attempt to solve $\left(1+\frac{{r}}{{100}}\right)^n={m}$', '(M1)').step(f'$n={approx(t2)}$', 'A1', ((1+e/100)**t2, m)).step(f'the year is ${yr}$', 'A1').slip(sp.Integer(yr+1), 'The amount is reached during the year before this one.').note('Time 0 is the start of 2010. A decimal number of years ends during the year that has already begun.')


@family('alg.systems_calc', 'Systems of equations in context', {'mixture': ['AHL1.16'], 'circle': ['AHL1.16', 'SL2.1', 'SL2.10'], 'digits': ['AHL1.16', 'SL2.10']}, (2,), 'A', {'mixture': 2, 'circle': 3, 'digits': 3}, points='ABC')
def systems_calc(q, r, route):
    if route == 'mixture':
        thing, items, u1, u2, u3 = r.choice([
            ('snack', ('nuts', 'raisins', 'seeds'), 'protein', 'sugar', 'fibre'), ('animal feed', ('corn', 'soya', 'oats'), 'protein', 'fat', 'fibre'), ('breakfast cereal', ('oats', 'dried fruit', 'almonds'), 'protein', 'sugar', 'fat')])
        M = sp.Matrix(3, 3, lambda i, j: r.int(2, 34))
        need(abs(M.det()) > 300 and all(sum(M[:, j]) < 85 for j in range(3)))
        z = [R(r.int(2, 12)*10) for _ in range(3)]
        need(len(set(z)) == 3)
        rhs = M*sp.Matrix(z)/100
        q.stem = T('<p>A § contains only §, § and §. The table shows the percentages by mass of §, § and § in each ingredient.</p>', thing, *items, u1, u2, u3)
        q.stem += table(['', *items], *[[w] + [f'${q.g(f"m{i}{j}", M[i, j])}\\%$' for j in range(3)] for i, w in enumerate((u1, u2, u3))])
        q.stem += T('<p>One bag of the § contains $§$ g of §, $§$ g of § and $§$ g of §.</p>', thing, q.g('b0', rhs[0], dstr(rhs[0])), u1, q.g('b1', rhs[1], dstr(rhs[1])), u2, q.g('b2', rhs[2], dstr(rhs[2])), u3)
        P = q.part(T('<p>Let $x$, $y$ and $z$ be the masses, in grams, of §, § and § in one bag. Write down three equations in $x$, $y$ and $z$.</p>', *items), 2).proof()
        eq = lambda i: lin([(sp.Symbol(dstr(R(M[i, j], 100))), v) for j, v in enumerate('xyz')]) + '=' + dstr(rhs[i])
        P.step(rf'${eq(0)}$', 'A1').step(f'${eq(1)}$ and ${eq(2)}$', 'A1').note('Each row of the table gives one equation. Change the percentages to decimals.')
        P = q.part('<p>Find the mass of each ingredient in one bag.</p>', 3).ans('tuple', tuple(z), rf'x={z[0]},\;y={z[1]},\;z={z[2]}', names=('x', 'y', 'z')).step('attempt to solve the system', '(M1)').step(rf'$x={z[0]},\;y={z[1]},\;z={z[2]}$', 'A2').step('<i>Award <b>A1</b> if only one or two of the values are correct.</i>').note('Type the three equations into the equation solver.', 'Equations → Add equation → system with 3 unknowns.')
        w = 100*max(z)/sum(z)
        nm = items[z.index(max(z))]
        P = q.part(T('<p>Find the percentage of the total mass of the bag that is §.</p>', nm), 2).ans('value', F_(w), sf3(F_(w)) + r'\%', sf=True).step(rf'$\frac{{{max(z)}}}{{{sum(z)}}}\times100$', '(M1)').step(f'$={approx(F_(w), chr(92)+"%")}$', 'A1').note('Divide by the total mass of the three ingredients.')
    elif route == 'circle':
        cx, cy = r.nz(-6, 7), r.nz(-6, 7)
        rad2, pts = r.choice([(25, [(3, 4), (4, 3), (5, 0), (0, 5)]), (50, [(1, 7), (7, 1), (5, 5)]), (65, [(1, 8), (8, 1), (4, 7), (7, 4)]), (85, [(2, 9), (9, 2), (6, 7), (7, 6)]), (100, [(6, 8), (8, 6), (10, 0), (0, 10)])])
        P3 = []
        while len(P3) < 3:
            a, b = r.choice(pts)
            p = (cx + a*r.choice([1, -1]), cy + b*r.choice([1, -1]))
            if p not in P3:
                P3.append(p)
        need(all(any(c) for c in P3))
        (x1, y1), (x2, y2), (x3, y3) = P3
        need((x2-x1)*(y3-y1) != (x3-x1)*(y2-y1) and all((P3[i][0]-cx)*(P3[j][0]-cx) + (P3[i][1]-cy)*(P3[j][1]-cy) != -rad2 for i in range(3) for j in range(i)))
        a, b, c = -2*cx, -2*cy, cx*cx + cy*cy - rad2
        need(c != 0)
        co = lambda p: rf'({p[0]},\,{p[1]})'
        what = r.choice(['Three wind turbines', 'Three radio masts', 'Three trees', 'Three lamps'])
        q.stem = T(r'<p>§ are at the points $A§$, $B§$ and $C§$, where one unit is $§$ metres. A circular path passes through all three points. Its equation has the form $x^2+y^2+ax+by+c=0$, where $a,\,b,\,c\in\mathbb{R}$.</p>', what, *[q.g(w, p, co(p)) for w, p in zip('ABC', P3)], q.g('u', r.choice([10, 20, 50])))
        U = q.given['u']
        P = q.part('<p>Find the value of $a$, the value of $b$ and the value of $c$.</p>', 4).ans('tuple', (a, b, c), rf'a={a},\;b={b},\;c={c}', names=('a', 'b', 'c'))
        eq = lambda p: f'{lin([(p[0], "a"), (p[1], "b"), (1, "c")])}={-(p[0]**2 + p[1]**2)}'
        P.step('substitutes the coordinates of a point into the equation', '(M1)').step(f'${eq(P3[0])}$, &nbsp; ${eq(P3[1])}$, &nbsp; ${eq(P3[2])}$', 'A1', *[(a*p[0]+b*p[1]+c, -(p[0]**2+p[1]**2)) for p in P3]).step(f'${P.answers[0].tex}$', 'A2').step('<i>Award <b>A1</b> if only one or two of the values are correct.</i>').note('Each point gives one linear equation in a, b and c. Move the squares to the other side.', 'Equations → system with 3 unknowns.')
        P = q.part(r'<p>By writing the equation in the form $(x-h)^2+(y-k)^2=r^2$, find the coordinates of the centre of the circle.</p>'.replace('^2', '^{' + S('2') + '}'), 2).ans('tuple', (cx, cy), co((cx, cy))).step('attempt to complete the square for $x$ or for $y$', 'M1').step(f'centre ${co((cx, cy))}$', 'A1').slip((-cx, -cy), 'Check the signs: (x − h) is zero when x = h.').note('Complete the square in x and in y separately.')
        L = 2*mp.pi*mp.sqrt(rad2)*U
        P = q.part('<p>Find the length of the path, in metres.</p>', 2).ans('value', L, sf=True, band=2*mp.pi*back(mp.sqrt(rad2))*U).step(rf'radius $\sqrt{{{rad2}}}$ units' if not math.isqrt(rad2)**2 == rad2 else f'radius ${math.isqrt(rad2)}$ units', '(A1)').step(f'${approx(L)}$ (m)', 'A1').slip(L/U, 'This is in map units. Change it to metres.').note('Find the radius from the completed square, use the circumference, and change to metres.')
    else:
        h, m, d = r.int(1, 9), r.int(0, 9), r.int(1, 9)
        need(h != d)
        N, s = 100*h+10*m+d, h+m+d
        mul = r.choice([(2, 'twice'), (3, 'three times')])
        diff = r.nz(-8, 8)
        e = m - mul[0]*d
        need(1 <= abs(e) <= 9)
        rev = 100*d+10*m+h
        need(rev != N)
        big = 'greater' if N > rev else 'less'
        more = 'more' if e > 0 else 'less'
        q.stem = T('<p>A positive integer has three digits. The hundreds digit is $x$, the tens digit is $y$ and the units digit is $z$. The sum of the digits is $§$. The tens digit is $§$ § than § the units digit. The integer is $§$ § than the integer formed when its digits are written in reverse order.</p>', q.g('s', s), q.g('e', abs(e)), more, mul[1], q.g('D', abs(N-rev)), big)
        P = q.part(T('<p>Show that $x-z=§$.</p>', q.g('w', h-d)), 2).proof().step(f'$100x+10y+z-\\left(100z+10y+x\\right)={N-rev}$', 'M1', (N-rev, 99*(h-d))).step(f'$99x-99z={N-rev}$', 'A1').step(f'$x-z={h-d}$', 'AG').note('Write each integer with place values: 100, 10 and 1.')
        P = q.part('<p>Write down two more equations in $x$, $y$ and $z$.</p>', 2).proof().step(f'$x+y+z={s}$', 'A1').step(f'$y={mul[0]}z{signed(e)}$', 'A1').note('Turn each sentence into one equation.')
        P = q.part('<p>Find the integer.</p>', 3).ans('value', sp.Integer(N)).step('attempt to solve the system of three equations', '(M1)').step(f'$x={h},\\;y={m},\\;z={d}$', 'A1').step(f'the integer is ${N}$', 'A1').note('Solve for the digits and put them back in order.', 'Equations → system with 3 unknowns.')


@family('alg.counting_calc', 'Counting and probability', {'choosing_team': ['AHL1.10', 'SL4.5'], 'codes': ['AHL1.10', 'SL4.5', 'SL4.6'], 'seats': ['AHL1.10', 'SL4.11']}, (2,), 'A', {'choosing_team': 3, 'codes': 3, 'seats': 4}, points='')
def counting_calc(q, r, route):
    C_ = sp.binomial
    if route == 'choosing_team':
        g1, g2, team = r.choice([('teachers', 'students', 'committee'), ('defenders', 'attackers', 'squad'), ('singers', 'dancers', 'group'), ('doctors', 'nurses', 'medical team'), ('chemists', 'physicists', 'research group')])
        a, b, m = r.int(5, 10), r.int(5, 12), r.int(4, 7)
        lo = r.int(2, 3)
        need(m < min(a+b-3, 9) and lo < m-1 and a >= lo)
        tot = C_(a+b, m)
        q.stem = T('<p>A § of $§$ people is chosen at random from $§$ § and $§$ §.</p>', team, q.g('m', m), q.g('a', a), g1, q.g('b', b), g2)
        P = q.part(T('<p>Find the number of different ways in which the § can be chosen.</p>', team), 1).ans('value', tot, TH(tot)).step(rf'$\binom{{{a+b}}}{{{m}}}={TH(tot)}$', 'A1').note('The order does not matter, so use a combination.')
        w = sum(C_(a, i)*C_(b, m-i) for i in range(lo, m+1) if m-i <= b)
        p = F_(R(w, tot))
        P = q.part(T('<p>Find the probability that the § contains at least $§$ §.</p>', team, q.g('lo', lo), g1), 3).ans('value', p, sf=True)
        P.step('attempt to consider all the possible numbers, or the complement', '(M1)').step(f'${TH(w)}$ ways', '(A1)').step(f'${approx(p)}$', 'A1').slip(F_(R(w - C_(a, lo)*C_(b, m-lo), tot)), 'At least includes the number itself.').note('Add the cases, or subtract the few cases that do not fit from the total.')
        w2 = tot - C_(a+b-2, m-2)
        P = q.part(T('<p>One of the § and one of the § refuse to be in the § together. Find the number of ways in which the § can now be chosen.</p>', g1, g2, team, team), 3).ans('value', w2, TH(w2))
        P.step(rf'number of ways with both of them: $\binom{{{a+b-2}}}{{{m-2}}}={TH(C_(a+b-2, m-2))}$', '(M1)(A1)', (C_(a+b-2, m-2), tot-w2)).step(f'${TH(tot)}-{TH(C_(a+b-2, m-2))}={TH(w2)}$', 'A1', (tot - C_(a+b-2, m-2), w2)).slip(C_(a+b-2, m), 'This removes both people completely. One of them may still be chosen.').note('Count the ways that are not allowed, with both people in, and subtract.')
    elif route == 'codes':
        L, Dg = r.int(5, 8), r.int(5, 9)
        a, b = r.int(2, 3), r.int(2, 4)
        need(a <= L and b < Dg)
        letters = 'ABCDEFGH'[:L]
        q.stem = T('<p>A code has $§$ different letters followed by $§$ different digits. The letters are chosen from the first $§$ letters of the alphabet. The digits are chosen from $1$ to $§$.</p>', q.g('a', a), q.g('b', b), q.g('L', L), q.g('Dg', Dg))
        tot = sp.ff(L, a)*sp.ff(Dg, b)
        pt = r'\times '.join(str(L-i) for i in range(a)) + r'\times ' + r'\times '.join(str(Dg-i) for i in range(b))
        P = q.part('<p>Find the number of different codes.</p>', 2).ans('value', tot, TH(tot)).step(f'${pt}$', '(M1)').step(f'$={TH(tot)}$', 'A1').slip(C_(L, a)*C_(Dg, b), 'A code changes when its symbols change places, so the order matters.').note('Fill the places one by one. Each choice leaves one symbol fewer.')
        ev = Dg//2
        w = sp.ff(L, a)*ev*sp.ff(Dg-1, b-1)
        need(ev >= 2)
        P = q.part('<p>Find the number of codes that end in an even digit.</p>', 2).ans('value', w, TH(w)).step(f'there are ${ev}$ choices for the last digit, and then the other places are filled', '(M1)').step(f'${TH(w)}$', 'A1', (w, sp.ff(L, a)*ev*sp.ff(Dg-1, b-1))).note('Fill the place with the condition first.')
        w3 = sp.ff(L-1, a)*sp.ff(Dg-1, b)
        p3 = F_(1 - R(w3, tot))
        P = q.part(T('<p>One of the codes is chosen at random. Find the probability that it contains the letter A or the digit $§$, or both.</p>', q.g('one', 1)), 3).ans('value', p3, sf=True)
        P.step('attempt to use the complement: codes with neither of them', '(M1)').step(f'${TH(w3)}$ codes', '(A1)').step(f'$1-\\frac{{{TH(w3)}}}{{{TH(tot)}}}={approx(p3)}$', 'A1', (1-R(w3, tot), p3)).note('The opposite of “at least one of them” is “neither of them”, and that is easier to count.')
    else:
        nn, g_ = r.int(7, 10), r.int(3, 4)
        who, sub_ = r.choice([('friends', 'cousins'), ('students', 'members of the chess club'), ('musicians', 'violinists'), ('tourists', 'children')])
        N = sp.factorial(nn)
        q.stem = T('<p>A group of $§$ § sit down in a row of $§$ chairs at random. Exactly $§$ of them are §.</p>', q.g('nn', nn), who, q.g('nn', nn), q.g('g', g_), sub_)
        P = q.part(T('<p>Find the number of different orders in which the § can sit.</p>', who), 1).ans('value', N, TH(N)).step(f'${nn}!={TH(N)}$', 'A1').note('Everyone is different and every chair is used.')
        w = sp.factorial(nn-g_+1)*sp.factorial(g_)
        p = F_(R(w, N))
        P = q.part(T('<p>Find the probability that the $§$ § all sit next to each other.</p>', q.g('g', g_), sub_), 3).ans('value', p, sf=True).step(rf'treats the ${g_}$ {sub_} as one block: ${nn-g_+1}!\times{g_}!$', 'M1A1', (sp.factorial(nn-g_+1)*sp.factorial(g_), w)).step(f'$={TH(w)}$ orders, so the probability is ${approx(p)}$', 'A1').slip(F_(R(sp.factorial(nn-g_+1), N)), 'The people inside the block can also change places.').note('Move the block as if it were one person. Then arrange the people inside it.')
        w2 = sp.factorial(nn-g_)*sp.ff(nn-g_+1, g_)
        p2 = F_(R(w2, N))
        P = q.part(T('<p>Find the probability that no two of the § sit next to each other.</p>', sub_), 3).ans('value', p2, sf=True).step(f'arranges the other ${nn-g_}$ people in ${nn-g_}!$ ways, and this leaves ${nn-g_+1}$ gaps', 'M1').step(f'${TH(w2)}$ orders', 'A1', (sp.factorial(nn-g_)*sp.ff(nn-g_+1, g_), w2)).step(f'${approx(p2)}$', 'A1').slip(1-p, 'The opposite of “all together” includes orders with some of them together.').note('Seat the others first. Then put each of these people in a different gap, including the two ends.')


@family('func.polynomials_calc', 'Polynomial equations with technology', {'quartic_sums': ['AHL2.12', 'SL2.10'], 'complex_roots': ['AHL1.14', 'AHL2.12', 'AHL1.12'], 'box': ['AHL2.12', 'SL2.10', 'SL3.1']}, (2,), 'A', {'quartic_sums': 3, 'complex_roots': 4, 'box': 2}, points='')
def polynomials_calc(q, r, route):
    if route == 'quartic_sums':
        a = r.int(1, 4)
        rt = [r.nz(-5, 6) for _ in range(3)]
        need(len(set(rt)) == 3)
        m = r.int(2, 4)
        last = R(r.nz(-9, 9), r.int(2, 5))
        need(last.q > 1 and a % last.q == 0 or a == 1)
        co = [a, r.nz(-9, 9), r.nz(-20, 20), r.nz(-30, 30), r.nz(-40, 40)]
        s, p = -R(co[1], co[0]), R(co[4], co[0])
        pt = lin([(c, 'x^4 x^3 x^2 x'.split()[i] if i < 4 else '') for i, c in enumerate(co)])
        z = mp.polyroots([mp.mpf(c) for c in co], maxsteps=200, extraprec=200)
        re = sorted(mp.re(v) for v in z if abs(mp.im(v)) < 1e-15)
        need(len(re) == 2 and re[1]-re[0] > .3 and all(abs(v) > .05 and abs(v - mp.nint(v)) > .02 for v in re))
        q.stem = T('<p>The equation $§=0$ has two real roots and two complex roots.</p>', q.g('Q', sum(c*x**(4-i) for i, c in enumerate(co)), pt))
        P = q.part('<p>Write down the sum and the product of all four roots.</p>', 2).ans('tuple', (s, p), rf'\text{{sum}}={tx(s)},\;\text{{product}}={tx(p)}', names=('sum', 'product')).step(rf'$\text{{sum}}={tx(s)},\;\text{{product}}={tx(p)}$', 'A1A1').note('Use the formulae for a polynomial of degree 4. For an even degree the product has no change of sign.')
        P = q.part('<p>Find the two real roots.</p>', 2).ans('set', re, rf'x={sf3(re[0])},\;x={sf3(re[1])}', sf=True).step(f'$x={sf3(re[0])},\\;x={sf3(re[1])}$ &nbsp; $({dots(re[0])},\\;{dots(re[1])})$', 'A1A1').note('Draw the graph, or use the polynomial solver.', 'Equations → polynomial of degree 4, or Grapher → Calculate → Zeros.')
        c0 = next(v for v in z if mp.im(v) > 1e-15)
        s2, p2 = 2*mp.re(c0), abs(c0)**2
        need(abs(s2) > .1)
        P = q.part(r'<p>Hence find the sum and the product of the two complex roots.</p>', 3).ans('tuple', (s2, p2), rf'\text{{sum}}={sf3(s2)},\;\text{{product}}={sf3(p2)}', names=('sum', 'product'), sf=True, band=(F_(s) - back(re[0]) - back(re[1]), F_(p)/(back(re[0])*back(re[1]))))
        P.step('attempt to remove the real roots from the sum or from the product', '(M1)').step(f'${tx(s)}-\\left({dots(re[0])}\\right)-\\left({dots(re[1])}\\right)$ and $\\frac{{{tx(p)}}}{{{dots(re[0])}\\times {br(dots(re[1]))}}}$', '(A1)').step(f'${P.answers[0].tex}$', 'A1').note('Subtract the real roots from the total sum, and divide the total product by them.')
    elif route == 'complex_roots':
        a, b = r.nz(-4, 4), r.int(1, 5)
        c, d = r.int(1, 7), r.int(2, 11)
        need(c*c < 4*d*1 + 60)
        k1, k2 = r.nz(-6, 6), r.nz(-12, 12)
        disc = k1*k1 - 4*k2
        need(disc > 0 and math.isqrt(disc)**2 != disc)
        A = sp.Poly(sp.expand((x**2 - 2*a*x + a*a + b*b)*(x**2 + k1*x + k2)), x).all_coeffs()
        need(all(v != 0 for v in A) and max(map(abs, A)) < 400)
        zv = a + b*sp.I
        zt = lin([(a, ''), (b, r'\mathrm{i}')])
        pt = lin([(v, 'z^4 z^3 z^2 z'.split()[i] if i < 4 else '') for i, v in enumerate(A)])
        Z = sp.Symbol('z')
        q.stem = T(r'<p>One root of the equation $§=0$, where $z\in\mathbb{C}$, is $§$.</p>', q.g('Q', sum(v*Z**(4-i) for i, v in enumerate(A)), pt), q.g('w', zv, zt))
        P = q.part('<p>Write down another complex root of the equation, and give a reason for your answer.</p>', 2).ans('value', sp.conjugate(zv), lin([(a, ''), (-b, r'\mathrm{i}')])).step(f'${lin([(a, ""), (-b, chr(92)+"mathrm{i}")])}$', 'A1').step('all the coefficients are real, so complex roots come in conjugate pairs', 'R1').note('Complex roots of a polynomial with real coefficients come in conjugate pairs.')
        qd = lin([(1, 'z^2'), (-2*a, 'z'), (a*a+b*b, '')])
        P = q.part('<p>Find a quadratic factor with real coefficients that has these two roots.</p>', 2).ans('expr', Z**2 - 2*a*Z + a*a + b*b, qd).step(f'sum ${2*a}$ and product ${a*a+b*b}$', '(M1)').step(f'${qd}$', 'A1').note('Use the sum and the product of the two conjugate roots.')
        re = sorted((-k1 + s_*mp.sqrt(disc))/2 for s_ in (1, -1))
        need(all(abs(v) > .05 for v in re))
        P = q.part('<p>Find the other two roots of the equation.</p>', 3).ans('set', re, rf'z={sf3(re[0])},\;z={sf3(re[1])}', sf=True).step(f'the other factor is ${lin([(1, "z^2"), (k1, "z"), (k2, "")])}$', 'M1A1').step(f'$z={sf3(re[0])},\\;z={sf3(re[1])}$ &nbsp; $({dots(re[0])},\\;{dots(re[1])})$', 'A1').note('Compare the first and last coefficients to get the other factor, or draw the graph for its real zeros.', 'Grapher → Calculate → Zeros.')
    else:
        L, W, H = r.int(3, 9), r.int(3, 9), r.int(3, 12)
        need(len({L, W, H}) == 3)
        V0 = L*W*H
        pc = r.choice([25, 40, 50, 60, 75, 80, 100])
        V1 = R(V0*(100+pc), 100)
        f = lambda s: (L+s)*(W+s)*(H+s)
        xx = root(lambda s: f(s) - F_(V1), 0, 12)
        need(abs(xx - mp.nint(xx)) > .02)
        what = r.choice(['storage box', 'fish tank', 'cereal box', 'crate'])
        poly = sp.Poly(sp.expand((x+L)*(x+W)*(x+H)), x).all_coeffs()
        u = r.choice(['dm', 'cm']) if what != 'crate' else 'dm'
        q.stem = T('<p>A § in the shape of a cuboid has edges of length $§$ §, $§$ § and $§$ §. A larger § is made by increasing every edge by $x$ §.</p>', what, q.g('L', L), u, q.g('W', W), u, q.g('H', H), u, what, u)
        ex = lin([(1, 'x^3'), (poly[1], 'x^2'), (poly[2], 'x'), (poly[3], '')])
        P = q.part('<p>Find an expression for the volume of the larger ' + what + ' as a polynomial in $x$.</p>', 2).ans('expr', sum(c*x**(3-i) for i, c in enumerate(poly)), ex).step(f'${br(f"x+{L}")}{br(f"x+{W}")}{br(f"x+{H}")}$', '(M1)').step(f'$={ex}$', 'A1').note('Multiply the three new edges and expand.')
        P = q.part(T(r'<p>The volume of the larger § is $§\%$ greater than the volume of the original. Find the value of $x$.</p>', what, q.g('pc', pc)), 3).ans('value', xx, f'x={sf3(xx)}', sf=True)
        P.step(f'volume ${dstr(V1)}$', '(A1)', (V0*(1+R(pc, 100)), V1)).step(f'attempt to solve ${ex}={dstr(V1)}$', '(M1)').step(f'$x={approx(xx)}$', 'A1').note('Find the new volume first. Then solve the cubic with technology.', 'Equations → polynomial of degree 3, or Grapher → Intersection.')
        sa = lambda s: 2*((L+s)*(W+s) + (L+s)*(H+s) + (W+s)*(H+s))
        pi_ = 100*(sa(xx)/sa(0) - 1)
        P = q.part(T('<p>Find the percentage increase in the surface area.</p>'), 3).ans('value', pi_, sf3(pi_) + r'\%', sf=True, band=100*(sa(back(xx))/sa(0) - 1)).step('attempt to find a surface area', '(M1)').step(f'${sa(0)}$ and ${dots(sa(xx))}$', '(A1)').step(f'${approx(pi_, chr(92)+"%")}$', 'A1').note('Compare the new surface area with the original one, and keep the unrounded x.')


@family('func.inequalities_calc', 'Inequalities solved with a graph', {'modulus_curve': ['AHL2.15', 'AHL2.16', 'SL2.10'], 'profit': ['AHL2.15', 'SL2.10', 'SL2.3'], 'growth': ['AHL2.15', 'SL2.9', 'SL2.10']}, (2,), 'A', {'modulus_curve': 4, 'profit': 2, 'growth': 3}, points='')
def inequalities_calc(q, r, route):
    if route == 'modulus_curve':
        a, b, c = r.int(1, 3), r.nz(-5, 5), r.nz(-9, 5)
        m, d = R(r.nz(-4, 4), r.choice([1, 2])), r.int(1, 7)
        f = a*x**2 + b*x + c
        g = m*x + d
        need(b*b - 4*a*c > 0)
        fl = lam(sp.Abs(f) - g)
        z = zeros(fl, -14, 14, 400)
        gv = [abs(fl(mp.mpf(i)/20)) for i in range(-280, 281)]
        need(all(gv[i] > .2 or min(abs(v - mp.mpf(i-280)/20) for v in z) < .2 for i in range(1, 560) if z and gv[i] <= gv[i-1] and gv[i] <= gv[i+1]))
        need(len(z) in (2, 4) and all(abs(z[i+1]-z[i]) > .25 for i in range(len(z)-1)) and all(abs(v) > .05 for v in z))
        ft, gt = lin([(a, 'x^2'), (b, 'x'), (c, '')]), lin([(m, 'x'), (d, '')])
        q.stem = T(r'<p>Let $f(x)=|§|$ and $g(x)=§$, for $x\in\mathbb{R}$.</p>', q.g('f', f, ft), q.g('g', g, gt))
        nz = {2: 'two', 4: 'four'}[len(z)]
        P = q.part(T(f'<p>Find the $x$-coordinates of the {nz} points where the graphs of $f$ and $g$ intersect.</p>'), len(z)//2 + 1)
        zt = r',\;'.join(f'x={sf3(v)}' for v in z)
        P.ans('set', z, zt, sf=True).step('attempt to draw both graphs or to solve $f(x)=g(x)$', '(M1)').step(f'${zt}$', f'A{len(z)//2}').note('Draw both graphs and use the intersection tool for every crossing point.', 'Grapher → abs(…) from the toolbox → Calculate → Intersection.')
        up = [(-sp.oo, z[0]), (z[-1], sp.oo)] if len(z) == 2 else None
        reg = [(z[i], z[i+1]) for i in range(0, len(z), 2)]
        rt = r'\;\text{or}\;'.join(f'{sf3(u)}{LT}x{LT}{sf3(v)}' for u, v in reg)
        P = q.part('<p>Hence solve the inequality $f(x)&lt;g(x)$.</p>', 2).ans('region', reg, rt, sf=True).step('recognises where the graph of $f$ is below the graph of $g$', '(M1)').step(f'${rt}$', 'A1').note('Look for the parts where the modulus graph is under the line. Between two crossings the order does not change.')
        N = sum(1 for i in range(-30, 31) if fl(mp.mpf(i)) < 0)
        need(N >= 2 and all(abs(v - mp.nint(v)) > .01 for v in z))
        P = q.part('<p>Find the number of integers that satisfy this inequality.</p>', 1).ans('value', sp.Integer(N)).step(f'${N}$', 'A1').note('List the integers inside your intervals.')
    elif route == 'profit':
        a, b, c, d = R(r.int(1, 6), 100), R(r.int(10, 60), 100), r.int(12, 45), r.int(60, 400)
        a = R(r.int(2, 12), 1000)
        Pf = -a*x**3 + b*x**2 + c*x - d
        pl = lam(Pf)
        need(pl(200) < 0)
        z = zeros(pl, 0, 200, 400)
        need(len(z) == 2 and z[0] > 2 and z[1] - z[0] > 15)
        dl = lam(sp.diff(Pf, x))
        xm = root(dl, 1, 200)
        what, item = r.choice([('A company makes and sells', 'lamps'), ('A workshop makes and sells', 'chairs'), ('A bakery makes and sells', 'cakes'), ('A studio makes and sells', 'vases')])
        pt = lin([(sp.Symbol('-' + dstr(a)) if False else -a, 'x^3')]) if False else f'-{dstr(a)}x^3+{dstr(b)}x^2+{c}x-{d}'
        q.stem = T(r'<p>§ $x$ § each week. The weekly profit, in euros, is modelled by $P(x)=§$, for $0\leq x\leq§$.</p>', what, item, q.g('P', Pf, pt), q.g('X', 200))
        lo, hi = int(mp.ceil(z[0])), int(mp.floor(z[1]))
        P = q.part(T('<p>Find the set of values of $x$ for which the model gives a positive profit.</p>'), 3).ans('interval', (z[0], z[1]), f'{sf3(z[0])}{LT}x{LT}{sf3(z[1])}', sf=True).step('attempt to solve $P(x)=0$', '(M1)').step(f'${dots(z[0])}$ and ${dots(z[1])}$', '(A1)').step(f'${sf3(z[0])}{LT}x{LT}{sf3(z[1])}$', 'A1').note('Find where the graph crosses the axis, and see where it is above.', 'Grapher → Calculate → Zeros.')
        P = q.part(T('<p>Write down the least number of § that must be sold in a week to make a profit.</p>', item), 1).ans('value', sp.Integer(lo)).step(f'${lo}$', 'A1').slip(sp.Integer(lo-1), 'This number still gives a loss. Round up.').note('Only whole numbers are possible, so round up from the lower boundary.')
        i1, i2 = int(mp.floor(xm)), int(mp.ceil(xm))
        best = i1 if pl(i1) >= pl(i2) else i2
        need(abs(pl(i1) - pl(i2)) > 1e-3)
        P = q.part(T('<p>Find the number of § that gives the greatest weekly profit, and find this profit.</p>', item), 3).ans('tuple', (sp.Integer(best), pl(best)), f'x={best},\\;P={sf3(pl(best))}', names=('number', 'profit'), sf=True).step(f'maximum of the graph at $x={dots(xm)}$', '(M1)').step(f'compares $P({i1})={dots(pl(i1))}$ and $P({i2})={dots(pl(i2))}$', '(A1)').step(f'$x={best},\\;P={sf3(pl(best))}$', 'A1').note('The number sold is an integer. Test the integers on both sides of the maximum.', 'Grapher → Calculate → Maximum.')
    else:
        a, b, p1 = r.int(20, 80), r.int(2, 15), R(r.int(8, 28), 100)
        A, B = r.int(2, 12)*10, r.int(1, 9)*10
        k1 = R(r.int(5, 30), 100)
        s1 = r.int(5, 30)
        L, Rr = B*sp.exp(k1*t), A + s1*t
        need(A > B)
        f = lam(L - Rr, t)
        T0 = root(f, 0, 60)
        need(3 < T0 < 30 and abs(T0-mp.nint(T0)) > .02)
        c1, c2 = r.choice([('bacteria', 'cells'), ('fish', 'fish'), ('insects', 'insects'), ('followers', 'followers')])
        nm = {'bacteria': ('The number of bacteria in dish A', 'the number in dish B', 'hours'), 'fish': ('The number of fish in lake A', 'the number in lake B', 'months'), 'insects': ('The number of insects in colony A', 'the number in colony B', 'days'), 'followers': ('The number of followers of singer A', 'the number of followers of singer B', 'weeks')}[c1]
        q.stem = T(r'<p>§ after $t$ § is modelled by $A(t)=§$, and § is modelled by $B(t)=§$, for $t\geq0$.</p>', nm[0], nm[2], q.g('L', L, rf'{B}\mathrm{{e}}^{{{dstr(k1)}t}}'), nm[1], q.g('Rr', Rr, f'{A}+{s1}t'))
        P = q.part('<p>Find the set of values of $t$ for which $A(t)&gt;B(t)$.</p>', 2).ans('region', [(T0, sp.oo)], f't{GT}{sf3(T0)}', sf=True).step('attempt to solve $A(t)=B(t)$', '(M1)').step(f'$t{GT}{approx(T0)}$', 'A1').note('Find where the graphs cross, and check which one is higher afterwards.', 'Grapher → Calculate → Intersection.')
        g = lam(sp.diff(Rr - L, t), t)
        tm = mp.log(mp.mpf(s1)/(B*F_(k1)))/F_(k1)
        need(.5 < tm < T0-1)
        mx = -f(tm)
        P = q.part(T('<p>Find the greatest value of $B(t)-A(t)$ for $t\\geq0$.</p>'), 3).ans('value', mx, sf=True).step('attempt to find the maximum of $B(t)-A(t)$', '(M1)').step(f'$t={dots(tm)}$', '(A1)', (B*F_(k1)*mp.exp(F_(k1)*tm), s1)).step(f'greatest difference ${approx(mx)}$', 'A1').note('Draw the graph of the difference and find its maximum.', 'Grapher → B(t) − A(t) → Calculate → Maximum.')
        m = r.choice([2, 3])
        T1 = root(lam(L - m*Rr, t), T0, 90)
        P = q.part(T('<p>Find the value of $t$ when $A(t)$ is § as large as $B(t)$.</p>', {2: 'twice', 3: 'three times'}[m]), 2).ans('value', T1, f't={sf3(T1)}', sf=True).step(f'attempt to solve $A(t)={m}B(t)$', '(M1)').step(f'$t={approx(T1)}$', 'A1').slip(root(lam(m*L - Rr, t), 0, T0) if lam(m*L-Rr, t)(0) < 0 else T0*7, 'You multiplied the wrong function. A is the larger one here.').note('Write the sentence as an equation. The larger quantity stands alone.')


@family('trig.triangles_calc', 'Triangles and quadrilaterals', {'quadrilateral': ['SL3.2', 'SL3.3'], 'sides_from_area': ['SL3.2', 'SL2.10'], 'tetrahedron': ['SL3.2', 'SL3.1', 'SL3.3']}, (2,), 'A', {'quadrilateral': 3, 'sides_from_area': 3, 'tetrahedron': 4}, points='ABCDPQRST')
def triangles_calc(q, r, route):
    if route == 'quadrilateral':
        a, b, B = r.int(6, 20), r.int(6, 20), r.int(65, 125)
        ac = mp.sqrt(a*a + b*b - 2*a*b*mp.cos(deg(B)))
        c = r.int(5, 22)
        d = r.int(5, 22)
        need(abs(c-d) + 1.5 < ac < c + d - 1.5 and len({a, b, c, d}) == 4)
        cd = (c*c + d*d - ac*ac)/(2*c*d)
        Dn = D(mp.acos(cd))
        need(40 < Dn < 140)
        A = (0.0, 0.0)
        th = float(mp.acos((a*a + ac*ac - b*b)/(2*a*ac)))
        Cc = (float(ac), 0.0)
        Bp = (a*math.cos(th), a*math.sin(th))
        ph = float(mp.acos((d*d + ac*ac - c*c)/(2*d*ac)))
        Dp = (d*math.cos(ph), -d*math.sin(ph))
        need(th + ph < 2.8 and th+ph > .5)
        need(float(mp.acos((b*b + ac*ac - a*a)/(2*b*ac)) + mp.acos((c*c + ac*ac - d*d)/(2*c*ac))) < 2.8)
        what = r.choice(['A field', 'A garden', 'A park', 'A piece of land'])
        q.stem = T(r'<p>§ has the shape of the quadrilateral $ABCD$, with $AB=§$ m, $BC=§$ m, $CD=§$ m, $DA=§$ m and $A\hat{B}C=§^\circ$.</p>', what, q.g('a', a), q.g('b', b), q.g('c', c), q.g('d', d), q.g('B', B))
        g = Plane(300, 230).seg(A, Bp).seg(Bp, Cc).seg(Cc, Dp).seg(Dp, A).seg(A, Cc, True)
        g.mid(A, Bp, str(a)).mid(Bp, Cc, str(b)).mid(Cc, Dp, str(c)).mid(Dp, A, str(d)).text(A, 'A', -12).text(Bp, 'B', 0, -14).text(Cc, 'C', 12).text(Dp, 'D', 0, 14).angle(Bp, A, Cc, f'{B}°', 18, 1.9)
        q.figure = g.svg()
        q.stem += '{FIG}'
        P = q.part('<p>Find the length of $AC$.</p>', 2).ans('value', ac, sf=True).step(rf'$\sqrt{{{a}^2+{b}^2-2\times{a}\times{b}\cos {B}^\circ}}$', '(M1)').step(f'$AC={approx(ac)}$ (m)', 'A1').note('Two sides and the angle between them: use the cosine rule.', 'Settings → Angle measure → Degrees.')
        acb = back(ac)
        P = q.part(r'<p>Find the size of $A\hat{D}C$.</p>', 2).ans('value', Dn, sf3(Dn) + r'^\circ', sf=True, band=D(mp.acos((c*c + d*d - acb*acb)/(2*c*d)))).step(rf'$\cos D=\frac{{{c}^2+{d}^2-{dots(ac)}^2}}{{2\times{c}\times{d}}}$', '(M1)').step(rf'${approx(Dn, chr(94)+chr(92)+"circ")}$', 'A1').note('You now know three sides of triangle ACD, so use the cosine rule for an angle.')
        ar = a*b*mp.sin(deg(B))/2 + c*d*mp.sin(deg(Dn))/2
        P = q.part('<p>Find the area of $ABCD$.</p>', 3).ans('value', ar, sf=True, band=a*b*mp.sin(deg(B))/2 + c*d*mp.sin(deg(back(Dn)))/2).step('attempt to find the area of one of the triangles', '(M1)').step(rf'$\frac{{1}}{{2}}\times{a}\times{b}\sin {B}^\circ+\frac{{1}}{{2}}\times{c}\times{d}\sin {dots(Dn)}^\circ$', '(A1)').step(rf'${approx(ar)}$ (m$^2$)', 'A1').note('Split the shape along AC and add the areas of two triangles.')
    elif route == 'sides_from_area':
        a, ang = r.int(5, 14), r.int(35, 110)
        d = r.int(2, 7)
        xx = mp.mpf(r.int(50, 140))/10
        A = R(round(float((xx)*(xx+d)*mp.sin(deg(ang))/2)*2), 2)
        u = 2*F_(A)/mp.sin(deg(ang))
        X = (-d + mp.sqrt(d*d + 4*u))/2
        need(4 < X < 16 and abs(X-mp.nint(X)) > .02)
        q.stem = T(r'<p>In triangle $PQR$, $PQ=x$ cm, $PR=\left(x+§\right)$ cm and $Q\hat{P}R=§^\circ$. The area of the triangle is $§$ cm$§$.</p>', q.g('d', d), q.g('ang', ang), q.g('A', A, dstr(A)), '^{' + S('2') + '}')
        P = q.part('<p>Find the value of $x$.</p>', 3).ans('value', X, f'x={sf3(X)}', sf=True).step(rf'$\frac{{1}}{{2}}x\left(x+{d}\right)\sin {ang}^\circ={dstr(A)}$', 'M1A1', (X*(X+d)*mp.sin(deg(ang))/2, F_(A))).step(f'$x={approx(X)}$', 'A1').note('Use the area formula with two sides and the angle between them. Reject the negative solution.', 'Grapher → Intersection, or Equations.')
        qr = mp.sqrt(X*X + (X+d)**2 - 2*X*(X+d)*mp.cos(deg(ang)))
        Xb = back(X)
        P = q.part('<p>Find the perimeter of the triangle.</p>', 3).ans('value', X+X+d+qr, sf=True, band=2*Xb + d + mp.sqrt(Xb**2 + (Xb+d)**2 - 2*Xb*(Xb+d)*mp.cos(deg(ang)))).step('attempt to use the cosine rule to find $QR$', '(M1)').step(f'$QR={dots(qr)}$', '(A1)').step(f'perimeter ${approx(2*X+d+qr)}$ (cm)', 'A1').slip(qr, 'This is only the third side.').note('Find the third side with the cosine rule, then add all three sides.')
    else:
        pq, A, B, e = r.int(30, 120), r.int(35, 85), r.int(35, 85), r.int(12, 48)
        C = 180-A-B
        need(C >= 30 and A != B)
        pr = pq*mp.sin(deg(B))/mp.sin(deg(C))
        qr = pq*mp.sin(deg(A))/mp.sin(deg(C))
        h = pr*mp.tan(deg(e))
        need(h < 90)
        e2 = D(mp.atan(h/qr))
        what = r.choice(['mast', 'tower', 'chimney', 'flagpole']) if h < 40 else r.choice(['mast', 'tower', 'chimney'])
        q.stem = T(rf'<p>The points $P$, $Q$ and $R$ are on horizontal ground. A vertical {what}, $RT$, stands at $R$. It is given that $PQ=§$ m, $Q\hat{{P}}R=§^\circ$ and $P\hat{{Q}}R=§^\circ$. The angle of elevation of $T$ from $P$ is $§^\circ$.</p>', q.g('pq', pq), q.g('A', A), q.g('B', B), q.g('e', e))
        P = q.part('<p>Find the length of $PR$.</p>', 3).ans('value', pr, sf=True).step(rf'$P\hat{{R}}Q={C}^\circ$', '(A1)').step(rf'$\frac{{PR}}{{\sin {B}^\circ}}=\frac{{{pq}}}{{\sin {C}^\circ}}$', '(M1)').step(f'$PR={approx(pr)}$ (m)', 'A1').slip(qr, 'This is QR. The side PR is opposite the angle at Q.').note('Draw the triangle on the ground first. Then use the sine rule.', 'Settings → Angle measure → Degrees.')
        P = q.part(f'<p>Find the height of the {what}.</p>', 2).ans('value', h, sf=True, band=back(pr)*mp.tan(deg(e))).step(rf'$RT={dots(pr)}\times\tan {e}^\circ$', '(M1)').step(f'$={approx(h)}$ (m)', 'A1').note('Use the vertical right-angled triangle PRT.')
        P = q.part('<p>Find the angle of elevation of $T$ from $Q$.</p>', 3).ans('value', e2, sf3(e2) + r'^\circ', sf=True, band=D(mp.atan(back(h)/back(qr)))).step(f'$QR={dots(qr)}$', '(A1)', (pq*mp.sin(deg(A))/mp.sin(deg(C)), qr)).step(rf'$\tan\theta=\frac{{{dots(h)}}}{{{dots(qr)}}}$', '(M1)').step(rf'${approx(e2, chr(94)+chr(92)+"circ")}$', 'A1').note('Find QR in the ground triangle. Then use the vertical triangle QRT.')


@family('trig.fitted_models', 'Sine and cosine models from data', {'daylight': ['SL3.7', 'SL2.10'], 'spring': ['SL3.7', 'SL5.6', 'SL2.10'], 'two_waves': ['SL3.7', 'SL3.8', 'SL2.10']}, (2,), 'A', {'daylight': 3, 'spring': 3, 'two_waves': 4}, points='')
def fitted_trig(q, r, route):
    if route == 'daylight':
        hi, lo = R(r.int(145, 180), 10), R(r.int(65, 95), 10)
        dm = r.int(165, 175)
        a, d = (hi-lo)/2, (hi+lo)/2
        place = r.choice(['a town', 'a city', 'a village', 'an airport'])
        dy = 365
        q.stem = T(r'<p>The number of hours of daylight, $h$, at § on day $t$ of the year is modelled by $h(t)=a\cos\left(b\left(t-c\right)\right)+d$, where $a,\,b,\,c,\,d&gt;0$, the angle is in radians, and $t=1$ is the first day of January. The model has a period of $§$ days. The greatest number of hours of daylight is $§$, on day $§$, and the least is $§$.</p>', place, q.g('T', dy), q.g('hi', hi, dstr(hi)), q.g('dm', dm), q.g('lo', lo, dstr(lo)))
        P = q.part('<p>Write down the value of $a$, the value of $c$ and the value of $d$.</p>', 3).ans('tuple', (F_(a), sp.Integer(dm), F_(d)), f'a={dstr(a)},\\;c={dm},\\;d={dstr(d)}', names=('a', 'c', 'd')).step(f'$a={dstr(a)},\\;c={dm},\\;d={dstr(d)}$', 'A1A1A1').slip((F_(hi-lo), sp.Integer(dm), F_(d)), 'The amplitude is half of the distance between the greatest and the least values.').note('a is half the difference and d is the average of the greatest and least values. A cosine graph starts at its maximum, so c is the day of the maximum.')
        P = q.part('<p>Find the value of $b$.</p>', 1).ans('value', 2*mp.pi/dy, f'b={sf3(2*mp.pi/dy)}', sf=True).step(rf'$\frac{{2\pi}}{{{dy}}}$, so $b={approx(2*mp.pi/dy)}$', 'A1').note('The period is 2π divided by b.')
        w = R(r.int(int(d*2)+1, int(hi*2)-2), 2)
        need(d + 1 < w < hi - R(1, 2))
        ln = mp.acos((F_(w)-F_(d))/F_(a))*dy/mp.pi
        t1, t2 = dm - ln/2, dm + ln/2
        n_ = int(mp.floor(t2) - mp.ceil(t1) + 1)
        need(min(abs(t1-mp.nint(t1)), abs(t2-mp.nint(t2))) > .08 and t1 > 2)
        P = q.part(T('<p>Find the number of days in the year with more than $§$ hours of daylight, according to the model.</p>', q.g('w', w, dstr(w))), 4).ans('value', sp.Integer(n_)).step(f'attempt to solve $h(t)={dstr(w)}$', '(M1)').step(f'$t={dots(t1)}$ and $t={dots(t2)}$', 'A1A1').step(f'days ${int(mp.ceil(t1))}$ to ${int(mp.floor(t2))}$, which is ${n_}$ days', 'A1').step(f'<i>Accept ${int(mp.nint(ln))}$ from subtracting the two values of $t$. Answers found with a rounded value of $b$ may differ by one or two days.</i>').note('Solve for both days. Then count the whole days between them, including the first and the last.', 'Grapher → add the horizontal line → Calculate → Intersection.')
    elif route == 'spring':
        hi, lo = r.int(28, 60), r.int(8, 22)
        need((hi-lo) % 2 == 0)
        Tm = R(r.int(6, 30), 10)
        a, d = R(hi-lo, 2), R(hi+lo, 2)
        b = 2*mp.pi/F_(Tm)
        q.stem = T(r'<p>A mass hangs on a spring and moves up and down. Its height above a table, $H$ cm, after $t$ seconds is modelled by $H(t)=a\cos(bt)+d$, where $a,\,b,\,d&gt;0$ and the angle is in radians. The mass is released at time $t=0$ from its greatest height, $§$ cm. It first reaches its least height, $§$ cm, after $§$ seconds.</p>', q.g('hi', hi), q.g('lo', lo), q.g('hf', Tm/2, dstr(Tm/2)))
        P = q.part('<p>Find the value of $a$, the value of $b$ and the value of $d$.</p>', 4).ans('tuple', (F_(a), b, F_(d)), f'a={dstr(a)},\\;b={sf3(b)},\\;d={dstr(d)}', names=('a', 'b', 'd'), sf=True).step(f'$a={dstr(a)}$ and $d={dstr(d)}$', 'A1A1').step(rf'period ${dstr(Tm)}$ seconds, so $b=\frac{{2\pi}}{{{dstr(Tm)}}}$', '(M1)').step(f'$a={dstr(a)},\\;b={sf3(b)},\\;d={dstr(d)}$ &nbsp; $(b={dots(b)})$', 'A1').slip((F_(a), 2*b, F_(d)), 'From the greatest height to the least height is only half of a period.').note('From the top to the bottom is half a period.')
        v = F_(a)*b
        P = q.part('<p>Find the greatest speed of the mass.</p>', 2).ans('value', v, sf=True, band=F_(a)*back(b)).step(f"attempt to find the greatest value of $\\left|H{DASH}(t)\\right|$, or uses $ab$", '(M1)').step(f'${approx(v)}$ (cm s$^{{-1}}$)', 'A1').note('Differentiate. The greatest size of the derivative is the coefficient in front of the sine.')
        w = r.int(int(d)+1, hi-2)
        t1 = mp.acos((w-F_(d))/F_(a))/b
        frac = 2*t1/F_(Tm)
        P = q.part(T('<p>Find the percentage of the time during which the mass is more than $§$ cm above the table.</p>', q.g('w', w)), 3).ans('value', 100*frac, sf3(100*frac) + r'\%', sf=True, band=200*back(t1)/F_(Tm)).step(f'attempt to solve $H(t)={w}$', '(M1)').step(f'$t={dots(t1)}$ in the first half-period', '(A1)').step(rf'$\frac{{2\times {dots(t1)}}}{{{dstr(Tm)}}}\times100={approx(100*frac, chr(92)+"%")}$', 'A1', (2*t1/F_(Tm)*100, 100*frac)).note('Work with one full period. The mass is above this height at the start and at the end of the period.')
    else:
        a, b, m, c, d = r.int(2, 8), r.int(2, 8), r.int(1, 3), r.choice([R(1, 2), R(1, 3), R(1, 4), R(2, 3)]), r.int(9, 20)
        f = a*sp.sin(m*c*t) + b*sp.cos(c*t) + d
        if m == 1:
            m = 2
            f = a*sp.sin(2*c*t) + b*sp.cos(c*t) + d
        need(a + b < d)
        fl = lam(f, t)
        Tp = 2*mp.pi/F_(c)
        dl = lam(sp.diff(f, t), t)
        z = zeros(dl, mp.mpf('0.001'), Tp, 240)
        vals = [(fl(s), s) for s in z] + [(fl(mp.mpf(0)), mp.mpf(0))]
        mx, mn = max(vals), min(vals)
        need(mx[1] > .2 and mn[1] > .2 and sorted(vals)[-2][0] < mx[0] - .1 and sorted(vals)[1][0] > mn[0] + .1)
        what, un, tu = r.choice([('The depth of water in a harbour, $D$ metres,', 'm', 'hours'), ('The temperature in a machine, $D$ degrees Celsius,', '°C', 'minutes'), ('The height of a moving platform, $D$ metres,', 'm', 'seconds')])
        ct = lambda m_: tx(m_*c*t)
        q.stem = T(r'<p>§ after $t$ § is modelled by $D(t)=§$, for $t\geq0$, where the angles are in radians.</p>', what, tu, q.g('f', f, rf'{a}\sin\left({ct(m)}\right)+{b}\cos\left({ct(1)}\right)+{d}'))
        P = q.part('<p>Find the exact period of $D$.</p>', 2).ans('value', 2*pi/c, tx(2*pi/c)).step(rf'the periods of the two terms are ${tx(2*pi/(m*c))}$ and ${tx(2*pi/c)}$', '(M1)').step(f'${tx(2*pi/c)}$', 'A1').note('The whole function repeats when both terms repeat, so take the smallest common multiple of the two periods.')
        P = q.part('<p>Find the greatest value and the least value of $D$.</p>', 3)
        P.ans('tuple', (mx[0], mn[0]), rf'\text{{greatest}}={sf3(mx[0])},\;\text{{least}}={sf3(mn[0])}', names=('greatest', 'least'), sf=True).step('attempt to draw the graph over one period', '(M1)').step(f'${P.answers[0].tex}$ &nbsp; $({dots(mx[0])},\\;{dots(mn[0])})$', 'A1A1').slip((sp.Integer(a+b+d), sp.Integer(d-a-b)), 'The two terms do not reach their greatest values at the same time.').note('Do not add the amplitudes. Use the graph over one full period.', 'Grapher → set the window to one period → Calculate → Maximum and Minimum.')
        w = R(int(round(float((mx[0]*2 + mn[0])/3)*2)), 2)
        cr = zeros(lambda s: fl(s) - F_(w), 0, Tp, 400)
        need(len(cr) in (2, 4) and fl(mp.mpf(0)) != w)
        ab = fl(mp.mpf(0)) > w
        need(all(abs(u) > .05 for u in cr) and abs(cr[-1]-Tp) > .05 and w not in (0, mx[0]))
        need(len(cr) == 2)
        tm = (cr[1]-cr[0]) if not ab else Tp - (cr[1]-cr[0])
        P = q.part(T('<p>Find the length of time in each period for which $D$ is greater than $§$.</p>', q.g('w', w, dstr(w))), 3).ans('value', tm, sf=True, band=(back(cr[1])-back(cr[0])) if not ab else Tp - (back(cr[1])-back(cr[0]))).step(f'attempt to solve $D(t)={dstr(w)}$', '(M1)').step(f'$t={dots(cr[0])}$ and $t={dots(cr[1])}$', '(A1)').step(f'${approx(tm)}$ ({tu})', 'A1').slip(Tp - tm, 'This is the time for which D is less than this value.').note('Find both crossings in one period, and look at the graph to see which part is above the line.', 'Grapher → Calculate → Intersection.')
