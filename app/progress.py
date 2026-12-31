import json, random, time
from engine import assemble, progress as P
from engine.core import FAMILIES
from .problem import Problem, when

KINDS = {'method': 'the method was missing', 'reasoning': 'the reasoning was not written out', 'accuracy': 'the method was right but the accuracy failed'}


class Progress:
    def facts(self):
        gone, out = self.store.hidden(), []
        for r in self.store.all("select session, idx, family, route, marks, earned, done, facts from question where state='done' order by done, session, idx"):
            if (r['family'], r['route']) in gone:
                continue
            f = json.loads(r['facts']) if r['facts'] else self._facts(r['session'], r['idx'])
            out.append(dict(f, marks=r['marks'], earned=r['earned'] or 0, at=r['done'] or 0, session=r['session'], idx=r['idx']))
        return out

    def _facts(self, sid, i):
        r = self.store.question(sid, i)
        v = r['view']
        f = dict(codes=[t['code'] for t in v['topics']], level=v.get('level', 3), paper=v['paper'], section=v['section'], title=v['title'], exam=bool(self._exam(sid)), parts=P.lost_marks(v, r['given'] or {}))
        self.store.set_question(sid, i, facts=f)
        return f

    def ability(self):
        qs = self.facts()
        key = (time.strftime('%Y%j'), tuple((q['session'], q['idx'], q['earned']) for q in qs))
        if getattr(self, '_known', (None,))[0] != key:
            self._known = key, P.Ability(qs, time.time())
        return self._known[1]

    def _spot(self, s, told):
        lost = [(q, p) for q in s['recent'][::-1] for p in q['parts']]
        kinds, why = {}, {}
        for q, p in lost:
            for k, n in p['kinds'].items():
                kinds[k] = kinds.get(k, 0) + n
            if p['reason']:
                why[p['reason']] = why.get(p['reason'], 0) + p['lost']
        total = sum(kinds.values())
        main = max(kinds, key=kinds.get) if kinds else ''
        first = sorted(lost, key=lambda x: ((x[0]['session'], x[0]['idx'], x[1]['label']) in told, x[0]['codes'][0] != s['code'], -x[1]['lost']))[:2]
        told.update((q['session'], q['idx'], p['label']) for q, p in first)
        return dict(code=s['code'], name=self.names[s['code']], topic=P.top[s['code']], sure=s['sure'], n=min(s['n'], 5), earned=s['earned'], marks=s['marks'],
                    kind=(f'All {total} lost marks' if kinds[main] == total else f'{kinds[main]} of the {total} lost marks') + f': {KINDS[main]}.' if main else '', reason=max(why, key=why.get) if why else '',
                    lost=[dict(session=q['session'], idx=q['idx'], label=p['label'], title=q['title'], lost=p['lost'], tip=p['tip']) for q, p in first],
                    types=len(self.matching({'sub': s['code']})))

    def weak(self):
        ab = self.ability()
        qs, sp = ab.qs, P.spots(ab)
        kinds, why, told = {}, {}, set()
        for q in qs[-40:]:
            for p in q['parts']:
                for k, n in p['kinds'].items():
                    kinds[k] = kinds.get(k, 0) + n
                if p['reason']:
                    why[p['reason']] = why.get(p['reason'], 0) + p['lost']
        tried = {P.top[q['codes'][0]] for q in qs}
        return dict(marked=len(qs), spots=[self._spot(s, told) for s in sp[:6]], more=max(0, len(sp) - 6), kinds=kinds, reasons=sorted(why.items(), key=lambda x: -x[1])[:4],
                    window=min(40, len(qs)), untried=[t['name'] for t in self.syllabus if t['id'] not in tried], checkup=self._checkup_open())

    def start_weak(self, n, code=''):
        n, ab = max(1, min(int(n), 10)), self.ability()
        sp = P.spots(ab)
        if code:
            if code not in self.names:
                raise Problem('This subtopic is no longer here.')
            sp = [s for s in sp if s['code'] == code] or [dict(code=code, sure=True, rate=ab.sub(code)[0], **P.evidence(ab.qs, code))]
        if not sp:
            raise Problem('There are no weak spots yet. Mark some more questions first.')
        rnd, plan, why = random.SystemRandom(), [], []
        other = 0 if code or n < 4 else round(n / 4)
        turn, goals = {s['code']: 0 for s in sp[:6]}, []
        while len(goals) < n - other:
            s = min(sp[:6], key=lambda s: (turn[s['code']], not s['sure'], s['rate']))
            turn[s['code']] += 1
            goals.append((s['code'], s['rate'], f'{self.names[s["code"]]}: you got {s["earned"]} of your last {s["marks"]} marks.' if s['marks'] else f'{self.names[s["code"]]}: new to you.'))
        goals += self._checks(ab, other, {s['code'] for s in sp})
        for c, rate, text in goals:
            x = self._best(c, 2 if rate < .4 else 3 if rate < .6 else 4, plan, rnd)
            if x:
                plan.append(x)
                why.append(dict(code=c, text=text))
        if not plan:
            raise Problem('No question types are left for these subtopics.')
        order = sorted(range(len(plan)), key=lambda k: ('AB3'.index(FAMILIES[plan[k][0]].section), FAMILIES[plan[k][0]].difficulty[plan[k][1]]))
        title = f'Weak spot: {self.names[code]}' if code else 'Weak spots'
        return dict(id=self.store.new_session(title, {'weak': code or 1, 'why': [why[k] for k in order]}, [plan[k] for k in order]))

    def _checks(self, ab, n, skip):
        last, marks = {}, dict.fromkeys(P.TOPICS, 0)
        for q in ab.qs:
            last[q['codes'][0]] = q['at']
            marks[P.top[q['codes'][0]]] += q['marks']
        main = {f.topics[r][0] for f, r in self.routes() if f.section != '3'} - skip
        out = []
        for _ in range(n):
            free = [c for c in main if c not in [o[0] for o in out]]
            if not free:
                break
            c = min(free, key=lambda c: (last.get(c, 0), marks[P.top[c]] / assemble.TARGET[P.top[c]], random.random()))
            marks[P.top[c]] += 8
            text = f'{self.names[c]}: a check, because you have not tried it yet.' if c not in last else f'{self.names[c]}: a check that you still remember it.'
            out.append((c, ab.sub(c)[0], text))
        return out

    def _best(self, code, level, plan, rnd, only=None):
        uses, fams = self.store.uses(), [p[0] for p in plan]
        best = None
        for f, r in self.matching({'sub': code}):
            if only and f.section != only:
                continue
            c = 3 * (f.topics[r][0] != code) + 1.5 * abs(f.difficulty[r] - level) + 1.5 * min(4, uses.get((f.id, r), (0, 0))[0]) + 4 * fams.count(f.id) + 20 * ([f.id, r] in plan) \
                + {'A': 0, 'B': 2, '3': 9}[f.section] + rnd.random()
            if best is None or c < best[0]:
                best = c, [f.id, r]
        return best and best[1]

    def _checkup_open(self):
        s = self.store.one("select id from session where filter like '%\"checkup\"%' and finished is null order by id desc limit 1")
        return s['id'] if s else None

    def start_checkup(self):
        rnd, plan, why, last = random.SystemRandom(), [], [], {q['codes'][0]: q['at'] for q in self.facts()}
        for t in P.TOPICS:
            codes = sorted({f.topics[r][0] for f, r in self.matching({'topic': t}) if f.section == 'A'}, key=lambda c: (last.get(c, 0), rnd.random()))
            for c in codes[:2]:
                x = self._best(c, 3, plan, rnd, 'A')
                if x:
                    plan.append(x)
                    why.append(dict(code=c, text=''))
        if len(plan) < 5:
            raise Problem('Too many question types are removed to set a check-up. Put some back from the start screen.')
        k = sorted(range(len(plan)), key=lambda k: (FAMILIES[plan[k][0]].difficulty[plan[k][1]], rnd.random()))
        return dict(id=self.store.new_session('Check-up', {'checkup': 1, 'why': [why[j] for j in k]}, [plan[j] for j in k]))

    def _ia(self):
        r = self.store.one("select v from meta where k='ia'")
        return float(r['v']) if r else None

    def set_ia(self, text):
        t = str(text).strip().replace(',', '.')
        if not t:
            self.store.run("delete from meta where k='ia'")
            return self.progress()
        try:
            v = float(t)
        except ValueError:
            v = -1
        if not 0 <= v <= 20:
            raise Problem('The exploration is marked out of 20. Type a number from 0 to 20.')
        self.store.run("insert or replace into meta values('ia', ?)", str(v))
        return self.progress()

    @staticmethod
    def _share(qs):
        return dict(n=len(qs), earned=sum(q['earned'] for q in qs), marks=sum(q['marks'] for q in qs))

    @staticmethod
    def _change(qs):
        k = len(qs) // 2
        if k < 4:
            return None
        def part(x):
            m = sum(q['marks'] for q in x)
            p = sum(q['earned'] for q in x) / m
            return p, max(p * (1 - p), .05) * sum(q['marks'] * (1 + P.CLUMP * (q['marks'] - 1)) for q in x) / m ** 2
        (a, va), (b, vb) = part(qs[-2 * k:-k]), part(qs[-k:])
        return [round(100 * a), round(100 * b)] if abs(b - a) > 1.64 * (va + vb) ** .5 else None

    def progress(self):
        ab, topics = self.ability(), []
        qs = ab.qs
        for t in self.syllabus:
            mine = [q for q in qs if P.top[q['codes'][0]] == t['id']]
            subs = []
            for s in t['subs']:
                hit = [q for q in qs if s['code'] in q['codes']]
                subs.append(dict(code=s['code'], name=s['name'], types=len(self.matching({'sub': s['code']})), last=when(hit[-1]['at']) if hit else '', **self._share(hit[-5:])))
            topics.append(dict(id=t['id'], name=t['name'], change=self._change(mine[-16:]), all=self._share(mine), tried=sum(s['n'] > 0 for s in subs), subs=subs, **self._share(mine[-8:])))
        ia, need = self._ia(), P.missing(qs)
        ready = need['marks'] >= need['need'] and not need['topics']
        g = P.grade(ab, ia) if ready else None
        if g:
            g['next'] = next((b for b in ([k + 1, *x] for k, x in enumerate(g['bounds'])) if b[2] > g['percent'] and b[0] > 1), None)
        names = {t['id']: t['name'] for t in self.syllabus}
        done, line = {}, []
        for q in qs:
            done.setdefault(q['session'], []).append(q)
        for sid, x in done.items():
            s, e = self.store.one('select title, created from session where id=?', sid), self._exam(sid)
            line.append(dict(id=sid, title=s['title'], when=when(s['created']), at=x[-1]['at'], exam=bool(e), **self._share(x)))
        line.sort(key=lambda d: d['at'])
        return dict(marked=len(qs), all=self._share(qs), topics=topics, ia=ia, grade=g, need=dict(need, topics=[names[t] for t in need['topics']], papers=need['papers']), history=line[-40:],
                    papers=[dict(paper=p, **self._share([q for q in qs if q['paper'] == p])) for p in (1, 2, 3)])
