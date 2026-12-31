import datetime, html, json, os, random, re, time
from engine import assemble, render, verify
from engine.tips import BY_REASON, tip
from engine.core import FAMILIES, generate, band_text
from engine.marking import check as marking
from engine.marking import reader
from engine.marking.follow import follow_all
from engine.marking.reader import Unreadable
from .exams import Exams
from .problem import Problem, when
from .progress import Progress
from .store import Store

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
LEVELS = {'easier': (1, 2), 'medium': (3, 3), 'harder': (4, 5)}
STYLES = {'1': 'Paper 1', '2': 'Paper 2', '3': 'Paper 3'}
MARK = re.compile(r'(\(?)(?:([MAR])(\d)|(AG))\)?')
REASONS = list(BY_REASON)


class Service(Exams, Progress):
    def __init__(self, folder):
        verify.load()
        self.store = Store(folder)
        self.folder = folder
        self.live = {}
        self.running = None
        self.syllabus = json.load(open(os.path.join(ROOT, 'data', 'syllabus.json'), encoding='utf-8'))
        self.names = {s['code']: s['name'] for t in self.syllabus for s in t['subs']}
        self.log = os.path.join(folder, 'checks.log')

    def routes(self, hidden=False):
        gone = {} if hidden else self.store.hidden()
        return [(f, r) for f in FAMILIES.values() for r in f.routes if (f.id, r) not in gone]

    @staticmethod
    def topic_of(f, r):
        return f.topics[r][0].lstrip('SAHL')[0]

    def matching(self, flt):
        out = []
        for f, r in self.routes():
            if flt.get('topic') and self.topic_of(f, r) != flt['topic'] and not flt.get('sub'):
                continue
            if flt.get('sub') and flt['sub'] not in f.topics[r]:
                continue
            if flt.get('paper') and int(flt['paper']) not in f.paper:
                continue
            if flt.get('level') and not LEVELS[flt['level']][0] <= f.difficulty[r] <= LEVELS[flt['level']][1]:
                continue
            out.append((f, r))
        return out

    def home(self):
        rs = self.routes()
        topics = [dict(id=t['id'], name=t['name'], n=sum(self.topic_of(f, r) == t['id'] for f, r in rs),
                       subs=[dict(s, n=sum(s['code'] in f.topics[r] for f, r in rs)) for s in t['subs']]) for t in self.syllabus]
        return dict(topics=topics, exams=self.exam_formats(), sessions=self.sessions(), hidden=len(self.store.hidden()), advice=[[k, v] for k, v in BY_REASON.items()])

    def count(self, flt):
        m, uses = self.matching(flt), self.store.uses()
        return dict(types=len(m), unused=sum((f.id, r) not in uses for f, r in m))

    def sessions(self, limit=30):
        out = []
        exams = {r['session']: r for r in self.store.all('select * from exam')}
        for s in self.store.all('select id, created, title, plan, finished from session order by id desc limit ?', limit):
            if s['id'] in exams:
                if exams[s['id']]['grp'] == s['id']:
                    out.append(self.exam_line(s))
                continue
            qs = self.store.all('select idx, state, marks, earned from question where session=?', s['id'])
            done = [q for q in qs if q['state'] == 'done']
            out.append(dict(id=s['id'], when=when(s['created']), title=s['title'], total=len(json.loads(s['plan'])), done=len(done), closed=bool(s['finished']),
                            marks=sum(q['marks'] for q in done), earned=sum(q['earned'] or 0 for q in done)))
        return out

    def start(self, flt, n):
        n = max(1, min(int(n), 10))
        flt = {k: str(v) for k, v in flt.items() if v and k in ('topic', 'sub', 'paper', 'level')}
        pool = self.matching(flt)
        if not pool:
            raise Problem('No question types match these choices yet. Choose a wider topic, paper or difficulty.')
        plan = self.pick(pool, n)
        return dict(id=self.store.new_session(self.title(flt), flt, plan))

    def pick(self, pool, n):
        uses, rnd = self.store.uses(), random.SystemRandom()
        order = sorted(pool, key=lambda fr: (uses.get((fr[0].id, fr[1]), (0, 0))[0], rnd.random()))
        plan, count = [], {}
        while len(plan) < n:
            f, r = min(order, key=lambda fr: (count.get(fr[0].id, 0), count.get((fr[0].id, fr[1]), 0), order.index(fr)))
            plan.append((f.id, r))
            count[f.id] = count.get(f.id, 0) + 1
            count[f.id, r] = count.get((f.id, r), 0) + 1
        return sorted(plan, key=lambda p: ('AB3'.index(str(FAMILIES[p[0]].section)), FAMILIES[p[0]].difficulty[p[1]]))

    def title(self, flt):
        t = next((x['name'] for x in self.syllabus if x['id'] == flt.get('topic')), 'Mixed topics')
        if flt.get('sub'):
            t = self.names[flt['sub']]
        return ', '.join([t] + [d[flt[k]] for k, d in (('paper', STYLES), ('level', {x: x.capitalize() for x in LEVELS})) if k in flt])

    def make(self, sid, i):
        s = self.store.session(sid)
        if not s or not 0 <= i < len(s['plan']):
            raise Problem('This question is no longer here.')
        if 'exam' in s['filter']:
            return self.make_exam(sid, i, s)
        fid, rt = s['plan'][i]
        why = s['filter'].get('why')
        others = [(f.id, r) for f, r in self.matching({'sub': why[i]['code']} if why else s['filter'])]
        random.shuffle(others)
        for f, r in [(fid, rt)] + [o for o in others if o != (fid, rt)]:
            if (f, r) in self.store.hidden():
                continue
            q = self.fresh(f, r)
            if q:
                self.store.add_question(sid, i, q, self.view(q, i + 1))
                self.live[sid, i] = q
                return
        raise Problem('You have already seen every version of these questions. Choose a wider topic, paper or difficulty.')

    def fresh(self, fid, rt, tries=40, marks=None):
        for _ in range(tries):
            for _ in range(61 if marks else 1):
                seed = random.SystemRandom().randrange(1 << 40)
                try:
                    q = generate(fid, seed, rt)
                except Exception as e:
                    q = None
                    self.refused(fid, rt, seed, [repr(e)])
                if q and marks in (None, q.marks):
                    break
            else:
                if marks:
                    return None
            if not q:
                continue
            if self.store.seen(q.key):
                continue
            bad = verify.check(q)
            if not bad:
                return q
            self.refused(fid, rt, seed, bad)
        return None

    def refused(self, fid, rt, seed, why):
        with open(self.log, 'a', encoding='utf-8') as f:
            f.write(f'{datetime.datetime.now():%Y-%m-%d %H:%M} {fid} {rt} {seed} {why[:3]}\n')

    def view(self, q, n):
        parts = []
        for p in q.parts:
            ms = []
            for name, steps in p.methods:
                rows = []
                for st in steps:
                    t = render.clean(st.text, q.points)
                    if '{FIG}' in t:
                        t = t.replace('{FIG}', f'<div class="center">{p.figure}</div>')
                    rows.append(dict(html=t, marks=[dict(t=m[2], n=int(m[3]), implied=bool(m[1])) if m[2] else dict(t='AG', n=0) for m in MARK.finditer(st.marks)]))
                ms.append(dict(name=name, steps=rows))
            accept = [band_text(a).replace(r'\,', ' ') for a in p.answers if band_text(a)]
            parts.append(dict(label=p.label, marks=p.marks, boxes=marking.boxes(p), methods=ms, tip=tip(q, p), gdc=p.gdc, accept=accept,
                              answer=[f'${a.tex.replace("&lt;", "<")}$'.replace('<', '&lt;') for a in p.answers if a.kind != 'proof' and not a.shown]))
        return dict(blocks=render.question(q, n), parts=parts, marks=q.marks, section=q.section, calculator=q.paper != 1, paper=q.paper,
                    topics=[dict(code=c, name=self.names.get(c, c)) for c in q.topics], title=FAMILIES[q.family].title, level=q.difficulty)

    def q(self, sid, i):
        if (sid, i) not in self.live:
            r = self.store.question(sid, i)
            q = None
            if r and r['family'] in FAMILIES and r['route'] in FAMILIES[r['family']].routes:
                try:
                    q = generate(r['family'], r['seed'], r['route'])
                    if r['stop']:
                        q.stop_before(r['stop'])
                except Exception:
                    q = None
            if not q or q.key != r['qkey']:
                raise Problem('This question was made by an earlier version of the app, so its answers can no longer be checked automatically.')
            self.live[sid, i] = q
        return self.live[sid, i]

    def open(self, sid, i=None):
        s = self.store.session(sid)
        if not s:
            raise Problem('This practice is no longer here.')
        exam = self.exam_gate(sid)
        n = len(s['plan'])
        rows = {r['idx']: r for r in self.store.all('select idx, state, marks, earned from question where session=?', sid)}
        if i is None:
            i = next((k for k in range(n) if k not in rows or rows[k]['state'] != 'done'), 0)
        if i not in rows:
            self.make(sid, i)
        r = self.store.question(sid, i)
        rows[i] = r
        nav = [dict(state=rows[k]['state'] if k in rows else 'new', marks=rows[k]['marks'] if k in rows else None, earned=rows[k]['earned'] if k in rows else None) for k in range(n)]
        view = dict(r['view'])
        if r['state'] == 'open':
            view['parts'] = [dict(label=p['label'], marks=p['marks'], boxes=p['boxes']) for p in view['parts']]
        if exam:
            exam['sections'] = [FAMILIES[p[0]].section if p[0] in FAMILIES else 'A' for p in s['plan']]
            if exam['phase'] != 'over':
                view['parts'] = []
        why = s['filter'].get('why')
        return dict(id=sid, exam=exam, why=why[i]['text'] if why else '', title=s['title'], idx=i, n=n, nav=nav, view=view, state=r['state'], answers=r['answers'] or {}, results=r['results'] or {},
                    given=r['given'] or {}, seconds=r['seconds'] or 0)

    def prefetch(self, sid, i):
        s = self.store.session(sid)
        if s and 0 <= i < len(s['plan']) and not self.store.one('select 1 from question where session=? and idx=?', sid, i):
            self.make(sid, i)
        return {}

    def preview(self, kind, text, n=3):
        try:
            s = reader.tidy(text)
            if not s:
                return dict(tex='', error='')
            if kind == 'value':
                t = reader.number(s)[0].t
            elif kind == 'set':
                t = r',\;'.join(x.t for x, _ in reader.numbers(s))
            elif kind in ('vec', 'dir', 'tuple'):
                t = r'\left(' + r',\,'.join(x.t for x, _ in reader.coords(s, n)) + r'\right)'
            elif kind == 'interval':
                t = reader.interval(s)[4]
            elif kind == 'region':
                t = reader.region(s)[1]
            elif kind == 'eqn':
                t = reader.equation(s).t
            else:
                t = reader.expr(reader.rhs(s)).t
            return dict(tex=t, error='')
        except Unreadable as e:
            return dict(tex='', error=str(e))
        except Exception:
            return dict(tex='', error='I can’t read this yet.')

    def save(self, sid, i, answers, seconds):
        self.store.set_question(sid, i, answers=answers, seconds=float(seconds))
        return {}

    def check(self, sid, i, answers, seconds):
        r = self.store.question(sid, i)
        if r['state'] != 'open':
            return self.open(sid, i)
        self.exam_over(sid)
        q, results, unread = self.q(sid, i), {}, {}
        for p in q.parts:
            typed = [str(t) for t in answers.get(p.label, [])]
            bs = marking.boxes(p)
            typed += [''] * (len(bs) - len(typed))
            res = marking.judge(p, typed[:len(bs)])[1] if bs else []
            res = [{k: v for k, v in x.items() if k != 'vals'} for x in res]
            for k, x in enumerate(res):
                if x['status'] == 'unread':
                    unread.setdefault(p.label, {})[k] = x['note']
            st = [x['status'] for x in res]
            overall = 'self' if not bs else 'right' if all(x == 'right' for x in st) else 'blank' if all(x == 'blank' for x in st) else 'form' if all(x in ('right', 'form') for x in st) else 'wrong'
            results[p.label] = dict(overall=overall, boxes=res)
        if unread:
            self.store.set_question(sid, i, answers=answers, seconds=float(seconds))
            return dict(unread=unread)
        try:
            after = follow_all(q, answers, results)
        except Exception as e:
            after = {}
            with open(self.log, 'a', encoding='utf-8') as f:
                f.write(f'{datetime.datetime.now():%Y-%m-%d %H:%M} follow-through {q.family} {q.route} {q.seed} {e!r}\n')
        for label, source in after.items():
            results[label].update(overall='follow', after=source)
            for x in results[label]['boxes']:
                x['note'] = '' if x['status'] == 'wrong' else x['note']
        given = {}
        for p, v in zip(q.parts, r['view']['parts']):
            full = results[p.label]['overall'] in ('right', 'follow')
            given[p.label] = dict(method=0, ticks=[[full] * len([m for m in st['marks'] if m['t'] != 'AG']) for st in v['methods'][0]['steps']], reason='')
        self.store.set_question(sid, i, answers=answers, results=results, given=given, seconds=float(seconds), state='marking')
        return self.open(sid, i)

    def mark(self, sid, i, given, done=False):
        r = self.store.question(sid, i)
        if r['state'] == 'open':
            raise Problem('Check your answers first.')
        clean, total = {}, 0
        for p in r['view']['parts']:
            g = given.get(p['label']) or {}
            m = g.get('method', 0)
            m = m if isinstance(m, int) and 0 <= m < len(p['methods']) else 0
            ticks, got = [], 0
            for k, st in enumerate(p['methods'][m]['steps']):
                ms = [x for x in st['marks'] if x['t'] != 'AG']
                row = (g.get('ticks') or [])[k] if k < len(g.get('ticks') or []) else []
                row = [bool(row[j]) if j < len(row) else False for j in range(len(ms))]
                got += sum(x['n'] for x, t in zip(ms, row) if t)
                ticks.append(row)
            why = g.get('reason', '')
            clean[p['label']] = dict(method=m, ticks=ticks, reason=why if why in REASONS else '', got=got)
            total += got
        kw = dict(given=clean, earned=total, facts=None)
        if done:
            kw.update(state='done', done=time.time())
        self.store.set_question(sid, i, **kw)
        if done:
            left = self.store.session(sid)
            n = self.store.one("select count(*) n from question where session=? and state='done'", sid)['n']
            if n == len(left['plan']) and not left['finished']:
                self.store.run('update session set finished=? where id=?', time.time(), sid)
        return dict(earned=total, marks=r['marks'])

    def summary(self, sid):
        s = self.store.session(sid)
        if not s:
            raise Problem('This practice is no longer here.')
        qs, types, why, lost = [], {t: [0, 0] for t in 'MAR'}, {}, []
        for i in range(len(s['plan'])):
            r = self.store.question(sid, i)
            if not r or r['state'] != 'done':
                qs.append(dict(idx=i, done=False))
                continue
            qs.append(dict(idx=i, done=True, title=r['view']['title'], earned=r['earned'], marks=r['marks'], seconds=r['seconds']))
            for p in r['view']['parts']:
                g = r['given'][p['label']]
                for st, row in zip(p['methods'][g['method']]['steps'], g['ticks']):
                    for m, t in zip([x for x in st['marks'] if x['t'] != 'AG'], row):
                        types[m['t']][0] += m['n'] * t
                        types[m['t']][1] += m['n']
                if g['got'] < p['marks']:
                    if g['reason']:
                        why[g['reason']] = why.get(g['reason'], 0) + p['marks'] - g['got']
                    lost.append(dict(idx=i, label=p['label'], lost=p['marks'] - g['got'], tip=p['tip'], title=r['view']['title']))
        done = [q for q in qs if q['done']]
        extra = self.exam_summary(sid, s)
        return dict(id=sid, exam=extra, title=s['title'], when=when(s['created']), questions=qs, earned=sum(q['earned'] for q in done), marks=sum(q['marks'] for q in done),
                    types=types, reasons=sorted(why.items(), key=lambda x: -x[1]), lost=sorted(lost, key=lambda x: -x['lost'])[:5])

    def report(self, sid, i, note):
        r = self.store.question(sid, i)
        self.store.run('insert or replace into hidden values(?,?,?,?,?,?,?)', r['family'], r['route'], time.time(), str(note)[:2000], r['qkey'], sid, i)
        return dict(hidden=len(self.store.hidden()))

    def hidden(self):
        out = []
        for (f, r), h in self.store.hidden().items():
            old = self.store.question(h['session'], h['idx'])
            out.append(dict(family=f, route=r, title=old['view']['title'] if old else f, when=when(h['at']), note=h['note'], session=h['session'], idx=h['idx']))
        return out

    def unhide(self, family, route):
        self.store.run('delete from hidden where family=? and route=?', family, route)
        return self.hidden()

    def proof(self):
        f = os.path.join(ROOT, 'data', 'proof.json')
        return json.load(open(f, encoding='utf-8')) if os.path.exists(f) else dict(date='', version='', lead='', sections=[])

    def proof_pdf(self):
        d, esc = self.proof(), html.escape
        blocks = [f'<div data-keep="1"><h1 style="font-size:20pt;margin:0 0 4pt">How HL Papers was checked</h1><p style="margin:0 0 8pt">Version {esc(d["version"])}, {esc(d["date"])}</p></div>', f'<p style="margin:0 0 6pt">{esc(d["lead"])}</p>']
        for s in d['sections']:
            blocks.append(f'<div class="sec" data-keep="1" style="margin-top:12pt">{esc(s["h"])}</div>')
            blocks += [f'<p style="margin:3pt 0 5pt">{esc(t)}</p>' for t in s.get('p', [])]
            blocks += [f'<div style="display:grid;grid-template-columns:62mm 1fr 25mm;gap:4mm;padding:3pt 0;border-top:.5pt solid #999"><span>{esc(a)}</span><span>{esc(b)}</span><b>{esc(c)}</b></div>' for a, b, c in s.get('rows', [])]
        return dict(blocks=blocks, running='How HL Papers was checked', name='How HL Papers was checked')

    def pdf_job(self, sid, what):
        if what == 'proof':
            return self.proof_pdf()
        s = self.store.session(sid)
        if what == 'markscheme':
            self.exam_over(sid)
        qs = []
        for i in range(len(s['plan'])):
            if not self.store.one('select 1 from question where session=? and idx=?', sid, i):
                self.make(sid, i)
            qs.append(self.q(sid, i))
        if 'exam' in s['filter']:
            return self.exam_pdf(s, qs, what)
        total = sum(q.marks for q in qs)
        facts = [f'Total: [{total} marks]', f'{len(qs)} question{"s" if len(qs) > 1 else ""}']
        day = when(s['created'])
        if what == 'markscheme':
            blocks = [render.cover('Practice markscheme', f'{s["title"]}<br>{day}', facts, render.MS_NOTES)]
            for n, q in enumerate(qs, 1):
                blocks += render.markscheme(q, n)
        else:
            rule = {1: 'no calculator', 2: 'graphic display calculator', 3: 'graphic display calculator'}
            groups = {}
            for n, q in enumerate(qs, 1):
                groups.setdefault(rule[q.paper], []).append(str(n))
            notes = [f'Question{"s" if len(v) > 1 else ""} {", ".join(v)}: {k}.' for k, v in groups.items()]
            blocks = [render.cover('Practice', f'{s["title"]}<br>{day}', facts, notes + ['Unless the question says otherwise, give numerical answers exactly or correct to three significant figures.',
                                   'You need a copy of the formula booklet for this course.', 'Full marks are not always given for a correct answer with no working.'])]
            for n, q in enumerate(qs, 1):
                blocks += render.question(q, n, lines=q.section == 'A', new_page=n > 1)
        name = f'{"Markscheme" if what == "markscheme" else "Questions"} - practice {sid}'
        return dict(blocks=blocks, running='Practice' + (' markscheme' if what == 'markscheme' else ''), name=name)

