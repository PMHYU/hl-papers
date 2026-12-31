import random, time
from engine import assemble, render
from engine.core import FAMILIES
from engine.progress import exam_grades, paper_grades
from .problem import Problem, when

FORMAT = assemble.FORMAT
PAPERS = {int(k): v for k, v in FORMAT['papers'].items()}
READING = FORMAT['reading_minutes'] * 60


def length(minutes):
    h, m = divmod(minutes, 60)
    return ' '.join(x for x in (f'{h} hour{"s" if h > 1 else ""}' if h else '', f'{m} minutes' if m else '') if x)


class Exams:
    def exam_new(self, papers):
        papers = sorted({int(p) for p in papers} & set(PAPERS))
        if not papers:
            raise Problem('Choose at least one paper.')
        uses = {k: n for k, (n, _) in self.store.uses().items()}
        for s in self.store.all('select plan, session from exam join session on id = session'):
            for i, p in enumerate(self.store.session(s['session'])['plan']):
                if not self.store.one('select 1 from question where session=? and idx=?', s['session'], i):
                    uses[p[0], p[1]] = uses.get((p[0], p[1]), 0) + 1
        rnd, chosen, before = random.SystemRandom(), {}, []
        for p in papers:
            qs = assemble.paper(p, rnd, uses, self.store.hidden(), before)
            if not qs:
                raise Problem(f'There are not enough question types for Paper {p}. Put back some of the types you removed, from the start screen.')
            chosen[p] = qs
            before += qs
        met, grp = {f for f, _ in uses}, None
        for p, qs in chosen.items():
            sid = self.store.new_session(f'Paper {p}', {'exam': 1, 'paper': p, 'new': sum(q.family not in met for q in qs)}, [q.plan() for q in qs])
            grp = grp or sid
            self.store.run('insert into exam(session, grp, paper) values(?,?,?)', sid, grp, p)
        return dict(id=grp)

    def make_exam(self, sid, i, s):
        plan = s['plan']
        for fid, rt, marks, stop in [plan[i]] + assemble.replacement(plan, i, {k: n for k, (n, _) in self.store.uses().items()}, self.store.hidden()):
            if (fid, rt) in self.store.hidden():
                continue
            q = self.fresh(fid, rt, 15, marks + (assemble.STOPS[fid, rt][1] if stop else 0))
            if q:
                full = q.key
                if stop:
                    q.stop_before(stop)
                if q.marks != marks:
                    raise RuntimeError(f'{fid}/{rt}: {q.marks} marks, not {marks}')
                plan[i] = [fid, rt, marks, stop]
                self.store.set_plan(sid, plan)
                self.store.add_question(sid, i, q, self.view(q, i + 1), full, stop)
                self.live[sid, i] = q
                return
        raise Problem('You have already seen every version of a question type this paper needs. Set a new exam.')

    def exam_make(self, sid, i):
        s = self.store.session(sid)
        if s and 0 <= i < len(s['plan']) and not self.store.one('select 1 from question where session=? and idx=?', sid, i):
            self.make(sid, i)
        return {}

    def _exam(self, sid):
        return self.store.one('select * from exam where session=?', sid)

    def _count(self):
        if not self.running:
            return
        sid, last = self.running
        now, e = time.monotonic(), self._exam(sid)
        self.running[1] = now
        gone, total = now - last, PAPERS[e['paper']]['minutes'] * 60
        reading, used, phase = e['reading'], e['used'], e['phase']
        if phase == 'reading':
            k = min(gone, READING - reading)
            reading, gone = reading + k, gone - k
            if reading >= READING:
                phase = 'writing'
        if phase == 'writing':
            used = min(total, used + gone)
            if used >= total:
                phase = 'over'
        self.store.run('update exam set reading=?, used=?, phase=?, ended=? where session=?', reading, used, phase, time.time() if phase == 'over' else None, sid)
        if phase == 'over':
            self.running = None

    def _clock(self, sid):
        e = self._exam(sid)
        return dict(paper=e['paper'], grp=e['grp'], phase=e['phase'], running=bool(self.running and self.running[0] == sid), minutes=PAPERS[e['paper']]['minutes'],
                    left=(READING - e['reading']) if e['phase'] == 'reading' else PAPERS[e['paper']]['minutes'] * 60 - e['used'], used=e['used'], breaks=e['breaks'])

    def exam_tick(self, sid):
        if self.running and self.running[0] == sid:
            self._count()
        return self._clock(sid)

    def exam_go(self, sid):
        s, e = self.store.session(sid), self._exam(sid)
        if not e:
            raise Problem('This exam is no longer here.')
        if self.store.one('select count(*) n from question where session=?', sid)['n'] < len(s['plan']):
            raise Problem('This paper is not ready yet.')
        if self.running and self.running[0] != sid:
            self.exam_pause(self.running[0])
        if e['phase'] == 'ready':
            self.store.run("update exam set phase='reading', started=? where session=?", time.time(), sid)
        elif e['phase'] != 'over' and not self.running:
            self.store.run('update exam set breaks=breaks+1 where session=?', sid)
        if e['phase'] != 'over' and not self.running:
            self.running = [sid, time.monotonic()]
        return self._clock(sid)

    def exam_write(self, sid):
        self._count()
        self.store.run("update exam set phase='writing' where session=? and phase='reading'", sid)
        return self._clock(sid)

    def exam_pause(self, sid):
        if self.running and self.running[0] == sid:
            self._count()
            self.running = None
        return self._clock(sid)

    def exam_end(self, sid):
        self.exam_pause(sid)
        self.store.run("update exam set phase='over', ended=? where session=? and phase in ('reading', 'writing')", time.time(), sid)
        return self._clock(sid)

    def exam_gate(self, sid):
        if not self._exam(sid):
            return None
        c = self.exam_tick(sid)
        if c['phase'] != 'over' and not c['running']:
            raise Problem('Start this paper from its own page first.')
        return c

    def exam_over(self, sid):
        e = self._exam(sid)
        if e and self.exam_tick(sid)['phase'] != 'over':
            raise Problem('The markscheme opens when you have handed in this paper.')

    def _group(self, grp):
        return self.store.all('select session from exam where grp=? order by paper', grp)

    def exam_title(self, grp):
        ps = [r['paper'] for r in self.store.all('select paper from exam where grp=? order by paper', grp)]
        return 'Full exam' if len(ps) == 3 else 'Paper ' + ' and '.join(map(str, ps)) + ' exam'

    def exam_paper(self, sid):
        s, c = self.store.session(sid), self._clock(sid)
        F, qs = PAPERS[c['paper']], self.store.all('select state, marks, earned from question where session=?', sid)
        done = [q for q in qs if q['state'] == 'done']
        return dict(c, id=sid, marks=F['marks'], length=length(F['minutes']), calculator=F['calculator'], weight=F['weight'], n=len(s['plan']), made=len(qs),
                    new=s['filter']['new'], done=len(done), earned=sum(q['earned'] for q in done), closed=len(done) == len(s['plan']), pause=not c['running'] and c['phase'] in ('reading', 'writing'))

    def exam_view(self, grp):
        ps = [self.exam_paper(r['session']) for r in self._group(grp)]
        if not ps:
            raise Problem('This exam is no longer here.')
        out = dict(id=grp, title=self.exam_title(grp), when=when(self.store.session(grp)['created']), papers=ps, reading=FORMAT['reading_minutes'], result=None)
        if all(p['closed'] for p in ps) and len(ps) > 1:
            out['result'] = dict(percent=round(100 * sum(p['weight'] * p['earned'] / p['marks'] for p in ps) / sum(p['weight'] for p in ps)), weights=[[p['paper'], p['weight']] for p in ps],
                                 grades=exam_grades({p['paper']: p['earned'] for p in ps}) if len(ps) == 3 else None)
        return out

    def exam_line(self, s):
        ps = [self.exam_paper(r['session']) for r in self._group(s['id'])]
        sat = [p for p in ps if p['phase'] == 'over']
        marked = [p for p in ps if p['closed']]
        note = ('Paper in progress' if any(p['pause'] for p in ps) else 'Not started' if not sat else 'Marked' if len(marked) == len(ps) else
                f'{len(sat)} of {len(ps)} papers sat' if len(sat) < len(ps) else 'Ready to mark')
        return dict(id=s['id'], exam=True, when=when(s['created']), title=self.exam_title(s['id']), note=note, marks=sum(p['marks'] for p in marked), earned=sum(p['earned'] for p in marked))

    def exam_formats(self):
        return [dict(paper=p, length=length(F['minutes']), marks=F['marks'], calculator=F['calculator'], weight=F['weight'],
                     questions='2 investigations' if p == 3 else f'{F["A"][0]} to {F["A"][1]} short, then {F["B"]} long') for p, F in PAPERS.items()]

    def exam_summary(self, sid, s):
        e = self._exam(sid)
        if not e:
            return None
        self.exam_over(sid)
        sec, top = {}, {t['id']: [0, 0, t['name']] for t in self.syllabus}
        for i, p in enumerate(s['plan']):
            r = self.store.question(sid, i)
            if r['state'] != 'done':
                continue
            k = r['view']['section']
            a = sec.setdefault(k, [0, 0])
            t = top[r['view']['topics'][0]['code'].lstrip('SAHL')[0]]
            for x in (a, t):
                x[0] += r['earned']
                x[1] += r['marks']
        rs = self.store.all('select state, earned from question where session=?', sid)
        full = len(rs) == len(s['plan']) and all(r['state'] == 'done' for r in rs)
        return dict(self._clock(sid), grades=paper_grades(e['paper'], sum(r['earned'] for r in rs)) if full else None, marks=PAPERS[e['paper']]['marks'], title=self.exam_title(e['grp']), papers=len(self._group(e['grp'])),
                    sections=[[f'Section {k}', *v] for k, v in sorted(sec.items())] if e['paper'] < 3 else [], topics=[[n, a, b] for a, b, n in top.values() if b])

    def exam_pdf(self, s, qs, what):
        p = s['filter']['paper']
        F, ms = PAPERS[p], what == 'markscheme'
        name, calc = f'Paper {p}', 'A graphic display calculator is required for this paper.' if F['calculator'] else 'You must not use a calculator for this paper.'
        facts = [length(F['minutes']), f'{F["marks"]} marks', calc]
        if ms:
            blocks = [render.cover(f'{name} markscheme', when(s['created']), facts[1:2], render.MS_NOTES)]
        else:
            how = ['Answer both questions. Write your answers on your own paper and start each question on a new page.'] if p == 3 else [
                'Section A: answer all the questions in the boxes, and continue on your own paper if you need more space.',
                'Section B: answer all the questions on your own paper. Start each question on a new page.']
            blocks = [render.cover(name, when(s['created']), facts, [f'Do not start writing until the {FORMAT["reading_minutes"]} minutes of reading time are over.', calc, *how,
                      'Unless the question says otherwise, give numerical answers exactly or correct to three significant figures.',
                      'You need a copy of the formula booklet for this course.', f'The maximum mark for this paper is [{F["marks"]} marks].'])]
        notes = {'A': ('Section A', 'Answer <b>all</b> questions. Show your working: a correct answer alone may not earn full marks.'),
                 'B': ('Section B', 'Answer <b>all</b> questions on your own paper. Start each question on a new page.')}
        last = None
        for n, q in enumerate(qs, 1):
            head = q.section in notes and q.section != last
            if head:
                t, x = notes[q.section]
                blocks.append(f'<div class="sec" data-keep="1"{"" if ms else " data-new=1"}>{t}</div>')
                if not ms:
                    blocks.append(f'<div class="secn" data-keep="1">{x}</div>')
            last = q.section
            blocks += render.markscheme(q, n) if ms else render.question(q, n, lines=q.section == 'A', new_page=not head and n > 1)
        return dict(blocks=blocks, running=name + (' markscheme' if ms else ''), name=f'Exam {self._exam(s["id"])["grp"]}, {name}{" markscheme" if ms else ""}')
