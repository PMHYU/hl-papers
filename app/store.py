import json, os, sqlite3, time

SCHEMA = '''
create table if not exists session(id integer primary key, created real, title text, filter text, plan text, finished real);
create table if not exists question(session int, idx int, family text, route text, seed int, qkey text, topics text, marks int, view text,
    state text default 'open', answers text, results text, given text, earned int, seconds real default 0, done real, primary key(session, idx));
create table if not exists seen(qkey text primary key, family text, route text, at real);
create table if not exists hidden(family text, route text, at real, note text, qkey text, session int, idx int, primary key(family, route));
create table if not exists exam(session integer primary key, grp int, paper int, phase text default 'ready', reading real default 0, used real default 0,
    breaks int default 0, started real, ended real);
create table if not exists meta(k text primary key, v text);
'''


class Store:
    def __init__(self, folder):
        os.makedirs(folder, exist_ok=True)
        self.db = sqlite3.connect(os.path.join(folder, 'progress.db'), check_same_thread=False)
        self.db.row_factory = sqlite3.Row
        self.db.executescript(SCHEMA)
        if 'stop' not in [r['name'] for r in self.db.execute('pragma table_info(question)')]:
            self.db.execute("alter table question add column stop text default ''")
        if 'facts' not in [r['name'] for r in self.db.execute('pragma table_info(question)')]:
            self.db.execute('alter table question add column facts text')
        self.db.commit()

    def run(self, sql, *a):
        with self.db:
            return self.db.execute(sql, a)

    def one(self, sql, *a):
        r = self.db.execute(sql, a).fetchone()
        return dict(r) if r else None

    def all(self, sql, *a):
        return [dict(r) for r in self.db.execute(sql, a)]

    def new_session(self, title, flt, plan):
        return self.run('insert into session(created, title, filter, plan) values(?,?,?,?)', time.time(), title, json.dumps(flt), json.dumps(plan)).lastrowid

    def session(self, sid):
        s = self.one('select * from session where id=?', sid)
        if s:
            s['plan'], s['filter'] = json.loads(s['plan']), json.loads(s['filter'])
        return s

    def set_plan(self, sid, plan):
        self.run('update session set plan=? where id=?', json.dumps(plan), sid)

    def question(self, sid, i):
        q = self.one('select * from question where session=? and idx=?', sid, i)
        for k in ('view', 'answers', 'results', 'given', 'topics'):
            if q and q[k]:
                q[k] = json.loads(q[k])
        return q

    def add_question(self, sid, i, q, view, full='', stop=''):
        with self.db:
            self.db.execute('insert into question(session, idx, family, route, seed, qkey, topics, marks, view, stop) values(?,?,?,?,?,?,?,?,?,?)',
                            (sid, i, q.family, q.route, q.seed, q.key, json.dumps(q.topics), q.marks, json.dumps(view), stop))
            self.db.execute('insert or ignore into seen values(?,?,?,?)', (full or q.key, q.family, q.route, time.time()))

    def set_question(self, sid, i, **kw):
        ks = list(kw)
        self.run(f'update question set {", ".join(k + "=?" for k in ks)} where session=? and idx=?',
                 *[json.dumps(v) if isinstance(v, (dict, list)) else v for v in kw.values()], sid, i)

    def seen(self, key):
        return bool(self.one('select 1 from seen where qkey=?', key))

    def uses(self):
        return {(r['family'], r['route']): (r['n'], r['last']) for r in self.all('select family, route, count(*) n, max(at) last from seen group by family, route')}

    def hidden(self):
        return {(r['family'], r['route']): r for r in self.all('select * from hidden')}
