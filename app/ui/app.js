'use strict'
const $ = (s, r = document) => r.querySelector(s), $$ = (s, r = document) => [...r.querySelectorAll(s)]
const main = $('#main'), bar = $('#bar')
const esc = s => String(s ?? '').replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]))
const plural = (n, w) => `${n} ${w}${n === 1 ? '' : 's'}`
const wait = {}; let ids = 0
const api = (method, ...args) => new Promise((ok, no) => { const id = ++ids; wait[id] = [ok, no]; chrome.webview.postMessage({ id, method, args }) })
chrome.webview.addEventListener('message', async e => { if (e.data.closing) { if (leave) await Promise.race([leave(), new Promise(r => setTimeout(r, 1000))]); return api('quit') }
  const { id, out, error } = e.data, w = wait[id]; delete wait[id]; if (w) error ? w[1](new Error(error)) : w[0](out) })
const maths = async el => { await MathJax.startup.promise; await MathJax.typesetPromise([].concat(el)) }
const tex = async (el, t) => { el.textContent = t ? `$${t}$` : ''; if (t) await maths(el) }
let timer
function toast (html, act, ms = 9000) { const t = $('#toast'); t.innerHTML = html; t.className = 'on'; clearTimeout(timer); timer = setTimeout(() => { t.className = '' }, ms); act && act(t) }
const run = f => async (...a) => { try { return await f(...a) } catch (e) { toast(esc(e.message)) } }
function ask (html, yes, no = 'Cancel') {
  const d = $('#dlg'); d.innerHTML = `<form method="dialog">${html}<div class="acts"><button class="btn" value="">${no}</button><button class="btn main" value="1">${yes}</button></div></form>`
  d.returnValue = ''; d.showModal()
  return new Promise(ok => { d.onclose = () => ok(d.returnValue === '1' ? d : null) })
}
let leave = null
async function screen (html, head = '') {
  if (leave) { const f = leave; leave = null; await f() }
  bar.innerHTML = `<button class="name" id="home">HL Papers</button>${head || '<span class="where"></span>'}`
  $('#home').onclick = home
  $('#toast').className = ''; main.innerHTML = html; scrollTo(0, 0); main.focus({ preventScroll: true })
}

let H, pick = { topic: '', sub: '', paper: '', level: '', n: 5 }, mode = 'practice', sit = '123'
const home = run(async function () {
  H = await api('home')
  const radio = (name, opts) => opts.map(([v, t, off]) => `<label><input type="radio" name="${name}" value="${v}" ${String(pick[name]) === v ? 'checked' : ''} ${off ? 'disabled' : ''}><span>${t}</span></label>`).join('')
  const modes = `<div class="modes" role="group" aria-label="What to set">${[['practice', 'Practice'], ['weak', 'Weak spots'], ['exam', 'Full exam']].map(([k, t]) => `<button type="button" data-mode="${k}" aria-pressed="${mode === k}">${t}</button>`).join('')}</div>`
  const past = `<section class="past"><h2>Your work</h2>${H.sessions.length ? '<ul>' + H.sessions.map(s => `<li><button data-id="${s.id}" data-exam="${s.exam ? 1 : ''}" data-over="${s.closed ? 1 : ''}"><span class="t">${esc(s.title)}</span><span class="s num">${s.done || s.marks ? s.earned + ' / ' + s.marks : ''}</span><span class="soft">${esc(s.when)}</span><span class="soft num">${s.exam ? esc(s.note) : s.closed ? plural(s.total, 'question') : s.done + ' of ' + s.total + ' done'}</span></button></li>`).join('') + '</ul>'
      : '<p class="soft">Nothing here yet. Choose what to practise, answer on paper as in the exam, then type your final answers to have them checked.</p>'}
    ${H.hidden ? `<p style="margin-top:16px"><button class="link" id="hid">${plural(H.hidden, 'question type')} removed after a problem report</button></p>` : ''}<p style="margin-top:16px"><button class="link" id="proof">How the questions were checked</button></p></section>`
  const common = () => {
    $$('[data-mode]').forEach(b => { b.onclick = () => { if (mode !== b.dataset.mode) { mode = b.dataset.mode; home() } } })
    $$('.past li button').forEach(b => { b.onclick = () => b.dataset.exam ? exam(+b.dataset.id) : b.dataset.over ? summary(+b.dataset.id) : question(+b.dataset.id) })
    if ($('#hid')) $('#hid').onclick = hidden
    $('#prog').onclick = progress; $('#proof').onclick = proof
  }
  const head = '<span class="where"></span><button class="btn" id="prog">Progress and grade</button>'
  if (mode === 'weak') return weakspots(modes, past, head, common)
  if (mode === 'exam') {
    await screen(`<div class="home"><form class="setup" id="exam">${modes}
      <fieldset><legend>Papers</legend><div class="pick">${[['123', 'Papers 1, 2 and 3'], ['1', 'Paper 1'], ['2', 'Paper 2'], ['3', 'Paper 3']].map(([v, t]) => `<label><input type="radio" name="sit" value="${v}" ${sit === v ? 'checked' : ''}><span>${t}</span></label>`).join('')}</div></fieldset>
      <table class="format"><thead><tr><th></th><th>Time</th><th class="n">Marks</th><th>Calculator</th><th>Questions</th></tr></thead><tbody id="fmt"></tbody></table>
      <div class="go"><button class="btn main" id="make">Make this exam</button><p class="soft">You can sit the papers on different days. The clock starts only when you start a paper.</p></div></form>${past}</div>`, head)
    const rows = () => { $('#fmt').innerHTML = H.exams.map(e => `<tr class="${sit.includes(e.paper) ? '' : 'off'}"><td><b>Paper ${e.paper}</b></td><td>${e.length}</td><td class="n num">${e.marks}</td><td>${e.calculator ? 'Yes' : 'No'}</td><td>${esc(e.questions)}</td></tr>`).join('') }
    $('#exam').onchange = e => { sit = e.target.value; rows() }
    $('#exam').onsubmit = run(async e => { e.preventDefault(); $('#make').disabled = true; try { await exam((await api('exam_new', [...sit])).id) } finally { if ($('#make')) $('#make').disabled = false } })
    rows(); return common()
  }
  await screen(`<div class="home"><form class="setup" id="setup">${modes}
    <fieldset><legend>Topic</legend><div class="pick">${radio('topic', [['', 'Mixed'], ...H.topics.map(t => [t.id, esc(t.name), !t.n])])}</div></fieldset>
    <fieldset><label class="lab" for="sub">Subtopic</label><select id="sub"></select></fieldset>
    <fieldset><legend>Paper style</legend><div class="pick">${radio('paper', [['', 'Any'], ['1', 'Paper 1, no calculator'], ['2', 'Paper 2'], ['3', 'Paper 3 investigation']])}</div></fieldset>
    <div class="two"><fieldset><legend>Difficulty</legend><div class="pick">${radio('level', [['', 'Any'], ['easier', 'Easier'], ['medium', 'Medium'], ['harder', 'Harder']])}</div></fieldset>
    <fieldset><legend>Number of questions</legend><div class="count"><button type="button" data-d="-1" aria-label="One fewer">−</button><output id="n">${pick.n}</output><button type="button" data-d="1" aria-label="One more">+</button></div></fieldset></div>
    <div class="go"><button class="btn main" id="start">Start practice</button><p class="soft" id="match"></p></div></form>
    ${past}</div>`, head)
  const f = $('#setup'), subs = () => {
    const ts = H.topics.filter(t => !pick.topic || t.id === pick.topic)
    if (!ts.some(t => t.subs.some(s => s.code === pick.sub && s.n))) pick.sub = ''
    $('#sub').innerHTML = '<option value="">All subtopics</option>' + ts.map(t => `<optgroup label="${esc(t.name)}">${t.subs.map(s => `<option value="${s.code}" ${s.n ? '' : 'disabled'} ${s.code === pick.sub ? 'selected' : ''}>${esc(s.name)}${s.n ? '' : ' (not written yet)'}</option>`).join('')}</optgroup>`).join('')
  }
  const count = run(async () => {
    const c = await api('count', pick)
    if (!$('#match')) return
    $('#match').textContent = c.types ? `${plural(c.types, 'question type')} to draw from, ${c.unused ? c.unused + ' you have not met yet' : 'all of which you have met before, with new versions still to come'}.` : 'No question types match these choices yet. Choose a wider topic, paper or difficulty.'
    $('#start').disabled = !c.types
  })
  f.onchange = e => { if (e.target.id === 'sub') pick.sub = e.target.value; else pick[e.target.name] = e.target.value; if (e.target.name === 'topic') subs(); count() }
  $$('.count button').forEach(b => { b.onclick = () => { pick.n = Math.min(10, Math.max(1, pick.n + +b.dataset.d)); $('#n').textContent = pick.n } })
  f.onsubmit = run(async e => { e.preventDefault(); $('#start').disabled = true; try { await question((await api('start', pick, pick.n)).id) } finally { if ($('#start')) $('#start').disabled = false } })
  common(); subs(); count()
})

const actions = `<span class="acts"><button class="btn" data-pdf="questions">Questions PDF</button><button class="btn" data-pdf="markscheme">Markscheme PDF</button><button class="btn" id="report">Report a problem</button></span>`
let Q
const question = run(async function (sid, i = null) {
  const q = await api('open', sid, i)
  await screen(`<div class="work"><nav class="tabs" aria-label="Questions">${q.nav.map((x, k) => `<button data-i="${k}" class="${x.state === 'done' ? 'done' : ''}" ${k === q.idx ? 'aria-current="true"' : ''} aria-label="Question ${k + 1}">${k + 1}${x.state === 'done' ? `<small class="num">${x.earned}/${x.marks}</small>` : ''}</button>`).join('')}<span class="clock num" id="clock"></span></nav>
    <article class="sheet"><div class="info"><b>${q.view.calculator ? 'Calculator allowed' : 'No calculator'}</b>${q.exam ? `<span>${{ A: 'Section A', B: 'Section B' }[q.view.section] || 'Paper 3'}</span>` : `<span>Paper ${q.view.paper} style</span><span>About ${plural(Math.max(1, Math.round(q.view.marks * (q.view.paper === 3 ? 75 / 55 : 120 / 110))), 'minute')}</span>`}</div>${q.why ? `<p class="because">${esc(q.why)}</p>` : ''}
    <div class="paper" id="q">${q.view.blocks.join('')}</div></article></div><div class="keys" id="keys"></div>`, `<span class="where">${esc(q.title)}</span>${actions}`)
  Q = q
  $$('.tabs button').forEach(b => { b.onclick = () => question(sid, +b.dataset.i) })
  $$('[data-pdf]').forEach(b => { b.onclick = () => pdf(sid, b.dataset.pdf, q.nav.some(x => x.state !== 'done')) })
  $('#report').onclick = () => report(sid, q.idx)
  await maths($('#q')); alignMarks($('#q'))
  q.state === 'open' ? answering(q) : marking(q)
  if (q.idx + 1 < q.n) api('prefetch', sid, q.idx + 1).catch(() => {})
})
const place = (label, html) => { const el = $(`#q [data-part="${label}"]`), d = document.createElement('div'); d.innerHTML = html; const n = d.firstElementChild; el.after(n); return n }
const mmss = s => `${Math.floor(s / 60)}:${String(Math.floor(s % 60)).padStart(2, '0')}`

function answering (q) {
  let secs = q.seconds, last = performance.now(), tm, dirty = false
  const tickClock = () => { const now = performance.now(); if (!document.hidden) secs += Math.min(5, (now - last) / 1000); last = now; const c = $('#clock'); if (c && Q === q && !q.exam) c.textContent = mmss(secs) }
  const beat = setInterval(tickClock, 1000); tickClock()
  const read = () => Object.fromEntries(q.view.parts.map(p => [p.label, $$(`.ans[data-l="${p.label}"] input`).map(x => x.value)]))
  const save = () => { clearTimeout(tm); dirty = false; return api('save', q.id, q.idx, read(), secs).catch(() => {}) }
  leave = async () => { clearInterval(beat); await save() }
  for (const p of q.view.parts) {
    if (!p.boxes.length) continue
    const el = place(p.label, `<div class="ans" data-l="${p.label}">${p.boxes.map((b, k) => `<div class="box"><label for="a-${p.label}-${k}" class="${b.label && b.label.length < 6 || /=/.test(b.label) ? '' : 'w'}">${esc(b.label) || 'Answer'}</label><input id="a-${p.label}-${k}" autocomplete="off" spellcheck="false" placeholder="${esc(b.hint)}"><span class="seen"></span><span class="cant"></span></div>`).join('')}</div>`)
    $$('.box', el).forEach((box, k) => {
      const inp = $('input', box), b = p.boxes[k]; let t, round = 0
      const size = b.hint.split(',').length
      const look = async slow => {
        const me = ++round, v = inp.value
        const r = v.trim() ? await api('preview', b.kind, v, size) : { tex: '', error: '' }
        if (me !== round) return
        box.classList.remove('bad'); await tex($('.seen', box), r.tex)
        $('.cant', box).textContent = r.error && slow ? r.error : ''
      }
      box.stop = () => { clearTimeout(t); round++ }
      inp.value = (q.answers[p.label] || [])[k] || ''
      inp.oninput = () => { dirty = true; clearTimeout(t); t = setTimeout(() => look(false), 130); clearTimeout(tm); tm = setTimeout(save, 500) }
      inp.onblur = () => { look(true); if (dirty) save() }
      inp.onkeydown = e => { if (e.key !== 'Enter') return; e.preventDefault(); if (e.ctrlKey) return check(); const all = $$('.box input'); (all[all.indexOf(inp) + 1] || $('#check')).focus() }
      if (inp.value) look(true)
    })
  }
  keypad()
  const end = document.createElement('div'); end.className = 'finish'
  end.innerHTML = '<button class="btn main" id="check">Check answers</button><p class="soft">' + (q.exam ? 'Type the final answers you wrote on paper.' : 'Finish your working on paper first.') + ' Answers cannot be changed after checking.' + (q.view.parts.some(p => !p.boxes.length) ? ' You will mark the parts without an answer line yourself.' : '') + '</p>'
  $('.sheet').append(end)
  const check = run(async () => {
    const a = read(), empty = q.view.parts.filter(p => p.boxes.length && a[p.label].some(x => !x.trim())).map(p => p.label)
    if (empty.length && !await ask(`<h2>Some answers are empty</h2><p>${empty.length === 1 && q.view.parts.length === 1 ? 'You have not typed an answer.' : 'Nothing is typed in part ' + empty.map(x => '(' + x.replace('(', ')(').replace(/\)$/, '')  + ')').join(', ') + '.'} You can still mark your working yourself.</p>`, 'Check anyway', 'Go back')) return
    const r = await api('check', q.id, q.idx, a, secs)
    if (r.unread) {
      for (const [l, bs] of Object.entries(r.unread)) for (const [k, why] of Object.entries(bs)) { const box = $$(`.ans[data-l="${l}"] .box`)[k]; box.stop(); box.classList.add('bad'); $('.cant', box).textContent = why }
      $('.box.bad input').focus(); return toast('Nothing has been marked yet. Fix the answers underlined in red.')
    }
    clearInterval(beat); leave = null; await question(q.id, q.idx)
  })
  $('#check').onclick = check
}

const KEYS = [['√', 'sqrt()', 1], ['π', 'π'], ['e', 'e'], ['xⁿ', '^()', 1], ['x²', '^2'], ['a/b', '/'], ['( )', '()', 1], ['ln', 'ln()', 1], ['|x|', '||', 1], ['±', '±'], ['≤', '≤'], ['≥', '≥'], ['λ', 'λ'], ['θ', 'θ']]
function keypad () {
  const k = $('#keys'); let inp, off
  k.innerHTML = KEYS.map((x, i) => `<button type="button" tabindex="-1" data-k="${i}">${x[0]}</button>`).join('')
  k.onmousedown = e => { e.preventDefault(); const b = e.target.closest('button'); if (!b || !inp) return
    const [, t, back] = KEYS[b.dataset.k], a = inp.selectionStart, z = inp.selectionEnd, mid = inp.value.slice(a, z)
    const put = back ? t.slice(0, -1) + mid + t.slice(-1) : t
    inp.setRangeText(put, a, z, 'end'); if (back && !mid) inp.setSelectionRange(a + put.length - 1, a + put.length - 1)
    inp.dispatchEvent(new Event('input')) }
  $('#q').addEventListener('focusin', e => { if (e.target.matches('.box input')) { inp = e.target; clearTimeout(off); k.classList.add('on') } })
  $('#q').addEventListener('focusout', () => { off = setTimeout(() => k.classList.remove('on'), 80) })
}

const SAID = { right: ['ok', 'Right'], form: ['no', 'Right value, wrong form'], follow: ['ok', 'Right for your earlier answer'], wrong: ['no', 'Not right'], blank: ['no', 'No answer typed'], self: ['', 'Mark this part yourself'] }
function marking (q) {
  const G = q.given, total = {}
  $('#clock').textContent = q.seconds && !q.exam ? `Answered in ${mmss(q.seconds)}` : ''
  let tm, last = Promise.resolve()
  const push = done => { clearTimeout(tm); return (last = last.then(() => api('mark', q.id, q.idx, G, done))) }
  leave = async () => { if (q.state !== 'gone') await push(false).catch(() => {}) }
  const sum = () => { const e = Object.values(total).reduce((a, b) => a + b, 0); $('#sum').textContent = `${e} / ${q.view.marks}` }
  for (const p of q.view.parts) {
    const r = q.results[p.label] || { overall: 'self', boxes: [] }, g = G[p.label], follow = r.overall === 'follow', ok = r.overall === 'right', full = ok || follow, kept = {}
    const [cls, said] = SAID[r.overall]
    const el = place(p.label, `<section class="mark"><div class="verdict"><div>
      ${r.boxes.some(b => b.tex) ? `<div class="yours">${r.boxes.map((b, k) => b.tex ? `<span>${p.boxes.length > 1 && p.boxes[k].label ? esc(p.boxes[k].label) + ' ' : ''}$${esc(b.tex)}$</span>` : '<span>(empty)</span>').join(',&ensp;')}</div>` : ''}
      <span class="say ${cls}">${said}</span></div><span class="score num"></span></div>
      ${r.boxes.filter(b => b.note).map(b => `<p class="why">${esc(b.note)}</p>`).join('')}
      ${follow ? `<p class="why">This follows correctly from your answer to part ${esc(r.after.split(' and ').map(x => '(' + x.replace('(', ')(').replace(/\)$/, '') + ')').join(' and '))}. Examiners call this follow-through: you lose marks once, not twice.</p>` : ''}
      ${!ok && p.answer.length && r.overall !== 'self' ? `<p class="right"><span>Correct answer:</span> ${p.answer.join(', &ensp;')}</p>` : ''}
      <details class="open" ${ok ? '' : 'open'}><summary>${ok ? 'Check that your working earns every mark' : 'Markscheme'}</summary><div class="scheme"></div></details></section>`)
    const box = $('.scheme', el)
    const draw = async () => {
      const m = p.methods[g.method]
      box.innerHTML = `${p.methods.length > 1 ? `<div class="ways" role="group" aria-label="Method">${p.methods.map((x, k) => `<button type="button" data-m="${k}" aria-pressed="${k === g.method}">Method ${k + 1}${x.name ? ': ' + esc(x.name) : ''}</button>`).join('')}</div>` : ''}
        <p>${full ? 'Take off any mark that your written working does not show.' : 'Compare with your working on paper and click each mark you earned.'}${q.view.parts.length > 1 && !ok && r.overall !== 'self' ? ' If you used a wrong earlier answer correctly here, the marks still count.' : ''}</p>
        ${m.steps.map((s, k) => { let j = 0; return `<div class="step"><div>${s.html}</div><div class="m">${s.marks.map(x => x.t === 'AG' ? '<span class="ag" title="Answer given in the question">AG</span>' : `<button type="button" class="tick" role="checkbox" data-s="${k}" data-j="${j}" aria-checked="${!!g.ticks[k][j++]}" title="${{ M: 'Method mark', A: 'Accuracy mark', R: 'Reasoning mark' }[x.t]}${x.implied ? ', can be implied by later work' : ''}">${x.implied ? '(' : ''}${x.t}${x.n}${x.implied ? ')' : ''}</button>`).join('')}</div></div>` }).join('')}
        ${p.accept.length ? `<p>Also accepted: ${p.accept.map(esc).join(', ')}, from an earlier answer rounded to three significant figures.</p>` : ''}
        ${p.gdc ? `<details class="gdc"><summary>On your NumWorks</summary><p>${esc(p.gdc)}</p></details>` : ''}
        <div class="next"></div>`
      $$('.ways button', box).forEach(b => { b.onclick = () => { kept[g.method] = g.ticks; g.method = +b.dataset.m
        g.ticks = kept[g.method] || p.methods[g.method].steps.map(s => s.marks.filter(x => x.t !== 'AG').map(() => full)); draw(); push(false) } })
      const flat = []; m.steps.forEach((s, k) => s.marks.filter(x => x.t !== 'AG').forEach((x, j) => flat.push({ k, j, t: x.t, n: x.n })))
      $$('.tick', box).forEach((b, at) => { b.onclick = () => {
        const on = !g.ticks[flat[at].k][flat[at].j], set = (z, v) => { g.ticks[flat[z].k][flat[z].j] = v }
        set(at, on)
        if (on && flat[at].t === 'A') { for (let z = at; z >= 0; z--) if (flat[z].t === 'M') { set(z, true); break } }
        if (!on && flat[at].t === 'M') for (let z = at + 1; z < flat.length && flat[z].t !== 'M'; z++) if (flat[z].t === 'A') set(z, false)
        $$('.tick', box).forEach((y, z) => y.setAttribute('aria-checked', !!g.ticks[flat[z].k][flat[z].j])); foot(); push(false).catch(e => toast(esc(e.message))) } })
      const foot = () => {
        const got = flat.reduce((a, x) => a + (g.ticks[x.k][x.j] ? x.n : 0), 0), n = $('.next', box)
        total[p.label] = got; $('.score', el).textContent = `${got} / ${p.marks}`; if ($('#sum')) sum()
        n.hidden = got === p.marks; if (n.hidden) return
        n.innerHTML = `<b>If you lost marks here, what was the reason?</b><div class="pick">${[...A.keys()].map(x => `<label><input type="radio" name="why-${p.label}" value="${esc(x)}" ${g.reason === x ? 'checked' : ''}><span>${esc(x)}</span></label>`).join('')}</div><p class="adv">${esc(A.get(g.reason) || '')}</p><p><b>Next time:</b> ${esc(p.tip)}</p>`
        $('.adv', n).hidden = !g.reason
        $$('input', n).forEach(x => { x.onchange = () => { g.reason = x.value; $('.adv', n).hidden = false; $('.adv', n).textContent = A.get(x.value); push(false).catch(() => {}) } })
      }
      foot(); await maths(box)
    }
    draw(); maths($$('.yours, .right', el))
  }
  const more = q.nav.findIndex((x, k) => k !== q.idx && x.state !== 'done'), fresh = q.state === 'marking'
  const end = document.createElement('div'); end.className = 'finish'
  end.innerHTML = `<button class="btn main" id="done">${more < 0 ? 'See results' : fresh ? `Save marks and go to question ${more + 1}` : `Go to question ${more + 1}`}</button><p>Marks for this question: <b class="score num" id="sum"></b></p>`
  $('.sheet').append(end); sum()
  $('#done').onclick = run(async () => { await push(true); leave = null; more < 0 ? await summary(q.id) : await question(q.id, more) })
}

const summary = run(async function (sid) {
  const s = await api('summary', sid), T = { M: 'Method', A: 'Accuracy', R: 'Reasoning' }, open = s.questions.some(q => !q.done)
  const E = s.exam, bars = (h, l) => l.length ? `<section><h2>${h}</h2>${l.map(([n, a, b]) => `<div class="barrow wide"><span>${esc(n)}</span><span class="track"><i style="width:${100 * a / b}%"></i></span><span class="num">${a} / ${b}</span></div>`).join('')}</section>` : ''
  await screen(`<div class="res"><article class="sheet"><div class="total"><div><h1>${esc(s.title)}</h1><p class="soft" style="margin:4px 0 0">${esc(s.when)}${E ? `. You used ${E.used >= E.minutes * 60 - 30 ? 'all' : spell(E.used) + ' of'} ${E.used >= E.minutes * 60 - 30 ? 'of the ' : 'the '}${spell(E.minutes * 60)}${E.breaks ? ', with ' + plural(E.breaks, 'break') : ''}.` : ''}</p></div><b class="num">${s.earned} / ${s.marks}</b></div>
    ${E && E.grades ? `<p><b>Estimate: ${range(E.grades[0], E.grades[1])}</b> on this paper, using the boundaries of ${E.grades[2]} real exam versions since 2023.</p>` : ''}
    <table><thead><tr><th style="width:90px">Question</th><th></th>${E ? '' : '<th class="n">Time</th>'}<th class="n">Marks</th></tr></thead><tbody>${s.questions.map(q => `<tr><td class="num">${q.idx + 1}</td><td><button class="link" data-i="${q.idx}">${q.done ? esc(q.title) : 'Not finished'}</button></td>${E ? '' : `<td class="n num">${q.done ? mmss(q.seconds || 0) : ''}</td>`}<td class="n num">${q.done ? q.earned + ' / ' + q.marks : ''}</td></tr>`).join('')}</tbody></table>
    ${E && s.marks ? `<div class="cols">${bars('Marks by topic', E.topics)}${bars('Marks by section', E.sections)}</div>` : ''}
    ${s.marks ? `<div class="cols"><section><h2>Marks by type</h2>${Object.entries(T).filter(([k]) => s.types[k][1]).map(([k, n]) => `<div class="barrow"><span>${n}</span><span class="track"><i style="width:${100 * s.types[k][0] / s.types[k][1]}%"></i></span><span class="num">${s.types[k][0]} / ${s.types[k][1]}</span></div>`).join('')}</section>
    <section><h2>Why marks were lost</h2>${s.reasons.length ? s.reasons.map(([w, n]) => `<div class="barrow" style="grid-template-columns:1fr auto"><span>${esc(w)}</span><span class="num">${plural(n, 'mark')}</span></div>`).join('') : `<p class="soft">${s.earned === s.marks ? 'You did not lose any marks.' : 'You did not choose any reasons while marking.'}</p>`}</section></div>` : ''}
    ${s.lost.length ? `<section class="lost"><h2>Where to gain marks next time</h2><ol>${s.lost.map(x => `<li><button class="link" data-i="${x.idx}">Question ${x.idx + 1} (${esc(x.label.replace('(', ')(').replace(/\)$/, ''))})</button>, ${plural(x.lost, 'mark')} lost<p>${esc(x.tip)}</p></li>`).join('')}</ol></section>` : ''}
    </article><div class="acts"><button class="btn main" id="again">${open ? (E ? 'Carry on marking' : 'Continue this practice') : E ? 'Back to the exam' : 'Set another practice'}</button>${s.lost.length ? '<button class="btn" id="tw">See my weak spots</button>' : ''}<button class="btn" data-pdf="questions">Questions PDF</button><button class="btn" data-pdf="markscheme">Markscheme PDF</button></div></div>`, `<span class="where">Results</span>`)
  $$('[data-i]').forEach(b => { b.onclick = () => question(sid, +b.dataset.i) })
  $$('[data-pdf]').forEach(b => { b.onclick = () => pdf(sid, b.dataset.pdf, open) })
  if ($('#tw')) $('#tw').onclick = () => { mode = 'weak'; home() }
  $('#again').onclick = () => open ? question(sid) : E ? exam(E.grp) : home()
})

const spell = s => { const m = Math.round(s / 60), h = Math.floor(m / 60); return [h && plural(h, 'hour'), (m % 60 || !h) && plural(m % 60, 'minute')].filter(Boolean).join(' ') }
const hms = s => { s = Math.max(0, Math.ceil(s)); const p = x => String(x).padStart(2, '0'); return `${Math.floor(s / 3600)}:${p(Math.floor(s % 3600 / 60))}:${p(s % 60)}` }
const exam = run(async function (grp) {
  let v = await api('exam_view', grp)
  await screen(`<div class="res"><article class="sheet" id="set"></article></div>`, `<span class="where">${esc(v.title)}</span>`)
  const box = $('#set'), todo = v.papers.filter(p => p.made < p.n)
  if (todo.length) {
    const all = v.papers.reduce((a, p) => a + p.n, 0); let k = v.papers.reduce((a, p) => a + p.made, 0)
    box.innerHTML = `<h1>${esc(v.title)}</h1><p class="soft" style="margin:8px 0 18px" id="mk" role="status"></p><span class="track"><i id="mb"></i></span>`
    for (const p of todo) for (let i = 0; i < p.n; i++) {
      if (!box.isConnected) return
      $('#mk').textContent = `Writing and checking question ${Math.min(all, k + 1)} of ${all}`; $('#mb').style.width = 100 * k / all + '%'
      await api('exam_make', p.id, i); if (i >= p.made) k++
    }
    v = await api('exam_view', grp); if (!box.isConnected) return
  }
  const next = v.papers.find(p => p.pause) || v.papers.find(p => p.phase === 'over' && !p.closed) || v.papers.find(p => p.phase === 'ready')
  const act = p => p.closed ? ['See results', 'res'] : p.phase === 'over' ? [p.done ? 'Carry on marking' : 'Enter my answers', 'mark'] : p.pause ? ['Carry on', 'go'] : [`Start Paper ${p.paper}`, 'go']
  const said = p => p.closed ? 'Marked' : p.phase === 'over' ? (p.done ? `${p.done} of ${p.n} questions marked` : 'Handed in') : p.pause ? `Stopped with ${spell(p.left)} ${p.phase === 'reading' ? 'of reading time ' : ''}left` : `${p.new === p.n ? 'Every question type is new to you' : p.new ? `${p.new} of ${p.n} question types are new to you` : 'You have met these question types before; the questions are new'}`
  box.innerHTML = `<h1>${esc(v.title)}</h1><p class="soft" style="margin:4px 0 10px">${esc(v.when)}</p>
    ${v.papers.map(p => `<section class="sitting"><div><h2>Paper ${p.paper}</h2><p>${p.length}, ${p.marks} marks, ${plural(p.n, 'question')}. ${p.calculator ? 'Calculator needed.' : 'No calculator.'}</p><p class="soft">${said(p)}</p></div>
      ${p.closed ? `<b class="score num">${p.earned} / ${p.marks}</b>` : '<span></span>'}<div class="do"><button class="btn ${p === next ? 'main' : ''}" data-act="${act(p)[1]}" data-id="${p.id}">${act(p)[0]}</button><button class="link" data-print="questions" data-id="${p.id}">Paper as PDF</button>${p.phase === 'over' ? `<button class="link" data-print="markscheme" data-id="${p.id}">Markscheme as PDF</button>` : ''}</div></section>`).join('')}
    ${v.result ? `<p class="overall"><b>${v.result.percent}%</b> across ${v.papers.length === 3 ? 'the three papers' : 'these papers'}, weighted as in the real exam. Your exploration (IA) is not included: it is the other 20% of the course.${v.result.grades ? ` With the paper boundaries of ${v.result.grades[2]} real exam versions since 2023, that would have been a <b class="g">${range(v.result.grades[0], v.result.grades[1])}</b>. This is an estimate.` : ''}</p>` : ''}
    ${v.papers.some(p => p.phase !== 'over') ? `<section class="before"><h2>Before you start a paper</h2><ul><li>Get writing paper, a pen, a ruler and the formula booklet. Use your calculator for Papers 2 and 3 only.</li><li>First you have ${v.reading} minutes to read the paper without writing. Then the exam time starts by itself.</li><li>Write everything on paper. You type your final answers and mark your working after you hand in.</li><li>If you leave the paper or close the app, the clock stops and it counts as a break. If the laptop sleeps, the clock keeps going.</li></ul></section>` : ''}`
  $$('[data-act]', box).forEach(b => { b.onclick = () => ({ res: summary, mark: question, go: sitting })[b.dataset.act](+b.dataset.id) })
  $$('[data-print]', box).forEach(b => { b.onclick = () => pdf(+b.dataset.id, b.dataset.print, b.dataset.print === 'markscheme' && v.papers.some(p => p.id === +b.dataset.id && !p.closed)) })
})

function chime () {
  try { const a = new AudioContext(); [0, .45].forEach(t => { const o = a.createOscillator(), g = a.createGain(); o.frequency.value = 660; o.connect(g); g.connect(a.destination)
    g.gain.setValueAtTime(.0001, a.currentTime + t); g.gain.exponentialRampToValueAtTime(.25, a.currentTime + t + .02); g.gain.exponentialRampToValueAtTime(.0001, a.currentTime + t + .4); o.start(a.currentTime + t); o.stop(a.currentTime + t + .42) }) } catch {}
}
const sitting = run(async function (sid) {
  let c = await api('exam_go', sid), at = performance.now(), i = 0, beat, over = false, told = c.left
  if (c.phase === 'over') return question(sid)
  let q = await api('open', sid, 0)
  const S = q.exam.sections, group = k => `<span class="group"><span class="soft">${k === '3' ? '' : 'Section ' + k}</span>${S.map((s, j) => s === k ? `<button data-i="${j}" aria-label="Question ${j + 1}">${j + 1}</button>` : '').join('')}</span>`
  await screen(`<div class="work"><nav class="tabs" aria-label="Questions">${[...new Set(S)].map(group).join('')}</nav><div class="reading" id="rd" hidden><p><b>Reading time.</b> Read the paper, but do not write yet.</p><button class="btn" id="wr">Start writing now</button></div>
    <article class="sheet"><div class="paper" id="q"></div><div class="finish turn"><button class="btn" id="prev">Previous question</button><button class="btn" id="next">Next question</button></div></article></div>`,
    `<span class="where">Paper ${c.paper}, ${q.view.calculator ? 'calculator allowed' : 'no calculator'}</span><span class="time num" id="time" role="timer"></span><button class="btn" id="hand">Hand in</button>`)
  const stop = () => { over = true; clearInterval(beat); removeEventListener('keydown', keys) }
  leave = async () => { stop(); await api('exam_pause', sid).catch(() => {}) }
  const end = async () => { if (over) return; stop(); leave = null; if ($('#dlg').open) $('#dlg').close(''); chime(); handed(sid, c.grp, true) }
  const sync = async f => { const r = await api(f, sid); if (over) return; c = r; at = performance.now(); if (c.phase === 'over') return end(); face() }
  const left = () => c.left - (performance.now() - at) / 1000
  const face = () => {
    const s = left(), rd = c.phase === 'reading'
    $('#time').textContent = hms(s); $('#time').classList.toggle('low', !rd && s <= 300); $('#rd').hidden = !rd
    if (!rd) { for (const m of [30, 5]) if (told > m * 60 && s <= m * 60) toast(`${m} minutes left`, null, 15000); told = s }
  }
  const show = run(async k => {
    if (k < 0 || k >= S.length) return
    q = await api('open', sid, k); if (over) return
    i = k; $('#q').innerHTML = q.view.blocks.join('')
    $$('.tabs button').forEach(b => { +b.dataset.i === i ? b.setAttribute('aria-current', 'true') : b.removeAttribute('aria-current') })
    $('#prev').disabled = !i; $('#next').disabled = i === S.length - 1; scrollTo(0, 0)
    await maths($('#q')); alignMarks($('#q'))
  })
  const keys = e => { if ($('#dlg').open || e.ctrlKey || e.altKey) return; if (e.key === 'ArrowRight') show(i + 1); if (e.key === 'ArrowLeft') show(i - 1) }
  addEventListener('keydown', keys)
  $$('.tabs button').forEach(b => { b.onclick = () => show(+b.dataset.i) })
  $('#prev').onclick = () => show(i - 1); $('#next').onclick = () => show(i + 1)
  $('#wr').onclick = run(async () => { told = c.minutes * 60; await sync('exam_write') })
  $('#home').onclick = async () => { if (await ask('<h2>Leave this paper?</h2><p>The clock stops and this counts as a break. A real exam has no breaks.</p>', 'Leave', 'Stay') && !over) home() }
  $('#hand').onclick = run(async () => { if (!await ask(`<h2>Hand in Paper ${c.paper}?</h2><p>You have ${spell(left())} left. After this you can type your answers and see the markscheme, but you cannot go back to the exam.</p>`, 'Hand in', 'Keep working') || over) return
    stop(); leave = null; await api('exam_end', sid); handed(sid, c.grp, false) })
  let n = 0; beat = setInterval(() => { if (left() <= 0 || ++n % 5 === 0) sync('exam_tick').catch(() => {}); else face() }, 1000)
  face(); await show(0)
})
const handed = run(async function (sid, grp, late) {
  await screen(`<div class="res"><article class="sheet"><h1>${late ? 'Time is up. Put your pen down.' : 'Paper handed in'}</h1><p style="margin:12px 0 20px;max-width:62ch">Next, type your final answers for each question. The app checks them and then shows the markscheme, so that you can mark your working. You can also do this later.</p>
    <div class="acts"><button class="btn main" id="now">Enter my answers</button><button class="btn" id="later">Later</button></div></article></div>`, '<span class="where"></span>')
  $('#now').onclick = () => question(sid); $('#later').onclick = () => exam(grp); $('#now').focus()
})

const range = (a, b) => a === b ? `grade ${a}` : b === a + 1 ? `grade ${a} or ${b}` : `grade ${a} to ${b}`
const part = l => l.replace('(', ')(').replace(/\)$/, '')
const track = (a, b) => `<span class="track"><i style="width:${b ? 100 * a / b : 0}%"></i></span>`
let many = 5
async function weakspots (modes, past, head, common) {
  const w = await api('weak'), K = { method: ['The method was missing', 'Learn the first step: read the first line of the markscheme, cover it, then write it yourself.'], accuracy: ['Right method, wrong result', 'Keep writing every line, then check the answer another way before you move on.'], reasoning: ['Reasoning not written out', 'In “show that” and “explain”, write each step and end with a sentence.'] }
  const total = Object.values(w.kinds).reduce((a, b) => a + b, 0)
  const check = main => `<button type="button" class="btn ${main ? 'main' : ''}" id="check10">${w.checkup ? 'Carry on with the check-up' : 'Start a check-up'}</button>`
  const spot = (s, i) => `<li><div class="top"><h2>${esc(s.name)}</h2><b class="score num">${s.earned} / ${s.marks}</b></div>
      <p class="soft">${s.sure ? `Your last ${plural(s.n, 'question')} on this` : `An early sign, from ${plural(s.n, 'question')}`}. ${esc(s.kind)}${s.reason ? ` You said: ${esc(s.reason.toLowerCase())}.` : ''}</p>
      <details ${i ? '' : 'open'}><summary>How to get these marks</summary>${s.lost.map(l => `<p><button type="button" class="link" data-s="${l.session}" data-q="${l.idx}">${esc(l.title)}, part (${esc(part(l.label))})</button>, ${plural(l.lost, 'mark')} lost. ${esc(l.tip)}</p>`).join('')}</details>
      ${s.types ? `<button type="button" class="btn" data-one="${s.code}">Practise this</button>` : ''}</li>`
  const body = w.spots.length ? `<div class="go first"><button class="btn main" id="fix">Practise my weak spots</button><div class="count"><button type="button" data-d="-1" aria-label="One fewer">−</button><output id="n">${many}</output><button type="button" data-d="1" aria-label="One more">+</button></div><p class="soft">questions, weakest first</p></div>
      <ol class="spots">${w.spots.map(spot).join('')}</ol>${w.more ? `<p class="soft">${plural(w.more, 'more subtopic')} will move up when these improve.</p>` : ''}
      ${total ? `<section class="kinds"><h2>How you lose marks</h2><p class="soft">Your last ${plural(w.window, 'marked question')}</p>${Object.entries(w.kinds).filter(k => k[1]).sort((a, b) => b[1] - a[1]).map(([k, n], i) => `<div class="barrow wide"><span>${K[k][0]}</span>${track(n, total)}<span class="num">${plural(n, 'mark')}</span></div>${i ? '' : `<p>${K[k][1]}</p>`}`).join('')}
      ${w.reasons.length ? `<p class="said">The reason you chose most often: <b>${esc(w.reasons[0][0].toLowerCase())}</b> (${plural(w.reasons[0][1], 'mark')}). ${esc(A.get(w.reasons[0][0]) || '')}</p>` : ''}</section>` : ''}
      ${w.untried.length || w.checkup ? `<p class="tried">${w.untried.length ? `No marked questions yet in ${esc(w.untried.join(', '))}. ` : ''}A check-up looks at every topic.</p>${check()}` : ''}`
    : `<p>${w.marked ? `You have marked ${plural(w.marked, 'question')} and no subtopic stands out as weak${w.marked < 10 ? ' yet' : ''}.` : 'Weak spots come from the questions you mark, and you have not marked any yet.'}</p>
      <p>A check-up is the quickest way to find them: ten short questions, two from each topic, about 70 marks. You can stop and carry on another day.</p>${check(true)}`
  await screen(`<div class="home"><div class="setup weak">${modes}${body}</div>${past}</div>`, head)
  common()
  const start = (f, a) => run(async e => { e.currentTarget.disabled = true; const b = e.currentTarget; try { await question((await api(f, ...a())).id) } finally { b.disabled = false } })
  if ($('#fix')) $('#fix').onclick = start('start_weak', () => [many])
  $$('.weak .count button').forEach(b => { b.onclick = () => { many = Math.min(10, Math.max(1, many + +b.dataset.d)); $('#n').textContent = many } })
  $$('[data-one]').forEach(b => { b.onclick = start('start_weak', () => [3, b.dataset.one]) })
  $$('.weak [data-s]').forEach(b => { b.onclick = () => question(+b.dataset.s, +b.dataset.q) })
  if ($('#check10')) $('#check10').onclick = w.checkup ? () => question(w.checkup) : start('start_checkup', () => [])
}

const progress = run(async function () {
  let p = await api('progress')
  await screen('<div class="res"><article class="sheet prog"><h1>Progress and grade</h1><section id="grade"></section><section id="topics"></section><section id="hist"></section></article></div>', '<span class="where">Progress and grade</span>')
  const grade = () => {
    const g = p.grade, n = p.need, ia = `<div class="ia"><label for="ia">Your exploration (IA) mark, if you know it</label><input id="ia" inputmode="decimal" autocomplete="off" value="${p.ia ?? ''}"><span>out of 20</span><button class="btn" id="iaok">Use it</button></div>`
    if (!g) {
      $('#grade').innerHTML = `<h2>No grade estimate yet</h2><p>It needs at least ${n.need} marks of marked work, with some from every topic. ${n.marks ? `You have ${plural(n.marks, 'mark')}` : 'You have none yet'}${n.marks && n.topics.length ? `, and too few in ${esc(n.topics.join(', '))}` : ''}.</p>${track(Math.min(n.marks, n.need), n.need)}<p style="margin-top:16px"><button class="btn main" id="tocheck">Find my weak spots with a check-up</button></p>`
      $('#tocheck').onclick = () => { mode = 'weak'; home() }; return
    }
    const lo = Math.max(0, g.percent - g.spread), hi = Math.min(100, g.percent + g.spread)
    $('#grade').innerHTML = `<div class="total"><h2>Estimated final grade</h2><b>${g.low === g.high ? g.low : g.low + ' to ' + g.high}</b></div>
      <div class="scale" role="img" aria-label="Scale from 0 to 100 percent. Your estimate runs from ${Math.round(lo)} to ${Math.round(hi)} percent.">${g.bounds.slice(1).map(b => `<i class="zone" style="left:${b[0]}%;width:${b[1] - b[0]}%"></i>`).join('')}${g.bounds.map((b, k) => `<b style="left:${(b[1] + (g.bounds[k + 1] || [100])[0]) / 2}%">${k + 1}</b>`).join('')}
        <span class="you" style="left:${lo}%;width:${hi - lo}%"></span><span class="mid" style="left:${g.percent}%"></span>${[0, 20, 40, 60, 80, 100].map(x => `<small class="num" style="left:${x}%">${x}%</small>`).join('')}</div>
      <p class="key"><span class="k1"></span> your estimate, with its uncertainty <span class="k2"></span> where the boundaries have been since 2023</p>
      <p>About <b>${Math.round(g.percent)}%</b> of the whole course, give or take ${Math.round(g.spread)}. ${g.next ? `Grade ${g.next[0]} has needed between ${g.next[1]}% and ${g.next[2]}%, depending on the session.` : ''} Expected on the papers: ${[1, 2, 3].map(k => `Paper ${k} ${Math.round(g.papers[k])}%`).join(', ')}.${n.papers.length ? ` You have marked nothing for Paper ${n.papers.join(' or ')}, so that figure is a guess from your other work.` : ''}</p>${ia}
      <details><summary>How this is worked out, and what it cannot know</summary><p>It is an estimate made by this app, not a prediction by the IB or your teacher. It uses every mark you have recorded: recent work counts more, harder questions count as harder, and practice without a clock counts as slightly easier than an exam.</p>
        <p>The boundaries come from ${g.sessions} exam versions, May 2023 to May 2026. The IB does not publish them openly, so they are from two public websites that agree with each other.${p.ia === null ? ' Without your exploration mark, the app assumes about 11 to 16 out of 20.' : ''}</p>
        <p>The difficulty of the questions is this app’s own estimate and has not been compared with real papers yet. The range is wider because of that. It also depends on marking your own work honestly.</p></details>`
    const use = run(async () => { p = await api('set_ia', $('#ia').value); $('#toast').className = ''; grade(); $('#ia').focus() })
    $('#iaok').onclick = use; $('#ia').onkeydown = e => { if (e.key === 'Enter') use() }
  }
  grade()
  const pc = t => t.marks ? Math.round(100 * t.earned / t.marks) + '%' : ''
  $('#topics').innerHTML = `<h2>By topic</h2><p class="soft">Your last eight questions in each topic. Open a topic to see its subtopics.</p>${p.topics.map(t => `<details class="topic"><summary><span class="nm">${esc(t.name)}</span>${track(t.earned, t.marks)}<span class="num pc">${pc(t)}</span><span class="soft">${t.n ? `${t.earned} of ${t.marks} marks` : 'Nothing marked yet'}${t.change ? `, ${t.change[1] > t.change[0] ? 'up' : 'down'} from ${t.change[0]}%` : ''}</span></summary>
      <table><thead><tr><th>Subtopic</th><th class="n">Last five questions</th><th class="n">Last done</th><th></th></tr></thead><tbody>${t.subs.map(s => `<tr><td>${esc(s.name)}</td><td class="n num">${s.marks ? `${s.earned} / ${s.marks}` : ''}</td><td class="n">${esc(s.last) || '<span class="soft">Not tried</span>'}</td><td class="n">${s.types ? `<button class="link" data-one="${s.code}" aria-label="Practise ${esc(s.name)}">Practise</button>` : '<span class="soft">Not written yet</span>'}</td></tr>`).join('')}</tbody></table></details>`).join('')}
    ${p.marked ? `<div class="by">${p.papers.filter(x => x.marks).map(x => `<div class="barrow wide"><span>Paper ${x.paper} style</span>${track(x.earned, x.marks)}<span class="num">${x.earned} / ${x.marks}</span></div>`).join('')}</div>` : ''}`
  $$('#topics [data-one]').forEach(b => { b.onclick = run(async () => { b.disabled = true; try { await question((await api('start_weak', 3, b.dataset.one)).id) } finally { b.disabled = false } }) })
  history(p.history)
})
function history (h) {
  const box = $('#hist'); if (h.length < 3) { box.hidden = !h.length; box.innerHTML = h.length ? '<h2>Over time</h2><p class="soft">A chart appears here after three practices or papers.</p>' : ''; return }
  const W = 850, H = 210, L = 44, R = 14, T = 12, B = 30, x = i => L + (W - L - R) * (h.length === 1 ? .5 : i / (h.length - 1)), y = v => T + (H - T - B) * (1 - v)
  const run3 = h.map((_, i) => { let e = 0, m = 0; for (let k = i; k >= 0 && m < 100; k--) { e += h[k].earned; m += h[k].marks } return e / m })
  const mark = (d, i) => { const c = [x(i), y(d.earned / d.marks)]; return `<g class="pt" tabindex="0" role="button" data-k="${i}" aria-label="${esc(d.title)}, ${esc(d.when)}, ${d.earned} of ${d.marks}"><circle cx="${c[0]}" cy="${c[1]}" r="14" fill="transparent"/>${d.exam ? `<rect x="${c[0] - 5}" y="${c[1] - 5}" width="10" height="10" class="mk"/>` : `<circle cx="${c[0]}" cy="${c[1]}" r="5" class="mk"/>`}</g>` }
  box.innerHTML = `<h2>Over time</h2><p class="soft">Each mark is one practice or paper, oldest on the left. Click one to open it.</p><div class="plot"><svg viewBox="0 0 ${W} ${H}" role="group" aria-label="Percentage of marks in each practice and paper">
    ${[0, .5, 1].map(v => `<line x1="${L}" x2="${W - R}" y1="${y(v)}" y2="${y(v)}" class="grid"/><text x="${L - 8}" y="${y(v) + 4}" text-anchor="end">${v * 100}%</text>`).join('')}
    <text x="${L}" y="${H - 6}">${esc(h[0].when)}</text><text x="${W - R}" y="${H - 6}" text-anchor="end">${esc(h.at(-1).when)}</text>
    <polyline class="avg" points="${run3.map((v, i) => `${x(i)},${y(v)}`).join(' ')}"/>${h.map(mark).join('')}</svg><div class="tip" hidden></div></div>
    <p class="key"><span class="c"></span> practice ${h.some(d => d.exam) ? '<span class="s"></span> exam paper ' : ''}<span class="l"></span> average of your latest 100 marks at the time</p>`
  const tip = $('.tip', box)
  $$('.pt', box).forEach(g => { const d = h[g.dataset.k]
    const on = () => { tip.innerHTML = `<b>${Math.round(100 * d.earned / d.marks)}%</b> ${esc(d.title)}<br>${d.earned} of ${d.marks} marks, ${esc(d.when)}`; tip.hidden = false; const i = +g.dataset.k, l = 100 * x(i) / W; tip.style.left = l + '%'; tip.style.top = 100 * y(d.earned / d.marks) / H + '%'; tip.className = 'tip' + (l > 75 ? ' r' : l < 25 ? ' f' : '') + (d.earned / d.marks > .6 ? ' u' : '') }
    g.onmouseenter = g.onfocus = on; g.onmouseleave = g.onblur = () => { tip.hidden = true }; g.onclick = () => summary(d.id); g.onkeydown = e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); summary(d.id) } } })
}

const pdf = run(async function (sid, what, open) {
  if (what === 'markscheme' && open && !await ask('<h2>Some questions are not marked yet</h2><p>The markscheme shows the answers to every question.</p>', 'Save markscheme')) return
  const b = $$('[data-pdf], [data-print]'); b.forEach(x => { x.disabled = true }); toast('Making the PDF', null, 60000)
  try {
    const r = await api('export', sid, what)
    toast(`<span>Saved in Documents, HL Papers: ${esc(r.name)}</span><button class="link" id="o1">Open</button><button class="link" id="o2">Show folder</button>`, () => { $('#o1').onclick = () => api('show', r.name); $('#o2').onclick = () => api('show', '') }, 15000)
  } finally { b.forEach(x => { x.disabled = false }) }
})
const report = run(async function (sid, i) {
  const d = await ask('<h2>Report a problem</h2><p>This type of question will not appear again unless you put it back. You can finish this one or leave it.</p><label class="lab" for="note">What looks wrong? (optional)</label><textarea id="note" rows="3"></textarea>', 'Remove this question type')
  if (!d) return
  await api('report', sid, i, $('#note').value); toast('Removed. You can put it back from the start screen.')
})
const hidden = run(async function () {
  const show = async l => {
    await screen(`<div class="res"><article class="sheet"><h1>Removed question types</h1><p class="soft" style="margin:8px 0 18px">These do not appear in new practices.</p>${l.length ? `<table><tbody>${l.map((x, k) => `<tr><td><b>${esc(x.title)}</b><br><span class="soft">${esc(x.when)}${x.note ? ': ' + esc(x.note) : ''}</span></td><td class="n"><button class="btn" data-see="${k}">See the question</button> <button class="btn" data-back="${k}">Put back</button></td></tr>`).join('')}</tbody></table>` : '<p>Nothing is removed.</p>'}</article></div>`, '<span class="where">Removed question types</span>')
    $$('[data-see]').forEach(b => { b.onclick = () => question(l[b.dataset.see].session, l[b.dataset.see].idx) })
    $$('[data-back]').forEach(b => { b.onclick = run(async () => show(await api('unhide', l[b.dataset.back].family, l[b.dataset.back].route))) })
  }
  show(await api('hidden'))
})
const proof = run(async function () {
  const d = await api('proof')
  await screen(`<div class="res"><article class="sheet"><h1>How the questions were checked</h1><p class="soft" style="margin:4px 0 14px">Version ${esc(d.version)}, ${esc(d.date)}</p><p style="max-width:68ch">${esc(d.lead)}</p>
    ${d.sections.map(s => `<section class="proof"><h2>${esc(s.h)}</h2>${(s.p || []).map(t => `<p>${esc(t)}</p>`).join('')}${s.rows ? `<table><tbody>${s.rows.map(([a, b, c]) => `<tr><td>${esc(a)}</td><td>${esc(b)}</td><td class="v">${esc(c)}</td></tr>`).join('')}</tbody></table>` : ''}</section>`).join('')}
    </article><div class="acts"><button class="btn" data-pdf="proof">Save as PDF</button></div></div>`)
  $('[data-pdf]').onclick = () => pdf(0, 'proof')
})
let A = new Map()
home().then(() => { A = new Map(H ? H.advice : []) })
