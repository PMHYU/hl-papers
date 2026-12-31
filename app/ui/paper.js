window.alignMarks = function (root, scale = 1) {
  const base = el => { const s = document.createElement('span'); s.style.cssText = 'display:inline-block;width:0;height:0'; el.append(s)
    const y = s.getBoundingClientRect().bottom; s.remove(); return y }
  for (const m of root.querySelectorAll('.pm, .mk')) { if (!m.textContent) continue
    m.style.marginTop = 0
    const t = m.previousElementSibling, last = t.querySelector(':scope > p:last-of-type') || t
    m.style.marginTop = Math.max(0, base(last) - base(m)) / scale + 'px' }
}
window.layoutPaper = async function (root, blocks, running) {
  root.className = 'paper'
  const tmp = document.createElement('div'); tmp.style.cssText = 'width:172mm;position:absolute;visibility:hidden'
  tmp.innerHTML = blocks.join(''); root.append(tmp)
  await MathJax.startup.promise; await MathJax.typesetPromise([tmp])
  for (const t of tmp.querySelectorAll('table.data')) if (t.offsetWidth > t.parentNode.clientWidth) t.classList.add('tight')
  alignMarks(tmp)
  let body, n = 0
  const page = () => { const p = document.createElement('div'); p.className = 'page'; n++
    p.innerHTML = `<div class="top"><span></span><span>${n > 1 ? '– ' + n + ' –' : ''}</span><span>${n > 1 ? running : ''}</span></div><div class="body"></div>`
    root.append(p); body = p.querySelector('.body') }
  const over = () => body.scrollHeight > body.clientHeight + 1
  const warnings = []
  { const c = tmp.cloneNode(true); c.querySelectorAll('mjx-container').forEach(e => e.remove())
    const w = c.textContent.match(/.{0,30}[$\\⟦{].{0,30}/); if (w) warnings.push('raw LaTeX on the page: ' + w[0]) }
  page()
  for (const el of [...tmp.children]) {
    const d = el.dataset, next = el.nextElementSibling
    if ((d.new || d.page) && body.children.length) page()
    if (d.fill) {
      body.append(el); if (over()) { page(); body.append(el) }
      const mm = el.getBoundingClientRect().width / 160, h = el.clientHeight / mm
      el.style.flex = 'none'; el.style.height = (Math.floor((h - 5) / 9) * 9 + 4) * mm + 'px'
      page(); continue
    }
    body.append(el)
    if (over() && body.children.length > 1) {
      const move = [el]
      while (body.children.length > move.length + 1 && body.children[body.children.length - move.length - 1].dataset.keep) move.unshift(body.children[body.children.length - move.length - 1])
      const lone = el.classList.contains('part') && (!next || next.dataset.q !== d.q)
      if (lone && move.length === 1 && body.children.length > 4) {
        do move.unshift(body.children[body.children.length - move.length - 1])
        while (body.children.length > move.length + 3 && body.children[body.children.length - move.length - 1].dataset.keep) }
      const on = move[0].dataset.q, before = body.children[body.children.length - move.length - 1], old = body.parentNode
      const split = on && before && before.dataset.q === on
      page()
      if (split) { old.insertAdjacentHTML('beforeend', '<div class="cont">(This question continues on the following page)</div>')
        body.insertAdjacentHTML('beforeend', `<div class="contd" data-keep="1">(Question ${on} continued)</div>`) }
      body.append(...move)
    }
    if (over()) warnings.push('block taller than page ' + n)
    for (const s of el.querySelectorAll('mjx-container')) if (s.getBoundingClientRect().right > body.getBoundingClientRect().right + 1) warnings.push('wide maths on page ' + n + ': ' + el.textContent.slice(0, 60))
    if (el.querySelector('mjx-merror, [data-mjx-error], [fill="red"]')) warnings.push('bad LaTeX: ' + el.innerHTML.slice(0, 200))
    if (d.page) page()
  }
  if (!body.children.length) { body.parentNode.remove(); n-- }
  tmp.remove()
  return { pages: n, warnings }
}
