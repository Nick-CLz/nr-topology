#!/usr/bin/env node
/* Typeset the paper without a TeX installation: LaTeX subset -> HTML with KaTeX (fonts embedded).
   node render_paper.js <katex dist folder> <paper.tex> <out.html>
   Every formula is parsed with throwOnError, so this is also a syntax check of all mathematics in the paper.
   The HTML can be printed to PDF with any browser.  The LaTeX file remains the reference version. */
'use strict'
const fs = require('fs'), path = require('path')
const [, , katexDir, texFile, outFile] = process.argv
const katexJs = ['katex.min.js', 'katex.js'].map(f => path.join(katexDir, f)).find(f => fs.existsSync(f))
const katex = require(katexJs)
let src = fs.readFileSync(texFile, 'utf8').split('\n').map(l => l.replace(/(^|[^\\])%.*$/, '$1')).join('\n')

// ---------------------------------------------------------------- preamble
const macros = {}
function braceArg(s, i) {                     // s[i] === '{' : returns [content, index after closing brace]
  let d = 0
  for (let j = i; j < s.length; j++) {
    if (s[j] === '\\') { j++; continue }
    if (s[j] === '{') d++
    else if (s[j] === '}' && --d === 0) return [s.slice(i + 1, j), j + 1]
  }
  throw new Error('unbalanced brace at ' + s.slice(i, i + 60))
}
for (const m of src.matchAll(/\\newcommand\{(\\\w+)\}(?:\[\d\])?(?=\{)/g)) macros[m[1]] = braceArg(src, m.index + m[0].length)[0]
for (const m of src.matchAll(/\\DeclareMathOperator\{(\\\w+)\}(?=\{)/g)) macros[m[1]] = '\\operatorname{' + braceArg(src, m.index + m[0].length)[0] + '}'
const tm = src.match(/\\title(\[[^\]]*\])?(?=\{)/)
const title = braceArg(src, tm.index + tm[0].length)[0]
const am = src.match(/\\author(?=\{)/)
const author = braceArg(src, am.index + am[0].length)[0]
const dm = src.match(/\\date\{([^}]*)\}/), date = dm && !dm[1].includes('\\today') ? dm[1] : ''
let body = src.slice(src.indexOf('\\begin{document}') + 16, src.indexOf('\\end{document}')).replace('\\maketitle', '')

// ---------------------------------------------------------------- helpers
const esc = s => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;')
let formulas = 0, failures = 0
function math(tex, display) {
  formulas++
  try { return katex.renderToString(tex, { displayMode: display, throwOnError: true, strict: 'ignore', macros: { ...macros }, output: 'html' }) }
  catch (e) { failures++; console.log('FORMULA PROBLEM: ' + e.message + '\n   in: ' + tex.slice(0, 200)); return '<code>' + esc(tex) + '</code>' }
}
const labels = {}                              // label -> {text, id}
let secNo = 0, subNo = 0, thmNo = 0, eqNo = 0, target = null, ids = 0
const THM = { theorem: 'Theorem', lemma: 'Lemma', proposition: 'Proposition', corollary: 'Corollary', conjecture: 'Conjecture', definition: 'Definition', remark: 'Remark', example: 'Example' }
const roman = n => ['', 'i', 'ii', 'iii', 'iv', 'v', 'vi', 'vii', 'viii', 'ix', 'x'][n]
const bibKeys = [...body.matchAll(/\\bibitem\{([^}]+)\}/g)].map(m => m[1])
const accents = { '"': '\u0308', "'": '\u0301', '`': '\u0300', '^': '\u0302', '~': '\u0303', 'H': '\u030b', 'v': '\u030c', 'c': '\u0327' }

function inline(s) {                           // text without paragraph breaks and without block environments
  let out = '', i = 0
  const cmdArg = (k) => { while (s[k] === ' ') k++; return braceArg(s, k) }
  while (i < s.length) {
    const c = s[i], rest = s.slice(i)
    let m
    if (c === '$') {
      let j = i + 1; while (s[j] !== '$' || s[j - 1] === '\\') { j++; if (j > s.length) throw new Error('unclosed $: ' + rest.slice(0, 80)) }
      let html = math(s.slice(i + 1, j), false); i = j + 1
      const p = s.slice(i).match(/^[.,;:)\]!?'\u2019-]+(?![-])/)   // punctuation stays with the last box of the formula, an opening bracket with the first one
      if (p && html.endsWith('</span></span></span>')) { html = html.slice(0, -21) + esc(p[0].replace(/'/g, '\u2019')) + '</span></span></span>'; i += p[0].length }
      const o = out.match(/[(\[\u201c]$/)
      if (o && html.includes('<span class="base">')) { out = out.slice(0, -1); html = html.replace('<span class="base">', '<span class="base">' + o[0]) }
      out += html; continue
    }
    if (c === '\\') {
      if ((m = rest.match(/^\\(emph|textit|textbf|textup|textrm|texttt)(?=\{)/))) {
        const [a, j] = cmdArg(i + m[0].length); const tag = { emph: 'em', textit: 'em', textbf: 'strong', textup: 'span class="up"', textrm: 'span class="up"', texttt: 'code' }[m[1]]
        out += `<${tag}>${inline(a)}</${tag.split(' ')[0]}>`; i = j; continue
      }
      if ((m = rest.match(/^\\url\{([^}]+)\}/))) { out += `<a href="${m[1]}"><code>${esc(m[1]).replace(/([/.])(?=\w)/g, '$1<wbr>')}</code></a>`; i += m[0].length; continue }
      if (/^\\texorpdfstring\{/.test(rest)) { const [a, j] = cmdArg(i + 15), [, k] = cmdArg(j); out += inline(a); i = k; continue }
      if ((m = rest.match(/^\\(eqref|ref)\{([^}]+)\}/))) { out += `\u0001${m[1]}|${m[2]}\u0002`; i += m[0].length; continue }
      if ((m = rest.match(/^\\cite(?:\[([^\]]*)\])?\{([^}]+)\}/))) {
        const ks = m[2].split(',').map(k => { const n = bibKeys.indexOf(k.trim()) + 1; if (!n) throw new Error('citation ' + k); return `<a href="#bib${n}">${n}</a>` })
        out += '[' + ks.join(', ') + (m[1] ? ', ' + inline(m[1]) : '') + ']'; i += m[0].length; continue
      }
      if ((m = rest.match(/^\\label\{([^}]+)\}/))) { if (!target) throw new Error('label without target ' + m[1]); labels[m[1]] = target; i += m[0].length; continue }
      if ((m = rest.match(/^\\(["'`^~])\{?(\\i|[A-Za-z])\}?/)) || (m = rest.match(/^\\([Hvc])\{(\\i|[A-Za-z])\}/))) { out += ((m[2] === '\\i' ? 'i' : m[2]) + accents[m[1]]).normalize('NFC'); i += m[0].length; continue }
      if ((m = rest.match(/^\\(S|dots|ldots|textemdash)(?![A-Za-z]) ?/))) { out += { S: '§', dots: '…', ldots: '…', textemdash: '—' }[m[1]]; i += m[0].length; continue }
      if ((m = rest.match(/^\\([,;: ])/))) { out += m[1] === ' ' ? ' ' : '\u2009'; i += 2; continue }
      if ((m = rest.match(/^\\([&%#_{}$])/))) { out += esc(m[1]); i += 2; continue }
      if (rest.startsWith('\\\\')) { out += '<br>'; i += 2; continue }
      if ((m = rest.match(/^\\(noindent|medskip|smallskip|bigskip|newblock|centering|small)(?![A-Za-z]) ?/))) { i += m[0].length; continue }
      throw new Error('unknown command in text: ' + rest.slice(0, 60))
    }
    if (rest.startsWith('---')) { out += '—'; i += 3; continue }
    if (rest.startsWith('--')) { out += '–'; i += 2; continue }
    if (rest.startsWith('``')) { out += '“'; i += 2; continue }
    if (rest.startsWith("''")) { out += '”'; i += 2; continue }
    if (c === "'") { out += '’'; i++; continue }
    if (c === '~') { out += '\u00a0'; i++; continue }
    if (c === '{' || c === '}') { i++; continue }
    out += esc(c); i++
  }
  return out
}

function display(env, content) {
  content = content.trim()
  if (env === '[' || env === 'equation*') return `<div class="display">${math(content, true)}</div>`
  if (env === 'equation') {
    const n = ++eqNo, id = 'eq' + n
    content = content.replace(/\\label\{([^}]+)\}/g, (_, l) => { labels[l] = { text: String(n), id }; return '' })
    return `<div class="display" id="${id}">${math(content.trim() + `\\tag{${n}}`, true)}</div>`
  }
  if (env === 'align*') return `<div class="display">${math('\\begin{align*}' + content + '\\end{align*}', true)}</div>`
  // align: number every row; rows are separated by \\ at brace/environment depth 0
  const rows = []; let d = 0, last = 0
  for (let i = 0; i < content.length; i++) {
    if (content.startsWith('\\begin{', i) || content[i] === '{') d++
    if (content.startsWith('\\end{', i) || content[i] === '}') d--
    if (content[i] === '\\' && content[i + 1] === '\\') { if (d === 0) { rows.push(content.slice(last, i)); last = i + 2 } i++ }
  }
  rows.push(content.slice(last))
  let first = null
  const t = rows.map(r => {
    if (/\\(nonumber|notag)/.test(r)) return r.replace(/\\(nonumber|notag)/g, '\\nonumber')
    const n = ++eqNo; first = first || n
    r = r.replace(/\\label\{([^}]+)\}/g, (_, l) => { labels[l] = { text: String(n), id: 'eq' + first }; return '' })
    return r + `\\tag{${n}}`
  }).join('\\\\')
  return `<div class="display" id="eq${first}">${math('\\begin{align}' + t + '\\end{align}', true)}</div>`
}

function findEnd(s, i, env) {                  // i just after \begin{env}; returns index of matching \end{env}
  const re = new RegExp(`\\\\(begin|end)\\{${env.replace('*', '\\*')}\\}`, 'g'); re.lastIndex = i
  let d = 1, m
  while ((m = re.exec(s))) { d += m[1] === 'begin' ? 1 : -1; if (!d) return m.index }
  throw new Error('no end of ' + env)
}

// headings: KaTeX hides its formulas from the accessibility tree, from which the browser makes the bookmarks of the PDF
const heading = a => inline(a).replace(/ aria-hidden="true"/g, '')
const BLOCK = /\\begin\{([a-z]+\*?)\}|\\\[|\\(sub)?section(\*)?(?=\{)|\n[ \t]*\n/g
function blocks(s) {
  let out = '', buf = '', i = 0
  const flushText = () => { if (buf.trim()) out += `<div class="par">${buf.trim()}</div>`; buf = '' }
  while (i < s.length) {
    BLOCK.lastIndex = i
    const m = BLOCK.exec(s)
    if (!m) { buf += inline(s.slice(i)); break }
    buf += inline(s.slice(i, m.index)); i = m.index + m[0].length
    if (m[0].trim() === '') { flushText(); continue }
    if (m[0] === '\\[') { const j = s.indexOf('\\]', i); buf += display('[', s.slice(i, j)); i = j + 2; continue }
    if (m[0].includes('section')) {
      flushText(); const [a, j] = braceArg(s, i); i = j
      if (m[2] && m[3]) out += `<h3>${heading(a)}</h3>`
      else if (m[2]) { subNo++; target = { text: `${secNo}.${subNo}`, id: 'sub' + secNo + '-' + subNo }; out += `<h3 id="${target.id}">${secNo}.${subNo}. ${heading(a)}</h3>` }
      else { secNo++; subNo = 0; thmNo = 0; target = { text: String(secNo), id: 'sec' + secNo }; out += `<h2 id="${target.id}">${secNo}. ${heading(a)}</h2>` }
      continue
    }
    const env = m[1], end = findEnd(s, i, env); let inner = s.slice(i, end); i = end + `\\end{${env}}`.length
    if (/^(equation|align)\*?$/.test(env)) { buf += display(env, inner); continue }
    flushText()
    let opt = null; const om = inner.match(/^\s*\[/)
    if (om && env !== 'thebibliography') { let d = 0, j = om[0].length - 1, k = j; for (; k < inner.length; k++) { if (inner[k] === '{') d++; if (inner[k] === '}') d--; if (inner[k] === ']' && d === 0) break } opt = inner.slice(j + 1, k); inner = inner.slice(k + 1) }
    if (THM[env]) {
      thmNo++; const id = `thm${secNo}-${thmNo}`; target = { text: `${secNo}.${thmNo}`, id }
      const head = `<span class="head">${THM[env]} ${secNo}.${thmNo}${opt ? ` <span class="opt">(${inline(opt)})</span>` : ''}.</span> `
      out += `<div class="thm ${env === 'remark' || env === 'definition' || env === 'example' ? 'def' : 'it'}" id="${id}">${blocks(inner).replace(/^<div class="par">/, '<div class="par">' + head).replace(/^(?!<div class="par">)/, head)}</div>`
    } else if (env === 'proof') {
      out += `<div class="proof"><span class="phead">${opt ? inline(opt) : 'Proof'}.</span> ${blocks(inner).replace(/<\/div>$/, ' <span class="qed">□</span></div>')}</div>`
    } else if (env === 'enumerate') {
      const items = inner.split(/\\item(?![a-z])/).slice(1); const save = target
      const rom = /roman/.test(opt || ''), alph = /\(\\alph/.test(opt || '')
      out += '<ol class="enum">' + items.map((t, k) => { const n = rom ? `(${roman(k + 1)})` : alph ? `(${'abcdefghijklmnopqrstuvwxyz'[k]})` : /\(\\arabic/.test(opt || '') ? `(${k + 1})` : `${k + 1}.`; target = { text: n.replace(/\.$/, ''), id: (save ? save.id : 'x') + '-i' + k }; return `<li><span class="lab">${n}</span>${blocks(t)}</li>` }).join('') + '</ol>'
      target = save
    } else if (env === 'abstract') out += `<div class="abstract"><span class="ahead">Abstract.</span> ${blocks(inner)}</div>`
    else if (env === 'thebibliography') {
      inner = inner.replace(/^\s*\{[^}]*\}/, ''); const items = inner.split(/\\bibitem\{[^}]+\}/).slice(1)
      out += '<h2>References</h2><ol class="bib">' + items.map((t, k) => `<li id="bib${k + 1}"><span class="lab">[${k + 1}]</span>${inline(t.trim())}</li>`).join('') + '</ol>'
    } else throw new Error('unknown environment ' + env)
  }
  flushText()
  return out
}
let html = blocks(body)
html = html.replace(/\u0001(eqref|ref)\|([^\u0002]+)\u0002/g, (_, k, l) => {
  if (!labels[l]) throw new Error('undefined label ' + l)
  const t = labels[l].text; return `<a href="#${labels[l].id}">${k === 'eqref' ? `(${t})` : t}</a>`
})
let css = fs.readFileSync(path.join(katexDir, 'katex.min.css'), 'utf8')
css = css.replace(/src:([^;}]+)([;}])/g, (all, list, endc) => {
  const w = list.match(/url\(([^)]+\.woff2)\)/); if (!w) return all
  const f = path.join(katexDir, w[1].replace(/["']/g, '')); return `src:url(data:font/woff2;base64,${fs.readFileSync(f).toString('base64')}) format("woff2")${endc}`
})
const page = `<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>${title.replace(/\\\\/g, ' ').replace(/--/g, '–').replace(/\s+/g, ' ')}</title>
<style>${css}
@page { size: A4; margin: 21mm 19mm 20mm 19mm }
html { background: #fff; color: #111 }
body { font: 10.6pt/1.42 KaTeX_Main, "Times New Roman", Times, serif; max-width: 172mm; margin: 0 auto; padding: 8mm 4mm; hyphens: auto; text-align: justify; font-variant-ligatures: common-ligatures }
@media print { body { padding: 0 .6mm; max-width: none } a { color: inherit; text-decoration: none } }
.katex { font-size: 1em; text-indent: 0 } code { hyphens: none } .nb { white-space: nowrap }
.display { margin: .28em 0; padding: .27em 0; text-align: center; break-inside: avoid; break-before: avoid } .display .katex-display { margin: 0 } .par:has(+ .display) { margin-bottom: .28em; break-after: avoid } /* the padding keeps tall formulas inside their box, so that nothing is printed below a page break */
h1 { font-size: 15pt; text-align: center; line-height: 1.3; margin: 0 0 1.2em; font-weight: bold } .author { text-align: center; margin: 0 0 1.2em }
h2 { font-size: 11.6pt; text-align: center; margin: 1.7em 0 .7em; font-weight: bold; break-after: avoid } h3 { font-size: 10.6pt; margin: 1.2em 0 .4em; font-weight: bold; break-after: avoid }
.par { margin: 0 0 .55em; orphans: 2; widows: 2 } .thm { margin: .95em 0 } .thm.it { font-style: italic; word-spacing: .09em } .thm.it .up, .thm.it .head { font-style: normal } .head { font-weight: bold } .opt { font-weight: normal }
.proof { margin: .8em 0; position: relative } .phead { font-style: italic } .phead + .par { display: inline } .qed { float: right }
.proof > .par:first-of-type { display: inline } .proof > .par + .par { margin-top: .55em }
.abstract { margin: 0 10mm 1.6em; font-size: 9.7pt } .ahead { font-weight: bold } .ahead + .par { display: inline } .ahead + .par + .par { margin-top: .6em }
ol { list-style: none; padding: 0; margin: .4em 0 .6em } .thm > ol { break-before: avoid } ol.enum > li { position: relative; padding-left: 2.6em; margin: .3em 0 } ol.enum .lab { position: absolute; left: .5em; font-style: normal }
ol.bib > li { position: relative; padding-left: 2.4em; margin: .14em 0; font-size: 9.6pt; line-height: 1.32; text-align: left } ol.bib .lab { position: absolute; left: 0 } a { color: #1a4a8a; text-decoration: none }
</style></head><body><h1 role="none">${inline(title)}</h1>${author.trim() ? `<div class="author">${inline(author)}</div>` : ''}${date ? `<div class="author">${inline(date)}</div>` : ''}
${html}</body></html>`
fs.writeFileSync(outFile, page)
if (process.env.LABELS) fs.writeFileSync(process.env.LABELS, Object.keys(labels).map(l => l + ' ' + labels[l].text).join('\n') + '\n')   // optional list of the numbers
console.log(`${formulas} formulas parsed, ${failures} problems; ${secNo} sections, ${eqNo} numbered equations, ${Object.keys(labels).length} labels, ${bibKeys.length} references -> ${outFile}`)
process.exit(failures ? 1 : 0)
