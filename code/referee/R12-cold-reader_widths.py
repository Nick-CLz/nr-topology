#!/usr/bin/env python3
"""R12-cold-reader: which displays of paper/main.tex are wider than the text block of amsart (11pt, a4paper, margin 1.15in)?

    python3 R12-cold-reader_widths.py <path of a Chromium-type browser>

There is no TeX here.  The rendered copy paper/main.html contains every display, set by KaTeX with fonts that have the
metrics of Computer Modern.  The script measures the natural width of each display in em, subtracts everything TeX could
gain by shrinking the space around binary operators at the outer level of the formula (\\medmuskip = 4mu plus 2mu minus 4mu,
only in \\[..\\] and equation, not in align), and compares with the text width 431.3pt = 39.39em at 10.95pt.
Scripts are 8/10.95 = 0.73 of the text size in LaTeX and 0.70 in KaTeX, so the true widths are slightly larger."""
import html, json, os, re, subprocess, sys, tempfile
root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
tex = open(os.path.join(root, 'paper', 'main.tex'), encoding='utf-8').read()
page = open(os.path.join(root, 'paper', 'main.html'), encoding='utf-8').read()
W = (210 / 25.4 * 72.27 - 2 * 1.15 * 72.27) / 10.95
JS = """<script>document.fonts.ready.then(()=>{const out=[];
document.querySelectorAll('.display').forEach((d,i)=>{const k=d.querySelector('.katex-html');
 const fs=parseFloat(getComputedStyle(d.querySelector('.katex')).fontSize);let w=0,shr=0;
 k.querySelectorAll(':scope > .base').forEach(b=>{w+=b.getBoundingClientRect().width;
  b.querySelectorAll(':scope > .mspace').forEach(s=>{if(s.style.marginRight==='0.2222em')shr+=0.2222})});
 const t=k.querySelector('.tag');out.push({i:i,w:w/fs,shr:shr,tag:t?t.getBoundingClientRect().width/fs:0})});
document.body.innerHTML='<pre id="RESULT"></pre>';document.getElementById('RESULT').textContent=JSON.stringify(out)})</script>"""
page = page.replace('max-width: 172mm', 'max-width: 4000mm').replace('</body></html>', JS + '</body></html>')
with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
    f = os.path.join(tmp, 'measure.html')
    open(f, 'w', encoding='utf-8').write(page)
    r = subprocess.run([sys.argv[1], '--headless=new', '--disable-gpu', '--no-first-run', '--user-data-dir=' + os.path.join(tmp, 'profile'),
                        '--window-size=5000,3000', '--virtual-time-budget=20000', '--dump-dom', 'file://' + f], capture_output=True, text=True, timeout=110)
data = json.loads(html.unescape(re.search(r'<pre id="RESULT">(.*?)</pre>', r.stdout, re.S).group(1)))
clean = '\n'.join(re.sub(r'(?<!\\)%.*', '', l) for l in tex.split('\n'))
start = clean.index('\\begin{document}')
src = [(clean.count('\n', 0, m.start()) + 1, m.group(0)) for m in re.finditer(r'\\\[|\\begin\{(?:equation|align)\*?\}', clean) if m.start() > start]
assert len(src) == len(data), (len(src), len(data))
print(f'text width {W:.2f} em; {len(data)} displays')
over = 0
for (line, kind), d in zip(src, data):
    shrink = 0 if 'align' in kind else d['shr']
    low = d['w'] - shrink
    if low > W:
        over += 1
        print(f'line {line:5d} {kind:18s} natural {d["w"]:5.1f} em, shrunk {low:5.1f} em: too wide by {(low - W) * 10.95:4.0f} pt')
    elif d['w'] > W:
        print(f'line {line:5d} {kind:18s} natural {d["w"]:5.1f} em, shrunk {low:5.1f} em: fits only with compressed operator spacing')
    elif d['tag'] and low + d['tag'] + 0.5 > W:
        print(f'line {line:5d} {kind:18s} natural {d["w"]:5.1f} em + tag {d["tag"]:.1f} em: number goes to a separate line')
print(over, 'displays are too wide')
