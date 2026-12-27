#!/usr/bin/env python3
"""Layout of the reading copy: displays wider than the text block (they make the browser shrink all pages) and badly stretched lines.
    python3 check_layout.py <main.html> <path of a Chromium-type browser> [largest allowed stretch of a space, default 2.6]
The page is laid out at the width of the printed text; widths are measured in the browser."""
import html, json, os, re, subprocess, sys, tempfile
page = open(sys.argv[1], encoding='utf-8').read(); limit = float(sys.argv[3]) if len(sys.argv) > 3 else 2.6
JS = """<script>document.fonts.ready.then(()=>{const W=document.body.getBoundingClientRect(),cs=getComputedStyle(document.body);
const R=W.right-parseFloat(cs.paddingRight),w=R-W.left-parseFloat(cs.paddingLeft),out={wide:[],loose:[],width:w};
document.querySelectorAll('.display').forEach(d=>{const h=d.querySelector('.katex-html');let s=0;h.querySelectorAll(':scope > .base').forEach(b=>s+=b.getBoundingClientRect().width);
 h.querySelectorAll('.katex-display .base,.mtable').forEach(b=>s=Math.max(s,b.getBoundingClientRect().width));const t=h.querySelector('.tag');const e=t?t.getBoundingClientRect().width+8:0;
 if(s+2*e>d.getBoundingClientRect().width+0.5)out.wide.push([d.id||'',Math.round(s),Math.round(e),Math.round(d.getBoundingClientRect().width),d.textContent.slice(0,90)])});
const L=new Map();const tw=document.createTreeWalker(document.body,NodeFilter.SHOW_TEXT);
while(tw.nextNode()){const n=tw.currentNode;if(n.parentElement.closest('.katex,script,style,.display'))continue;const fs=parseFloat(getComputedStyle(n.parentElement).fontSize);
 for(const m of n.data.matchAll(/[ \\n]+/g)){const r=document.createRange();r.setStart(n,m.index);r.setEnd(n,m.index+m[0].length);for(const q of r.getClientRects()){if(q.width<1)continue;
  const block=n.parentElement.closest('.par,li,h1,h2,h3');const key=Math.round(q.bottom/6)+'|'+(block?[...document.querySelectorAll('.par,li,h1,h2,h3')].indexOf(block):0);
  const k=q.width/(0.333*fs);const o=L.get(key);if(!o||k>o[0])L.set(key,[k,(n.data.slice(Math.max(0,m.index-60),m.index+60)).replace(/\\s+/g,' ')])}}}
for(const [k,v] of L)if(v[0]>LIMIT)out.loose.push([Math.round(v[0]*10)/10,v[1]]);
document.body.innerHTML='<pre id="RESULT"></pre>';document.getElementById('RESULT').textContent=JSON.stringify(out)})</script>""".replace('LIMIT', str(limit))
page = re.sub(r'max-width: 172mm; margin: 0 auto; padding: 8mm 4mm', 'width: 170.8mm; margin: 0; padding: 0', page).replace('</body></html>', JS + '</body></html>')
with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
    f = os.path.join(tmp, 'measure.html'); open(f, 'w', encoding='utf-8').write(page)
    r = subprocess.run([sys.argv[2], '--headless=new', '--disable-gpu', '--no-first-run', '--user-data-dir=' + os.path.join(tmp, 'profile'), '--window-size=1200,3000',
                        '--virtual-time-budget=20000', '--dump-dom', 'file://' + f], capture_output=True, text=True, timeout=110)
d = json.loads(html.unescape(re.search(r'<pre id="RESULT">(.*?)</pre>', r.stdout, re.S).group(1)))
print(f"text width {d['width']:.0f} px; {len(d['wide'])} displays too wide, {len(d['loose'])} stretched lines (largest space over {limit} times the normal one)")
for x in d['wide']: print('WIDE ', x)
for x in sorted(d['loose'], reverse=True): print('LOOSE', x)
