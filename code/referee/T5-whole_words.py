# counts the words of the abstracts: every inline formula is counted as one word
import re,sys
def words(t):
    t=re.sub(r'\\begin\{abstract\}|\\end\{abstract\}','',t)
    t=t.replace("Fej\\'er","Fejer").replace('---',' ').replace('--','-')
    t=re.sub(r'\$[^$]*\$',' FORMULA ',t)
    t=re.sub(r'\\emph\{([^}]*)\}',r'\1',t)
    w=[x for x in t.split() if re.search(r'[A-Za-z0-9]',x)]
    return w
def abstract(p):
    s=open(p,encoding='utf-8').read(); i=s.index('\\begin{abstract}'); j=s.index('\\end{abstract}'); return s[i:j]
for p in ('lean/scratch/ref/paper.tex','lean/scratch/paper/main_new.tex'):
    w=words(abstract(p)); print(p.split('/')[-1],len(w),'words, of these formulas',w.count('FORMULA')+sum('FORMULA' in x and x!='FORMULA' for x in w))
for p in sys.argv[1:]:
    w=words(open(p,encoding='utf-8').read()); print(p.split('/')[-1],len(w),'words, of these formulas',sum('FORMULA' in x for x in w))
