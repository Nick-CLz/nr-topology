# For the table in lean/README.md: does every named theorem exist, in the file that is named, and is it listed in Axioms.lean?
import re, os, glob
L='lean'
src={os.path.basename(f)[:-5]:open(f,encoding='utf-8').read() for f in glob.glob(L+'/NRConjecture/*.lean')}
decl={}
for f,t in src.items():
    ns=[]
    for line in t.split('\n'):
        m=re.match(r'\s*namespace\s+(\S+)',line)
        if m: ns.append(m.group(1))
        m=re.match(r'\s*end\s+(\S+)',line)
        if m and ns and ns[-1]==m.group(1): ns.pop()
        m=re.match(r'\s*(?:@\[[^\]]*\]\s*)*(?:(?:public|private|protected|noncomputable|nonrec|meta|unsafe|partial)\s+)*(theorem|lemma|def|abbrev|instance|structure)\s+([^\s:({\[]+)',line)
        if m:
            nm='.'.join(ns+[m.group(2)])
            decl.setdefault(nm,[]).append((f,m.group(1),line.strip()[:150]))
ax=re.findall(r'#print axioms (\S+)',open(L+'/Axioms.lean',encoding='utf-8').read())
print('axioms listed:',len(ax),'distinct',len(set(ax)))
for a in ax:
    if a not in decl: print('NOT FOUND in sources:',a)
readme=open(L+'/README.md',encoding='utf-8').read()
tab=[l for l in readme.split('\n') if l.startswith('|')]
names=set()
for l in tab[2:]:
    c=[x.strip() for x in l.strip('|').split(' | ')]
    paper,thms,files=c[0],c[1],c[2]
    ths=re.findall(r'`([^`]+)`',thms); fs=re.findall(r'`([^`]+)`',files)
    base=None
    print('\n*',paper[:90]); 
    used=set()
    for t in ths:
        if t.startswith('…'): 
            t=re.sub(r'(lemma_7_[56])_.*',r'\1',base)+t[1:]
        else: base=t
        full='NR.'+t
        names.add(full)
        d=decl.get(full)
        print('   ',full,'->',[x[0] for x in d] if d else 'MISSING', '' if full in ax else '   NOT IN Axioms.lean')
        if d: used|={x[0] for x in d}
    print('    files named:',fs,' declared in:',sorted(used),'' if used<=set(fs) else '  <-- file not named: '+str(used-set(fs)), ' extra named: '+str(set(fs)-used) if set(fs)-used else '')
print('\nIn Axioms.lean but not in the table:',[a for a in ax if a not in names])
print('In the table but not in Axioms.lean:',[a for a in names if a not in ax])
