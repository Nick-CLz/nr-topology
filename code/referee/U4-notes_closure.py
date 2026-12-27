# which project definitions does each theorem of Axioms.lean need (text analysis of the statements, transitively through definitions)
import re, os, glob
L='lean'
KW=r'(theorem|lemma|def|abbrev|instance|structure|inductive)'
head=re.compile(r'^(?:@\[[^\]]*\]\s*)*(?:(?:public|private|protected|noncomputable|nonrec|partial)\s+)*'+KW+r'\s+([^\s:({\[]+)')
decl={}  # full name -> (file, kind, statement text (for theorem up to := or by), full text)
def strip_comments(t):
    t=re.sub(r'/-.*?-/',lambda m:'\n'*m.group(0).count('\n'),t,flags=re.S)
    return re.sub(r'--.*','',t)
for f in sorted(glob.glob(L+'/NRConjecture/*.lean')):
    t=strip_comments(open(f,encoding='utf-8').read()); lines=t.split('\n'); ns=[]; i=0; cur=None
    blocks=[]
    for ln in lines:
        m=re.match(r'^namespace\s+(\S+)',ln)
        if m: ns.append(m.group(1)); cur=None; continue
        m=re.match(r'^end\s+(\S+)',ln)
        if m and ns: ns.pop(); cur=None; continue
        m=head.match(ln)
        if m: cur=['.'.join(ns),m.group(1),m.group(2),[ln]]; blocks.append(cur); continue
        if re.match(r'^(open|section|end|variable|universe|public|@\[expose|attribute|local|scoped|set_option)\b',ln): cur=None; continue
        if cur is not None: cur[3].append(ln)
    for nsn,kind,nm,ls in blocks:
        full=(nsn+'.'+nm) if nsn else nm; txt='\n'.join(ls)
        if kind in('theorem','lemma'):
            # statement: up to ':=' at depth 0
            d=0; k=0; end=len(txt)
            while k<len(txt)-1:
                c=txt[k]
                if c in '([{⟨': d+=1
                elif c in ')]}⟩': d-=1
                elif c==':' and txt[k+1]=='=' and d==0: end=k; break
                k+=1
            st=txt[:end]
        else: st=txt
        decl[full]=(os.path.basename(f)[:-5],kind,st)
defs={k:v for k,v in decl.items() if v[1] not in('theorem','lemma')}
def direct(full):
    f,kind,st=decl[full]; nsn=full.rsplit('.',1)[0]; out=set()
    toks=set(re.findall(r"[A-Za-zΑ-Ωα-ωₐ-ₜ_][A-Za-z0-9_'.α-ωΑ-Ω₀-₉]*",st))
    toks.discard(full.rsplit('.',1)[1])
    for t in toks:
        t=t.strip('.')
        parts=nsn.split('.')
        for j in range(len(parts),0,-1):
            c='.'.join(parts[:j])+'.'+t
            if c in defs and c!=full: out.add(c); break
        else:
            if t in defs and t!=full: out.add(t)
    return out
def closure(full):
    seen=set(); todo=[full]
    while todo:
        x=todo.pop()
        for y in direct(x):
            if y not in seen: seen.add(y); todo.append(y)
    return seen
ax=re.findall(r'#print axioms (\S+)',open(L+'/Axioms.lean',encoding='utf-8').read())
res={}
for a in ax:
    if a not in decl: print('missing',a); continue
    res[a]=closure(a); print('%-48s %-14s %s'%(a,decl[a][0],' '.join(sorted(x[3:] for x in res[a]))))
E18='potential ConstOnCircle IsRegularPolygon coef sys Gk E sysMap Sol rotSetoid enorm2 potentialR fourierR dir pairV pairVstar G expSum'.split()
intro=['constOnCircle_iff','const_on_circle_iff','not_const_of_real_exponent','cosine_sum_nonneg','cosine_sum_pos','cosine_sum_eq_exp','potential_expansion','constOnCircle_iff_E','sys_rotate','nondegenerate','nondegenerate_E','card_solutions','stability','exists_negative_shift','shift_range','constOnCircle_iff_of_ge_neg_one','shift_ge_of_forall','exists_irregular_of_lt_neg_one','shift_card_iff','shift_ge_of_card','stability_of_ge_neg_one','shift_exists_irregular','shift_infinite_of_even','regular_of_monotone','exists_irregular_zero']
u=set()
for a in intro: u|=res['NR.'+a]
print('\nintroduction needs',len(u),sorted(x[3:] for x in u))
v=set(u)
for a in ['regular_of_pair_test','regular_of_refined_pair_test','realExponent_iff','chord','regular_of_bounded_degree','exists_irregular_zero_of_bounded_degree']: v|=res['NR.'+a]
print('with Prop 3.1, Thm 7.4, Lemmas 8.6, 8.7, Prop 8.5:',len(v),sorted(x[3:] for x in v)); print('listed but not needed:',set(E18)-{x[3:] for x in v},' needed but not listed:',{x[3:] for x in v}-set(E18))
allneeded=set().union(*res.values())
readme=open(L+'/README.md',encoding='utf-8').read(); sec=readme[readme.index('## The definitions to read'):readme.index('## What is not covered')]
listed=set(re.findall(r'`([^`]+)`',sec))
print('needed by some listed theorem but not mentioned in the section:',sorted(x[3:] for x in allneeded if x[3:].replace('AsStated.','') not in listed))
# length of the definitions
def nlines(full): 
    st=decl[full][2]; return len([l for l in st.split('\n') if l.strip()])
print('lines of the',len(u),'definitions of the introduction:',sum(nlines(x) for x in u)); print('lines of the 18:',sum(nlines('NR.'+x) for x in E18)); print({x[3:]:nlines(x) for x in v})
