import re,sys
# print the statements (up to the first ':=' at depth 0) of all theorems/lemmas/defs of a Lean file
def run(fn, full_defs=True):
    s=open(fn,encoding='utf-8').read()
    L=s.split('\n')
    pat=re.compile(r'^(?:@\[[^\]]*\]\s*)?(?:private |protected |noncomputable |nonrec )*(theorem|lemma|def|abbrev|structure|inductive|class|instance|irreducible_def)\b')
    i=0
    while i<len(L):
        m=pat.match(L[i])
        if m:
            # docstring directly above
            j=i-1; doc=[]
            if j>=0 and L[j].rstrip().endswith('-/'):
                while j>=0 and '/--' not in L[j]: doc.append(L[j]); j-=1
                if j>=0: doc.append(L[j])
                doc.reverse()
            kind=m.group(1)
            # gather until blank line
            blk=[]; k=i
            while k<len(L) and L[k].strip()!='': blk.append(L[k]); k+=1
            txt='\n'.join(blk)
            if kind in('theorem','lemma','instance'):
                depth=0; out=''; p=0
                while p<len(txt):
                    c=txt[p]
                    if c in '([{⟨': depth+=1
                    if c in ')]}⟩': depth-=1
                    if depth==0 and txt.startswith(':=',p): break
                    if depth==0 and txt.startswith('\n  | ',p): break
                    out+=c; p+=1
                txt=out
            print('L%d'%(i+1)); 
            if doc: print('\n'.join(doc))
            print(txt); print()
            i=k
        else: i+=1
for f in sys.argv[1:]:
    print('=================',f); run(f)
