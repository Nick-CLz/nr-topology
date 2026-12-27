import re,sys,collections
src=open('lean/scratch/ref/paper.tex',encoding='utf8').read()
lines=src.split('\n')
# strip comments
def strip(l):
    out='';i=0
    while i<len(l):
        if l[i]=='%' and (i==0 or l[i-1]!='\\'): break
        out+=l[i]; i+=1
    return out
L=[strip(l) for l in lines]
nums={}
for l in open('lean/scratch/ref/numbers.txt'):
    a=l.split()
    if len(a)==2: nums[a[0]]=a[1]
labels={}
for i,l in enumerate(L):
    for m in re.finditer(r'\\label\{([^}]*)\}',l): labels[m.group(1)]=i+1
refs=collections.defaultdict(list)
for i,l in enumerate(L):
    for m in re.finditer(r'\\(?:eq)?ref\{([^}]*)\}',l): refs[m.group(1)].append(i+1)
print('labels',len(labels),'refs',len(refs))
print('undefined refs',[r for r in refs if r not in labels])
print('labels never referenced',[ (r,nums.get(r)) for r in labels if r not in refs])
print('labels not in numbers',[r for r in labels if r not in nums],'numbers not in labels',[r for r in nums if r not in labels])
cites=collections.defaultdict(list)
for i,l in enumerate(L):
    for m in re.finditer(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}',l):
        for c in m.group(1).split(','): cites[c.strip()].append(i+1)
bib=[m.group(1) for l in L for m in re.finditer(r'\\bibitem\{([^}]*)\}',l)]
print('bib',len(bib),'uncited',[b for b in bib if b not in cites],'undefined cites',[c for c in cites if c not in bib])
for b in bib: print('  ',b,cites[b])
print('sorted bib?',bib)
