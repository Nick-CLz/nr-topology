import re,collections
src=open('lean/scratch/ref/paper.tex',encoding='utf8').read().split('\n')
nums={}
for l in open('lean/scratch/ref/numbers.txt'):
    a=l.split()
    if len(a)==2: nums[a[0]]=a[1]
def strip(l):
    out='';i=0
    while i<len(l):
        if l[i]=='%' and (i==0 or l[i-1]!='\\'): break
        out+=l[i]; i+=1
    return out
L=[strip(l) for l in src]
envs=[];stack=[]
sec=None
for i,l in enumerate(L):
    for m in re.finditer(r'\\(begin|end)\{(theorem|lemma|proposition|corollary|remark|proof)\}(\[(?:[^\[\]]|\[[^\]]*\])*\])?|\\label\{([^}]*)\}|\\(section|subsection)\*?\{',l):
        if m.group(1)=='begin':
            stack.append(dict(kind=m.group(2),opt=m.group(3),start=i+1,label=None))
        elif m.group(1)=='end':
            e=stack.pop(); e['end']=i+1; envs.append(e)
        elif m.group(4) and stack and stack[-1]['label'] is None and stack[-1]['kind']!='proof' and not m.group(4).startswith('eq:'):
            stack[-1]['label']=m.group(4)
        elif m.group(5):
            envs.append(dict(kind=m.group(5),opt=l,start=i+1,end=i+1,label=None))
envs.sort(key=lambda e:e['start'])
def refs(a,b):
    r=[]
    for i in range(a-1,b):
        for m in re.finditer(r'\\(?:eq)?ref\{([^}]*)\}|\\cite(?:\[[^\]]*\])?\{([^}]*)\}',L[i]):
            x=m.group(1)
            if x: x=x+'('+nums.get(x,'?')+')'
            else: x='['+m.group(2)+']'
            if x not in r: r.append(x)
    return r
prev_end=0
for e in envs:
    # text between environments
    if e['start']-1>prev_end:
        r=refs(prev_end+1,e['start']-1)
        if r: print('   -- text',prev_end+1,'-',e['start']-1,':',', '.join(r))
    if e['kind'] in('section','subsection'):
        print('##',e['start'],e['opt'][:100])
    else:
        print(e['kind'],e['label'],nums.get(e['label'] or '',''),e['opt'] or '',e['start'],'-',e['end'],':',', '.join(refs(e['start'],e['end'])))
    prev_end=max(prev_end,e['end'])
