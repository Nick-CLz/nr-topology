import re,sys
sys.argv=['x']; src=open('code/referee/U4-notes_closure.py').read().split("ax=re.findall")[0]
exec(src)
L='lean'
for a in re.findall(r'#print axioms (\S+)',open(L+'/Axioms.lean',encoding='utf-8').read()):
    if 'AsStated' in a: continue
    if a in decl: print(decl[a][0]+': '+decl[a][2].strip()+'\n')
    else: print('MISSING',a)
