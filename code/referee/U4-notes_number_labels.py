# numbers of labels in a version of the paper (own small numbering program; checked against numbers.txt for the present text)
import re, sys
def numbers(tex):
    src='\n'.join(re.sub(r'(^|[^\\])%.*$',r'\1',l) for l in tex.split('\n'))
    body=src[src.index('\\begin{document}'):src.index('\\end{document}')]
    THM=['theorem','lemma','proposition','corollary','conjecture','definition','remark','example']
    pat=re.compile(r'\\(sub)?section(\*)?\{|\\begin\{([a-z]+\*?)\}|\\end\{([a-z]+\*?)\}|\\label\{([^}]+)\}|\\\\|\\nonumber|\\notag|\\item')
    sec=sub=th=eq=0; tgt=None; out={}; stack=[]; pending=None
    # rows of align: a row is numbered unless nonumber
    i=0
    for m in pat.finditer(body):
        s=m.group(0)
        if s.startswith('\\section{'): sec+=1; sub=0; th=0; tgt=('Section',str(sec))
        elif s.startswith('\\subsection{'): sub+=1; tgt=('Section','%d.%d'%(sec,sub))
        elif s.startswith('\\subsection*') or s.startswith('\\section*'): pass
        elif m.group(3):
            e=m.group(3); 
            if e in THM: th+=1; tgt=(e.capitalize(),'%d.%d'%(sec,th))
            elif e=='equation': eq+=1; stack.append((e,tgt)); tgt=('eq',str(eq))
            elif e=='align': eq+=1; stack.append((e,tgt)); tgt=('eq',str(eq)); depth=0
            else: stack.append((e,tgt))
        elif m.group(4):
            e=m.group(4)
            if e in THM: pass
            elif stack: 
                x=stack.pop(); 
                if e in('equation','align'): tgt=x[1]
        elif s=='\\\\':
            if stack and stack[-1][0]=='align': eq+=1; tgt=('eq',str(eq))
        elif s in('\\nonumber','\\notag'):
            if stack and stack[-1][0]=='align': eq-=1
        elif m.group(5): out[m.group(5)]=tgt
    return out
if __name__=='__main__':
    o=numbers(open(sys.argv[1],encoding='utf-8').read())
    for k,v in o.items(): print(k,v[0],v[1])
