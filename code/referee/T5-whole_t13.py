# compile test of the proposed abstract is not possible here without the class file; only a balance check of braces and dollars
s=open('code/referee/T5-whole_abstract_proposal.tex',encoding='utf-8').read()
print(s.count('{')==s.count('}'), s.count('$')%2==0, len(s))
