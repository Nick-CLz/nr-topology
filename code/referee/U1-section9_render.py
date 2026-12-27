import fitz, sys
d = fitz.open('lean/scratch/ref/final/paper.pdf')
print('pages', len(d))
hits = []
for i, p in enumerate(d):
    t = p.get_text()
    for key in ('9. Negative shifts', '9.1.', '9.2.', '9.3.', '9.4.', '9.5.', 'Lemma 9.3', 'Proposition 9.7', 'Remark 9.8'):
        if key in t: hits.append((i + 1, key))
print(hits)
