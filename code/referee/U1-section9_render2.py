import warnings; warnings.filterwarnings('ignore')
import fitz
d = fitz.open('lean/scratch/ref/final/paper.pdf')
for i in range(31, 38):
    p = d[i]; pix = p.get_pixmap(matrix=fitz.Matrix(1.9, 1.9)); pix.save(f'p{i+1}.png'); print(i+1, pix.width, pix.height)
