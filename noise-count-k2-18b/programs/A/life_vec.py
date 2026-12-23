"""Read the plotted spectra from the vector figures of the authors' own arXiv PDFs."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; pass
import pymupdf as fitz, collections
R=ROOT
def lines(pdf,page,box=None):
    d=fitz.open(R+f'refs/{pdf}.pdf'); pg=d[page-1]; out=[]
    for g in pg.get_drawings():
        for it in g['items']:
            if it[0]=='l': out.append(('l',tuple(round(v,4) if v else 0 for v in (g['color'] or (9,9,9))),g['width'],it[1].x,it[1].y,it[2].x,it[2].y))
        if g['type'] in('f','fs') : 
            r=g['rect']; out.append(('f',tuple(round(v,4) for v in (g['fill'] or (9,9,9))),g['width'],r.x0,r.y0,r.x1,r.y1))
    return pg,out
if __name__=='__main__':
    for pdf,p in [('2504.12267',8),('2607.00950',17),('2512.15844',11)]:
        pg,o=lines(pdf,p)
        print('##',pdf,p); c=collections.Counter((a[0],a[1],round(a[2] or 0,2)) for a in o)
        for k,v in c.most_common(16): 
            e=[a for a in o if (a[0],a[1],round(a[2] or 0,2))==k][:2]; print(k,v,[tuple(round(x,2) for x in a[3:]) for a in e])
        w=[(round(x[0],2),round(x[1],2),round(x[2],2),round(x[3],2),x[4]) for x in pg.get_text('words') if x[1]<540 and x[0]<640 and x[4].replace('.','').isdigit()]
        print(w[:40])
