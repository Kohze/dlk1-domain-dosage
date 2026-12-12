"""Read actual exported PDF marker coordinates and compare them to the source tables."""
from pathlib import Path
import numpy as np,pandas as pd,pymupdf as pdf
from scipy.optimize import linear_sum_assignment
d=Path(__file__).parent
def read(n):return pd.read_table(d/(n+'.tsv'))
def pos(k,size,n):
 with pdf.open(d.parent/'figures'/(k+'.pdf')) as file:
  p=file[0]
  assert not p.get_images() and not p.get_links()
  boxes=[i['rect'] for i in p.get_drawings() if i['fill'] and abs(i['rect'].width-np.sqrt(size))<.002 and abs(i['rect'].height-np.sqrt(size))<.002]
 assert len(boxes)==n,(k,len(boxes),n)
 return np.array([[(b.x0+b.x1)/2,(b.y0+b.y1)/2]for b in boxes])
def test(actual,model):
 a,b=map(np.asarray,(actual,model))
 assert a.shape==b.shape,(a.shape,b.shape)
 diffs=np.abs(a[:,None]-b[None,:]).reshape(len(a),len(b),-1).max(axis=-1)
 sel=linear_sum_assignment(diffs)
 assert diffs[sel].max()<.002,diffs[sel].max()
def scale(v,lo,hi):return np.log(v/lo)/np.log(hi/lo)
def gm(x):return np.prod(x)**(1/len(x))
x=read('eight_panels')
test(x.R,x.Dlk1/np.cbrt(x.Gtl2*x.Rian*x.Mirg))
pts=pos('balance',23,41)
for j,(pn,mut) in enumerate([('EB',False),('EB',True),('AB',False),('AB',True)]):
 h=x[x.panel==pn];v=h[h.mut==mut].R/gm(h[~h.mut].R)
 y=pts[abs((pts[:,0]-40)*4.02/173-.48-j)<.48,1]
 test(y,350-92*scale(v,.32,11))
pts=pos('controls',14,41)
z=read('animal_values')
for j,(age,x1,x2,y1,y2) in enumerate([('E15.5 brain',4.5,45,.14,5.8),('9-week brain',4.5,22,.45,2.1)]):
 h=z[z.stage==age]
 test(pts[(pts[:,0]>228)==bool(j)],np.column_stack((42+211*j+178*scale(h.mat,x1,x2),347-91*scale(h.Dlk1,y1,y2))))
pts=pos('rescue',23,22)
r=read('rescue_animals');q=r.Dlk1/np.cbrt(r.Gtl2*r.Rian*r.Mirg);q=q/gm(q[r.group=='WT'])
for j,group in enumerate(r.group.unique()):
 test(pts[abs((pts[:,0]-41)*4.02/161-.48-j)<.48,1],154-118*scale(q[r.group==group],.005,4.2))
pts=pos('animals',18,135)
for j,pn in enumerate(['EB','AB','EL','AL','EBp','ABp','ELp','ALp']):
 h=x[x.panel==pn]
 for mut in [False,True]:
  v=h[h.mut==mut].R/gm(h[~h.mut].R)
  test(pts[abs((pts[:,1]-43)*8/394-.5-j-(.238 if mut else -.238))<.23,0],110+325*scale(v,.043,45))
pts=pos('growth',28,30)
v=read('growth_source')[:15]
for j,col in enumerate([v.Dlk1/v.Gtl2,v.Dlk1/np.cbrt(v.Gtl2*v.Rian*v.Mirg)]):
 test(pts[(pts[:,0]>220)==bool(j)],np.column_stack((41+218*j+171*(v.weight-675)/345,164-111*col/.7)))
print('All 269 individual point positions matched the tables within 0.002 pt, allowing for categorical displacement.')
# Cross-check all seven PDFs at the vector level.
for k in ('controls','rescue','balance','parental','growth','animals','mixture'):
 with pdf.open(d.parent/'figures'/(k+'.pdf')) as file:
  a=file[0]
  assert not a.get_links() and not a.get_images()
  for v in a.get_text('words'):
   assert a.rect.contains(pdf.Rect(v[:4])),(k,v)
  assert all(file.extract_font(v[0])[3] for v in a.get_fonts())
print('All figure fonts embedded. Seven vector PDFs with text inside page boundaries.')


# Point estimates and uncertainty limits in the actual PDFs.
def bounds(k,x0,x1,y0,y1):
 with pdf.open(d.parent/'figures'/(k+'.pdf')) as file:
  items=file[0].get_drawings()
  return np.array(sorted((v['rect'].x0,v['rect'].x1) for v in items if abs((v.get('width') or 0)-1.45)<.01 and y0<v['rect'].y0<y1 and x0<v['rect'].x0<v['rect'].x1<x1))
def forestplot(k,pt,x0,width,y0,y1,lo,hi,values,linear=False):
 change=lambda v:x0+width*((v-lo)/(hi-lo) if linear else scale(v,lo,hi))
 data=np.array(values)
 pts=pt[(pt[:,1]>y0)&(pt[:,1]<y1)]
 test(pts[:,0],change(data[:,0]))
 test(bounds(k,x0,x0+width,y0,y1),change(data[:,1:]))
a=read('panel_estimates')
cols=['fold','lo','hi']
forestplot('balance',pos('balance',31,12),79,235,43,173,.18,5,a[a.panel.isin(['EB','AB']) & a.gene.isin(['Dlk1','Gtl2','Rian','Mirg','NC','R'])][cols])
p=pos('controls',31,14)
forestplot('controls',p,187,151,41,175,.21,5,a[a.gene=='R'][cols])
h=read('effects');other=['estimate','low95','high95']
forestplot('controls',p,91,222,409,455,.55,14,h[h.comparison.isin(['E15.5 brain','9-week brain']) & h.measure.isin(['total_signal','maternal_signal','paternal_signal'])][other])
h=read('parent_comparison');p=np.vstack([pos('parental',31,7),pos('parental',62,2)])
forestplot('parental',p,87,223,141,207,.8,14,h[h.metric.isin(['maternal','paternal']) & h.panel.isin(['EB','AB'])][cols])
forestplot('parental',p,147,189,278,350,-1.5,2.7,100*(h[h.metric=='denom_adjustment'][cols]-1),True)
p=pos('rescue',31,6)
forestplot('rescue',p,126,190,322,351,.007,2.5,read('rescue').iloc[[0,2]][other])
h=read('earlier_estimates')
test(p[p[:,1]<322,0],126+190*scale(h[h.group.isin(['CGI-P','Double'])].R,.007,2.5))
h=read('mixture')
test(pos('mixture',29,10)[:,0],76+140*scale(h.spread,.86,10))
print('Matched the PDF positions of 37 estimates with both interval endpoints, four historical ratios and ten spread estimates.')
