"""Independent arithmetic checks. Read the source workbooks by cell using openpyxl."""
from pathlib import Path
import math,csv,statistics
from openpyxl import load_workbook
d=Path(__file__).resolve().parent
def table(n):
 with (d/(n+'.tsv')).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter='\t'))
def compare(a,b):
 if not math.isclose(a,float(b),abs_tol=1e-10,rel_tol=1e-10):raise AssertionError((a,b))
mean=statistics.mean
def gm(a):
 v=list(a);return math.prod(v)**(1/len(v))
def fold(w,m,fn):return fn(m)/fn(w)
def trans(g):return list(zip(*g))
book=load_workbook(next(d.glob('41467_2026*')),read_only=True,data_only=True)
records=table('eight_panels')
assert len(records)==135
pairs={}
for panel,sheet,start,nw,nm,pat in [('EB','6G,H',4,7,11,15),('AB','5E,F',4,8,15,16),('EL','S8E,F',4,9,10,15),('AL','S7C,D',4,10,15,0),('EBp','6I,J',4,3,8,16),('ABp','S7B',4,7,7,0),('ELp','S8G,H',4,3,8,15),('ALp','S7C,D',22,7,7,0)]:
 rows=list(book[sheet].values)[3:3+nw+nm]
 raw=[r[start-1:start+3]for r in rows]
 assert all('WT' in r[start-2]for r in rows[:nw]) and all('WT' not in r[start-2] for r in rows[nw:])
 for r,s in zip(raw,[q for q in records if q['panel']==panel],strict=True):
  for a,b in zip(r,['Dlk1','Gtl2','Rian','Mirg']):compare(a,s[b])
  compare(r[0]/gm(r[1:]),s['R'])
 coef=[fold(v[:nw],v[nw:],gm)for v in trans(raw)]
 ratio=coef[0]/gm(coef[1:])
 fit=next(q for q in table('panel_estimates') if q['panel']==panel and q['gene']=='R')
 compare(ratio,fit['fold'])
 if panel in ('EB','AB'):
  expected=[2.749,2.715][panel=='AB']
  compare(round(ratio,3),expected)
  pairs[panel]=math.log2(coef[0]*gm(coef[1:]))
 if pat:
  p=[r[pat]/100 for r in rows];t=[r[0]for r in raw]
  left=[a*b for a,b in zip(p,t)];right=[a*r[pat-1]/100 for a,r in zip(t,rows)]
  for kind,vec in [('direct',trans(raw)),('split',[left,right]+trans(raw)[1:])]:
   folds=[fold(a[:nw],a[nw:],mean)for a in vec]
   label={'EB':'E15.5 brain','AB':'9-week brain','EL':'E15.5 liver','EBp':'E15.5 brain paternal deletion','ELp':'E15.5 liver paternal deletion'}[panel]
   q=next(r for r in table('mixture')if r['stage']==label and r['variant']==kind)
   compare(max(folds)/min(folds),q['spread']);compare(folds[0]/gm(folds[-3:]),q['fixed'])
   if kind=='split':
    for tag,v in zip(['maternal_signal','paternal_signal'],folds[:2]):
     fit=next(q for q in table('effects') if q['comparison']==label and q['measure']==tag);compare(v,fit['estimate'])
compare(pairs['EB']-pairs['AB'],table('contributions')[-1]['difference'])
for r in table('witness'):
 l,h,c,v=map(float,[r['low_profile'],r['high_profile'],r['scale'],r['weight_high']])
 compare((l+h)/2,r['WT']);compare(c*(l*(1-v)+h*v),r['mutant'])
print('Checked all 135 rows, panel effects, parental signals and mixture constructions.')
z=list(book['8H'].values)[3:25]
def rescue(start,stop):return gm(row[3]/gm(row[5:8])for row in z[start:stop])
for a,b,r in zip([5,9,16],[9,16,22],table('rescue'),strict=True):compare(rescue(a,b)/rescue(0,5),r['estimate'])
book.close()
book=load_workbook(next(d.glob('41467_2022*')),read_only=True,data_only=True)
for nm,age,ng,cols in [('Fig.4e','E8.5',4,3),('Extended Data Fig.5f','E18.5',3,8)]:
 z=list(book[nm].values)
 def get(j):
  v=[gm(x for x in z[1+i*ng+j][3:3+cols] if x is not None)for i in range(4)]
  return v[0]/gm(v[1:])
 for j,r in enumerate([q for q in table('earlier_estimates')if q['age']==age],1):compare(get(j)/get(0),r['R'])
book.close()
print('Checked the 2026 rescue cross and both earlier rescue panels.')

