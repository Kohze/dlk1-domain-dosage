"""Independent check of both additions using cell positions, arithmetic and all 455 subsets."""
import csv,math,hashlib,statistics as st
from itertools import combinations
from pathlib import Path
from openpyxl import load_workbook
d=Path(__file__).parent
def read(n):
 with (d/(n+'.tsv')).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter='\t'))
def check(x,y):
 assert math.isclose(x,float(y),abs_tol=1e-10,rel_tol=1e-10),(x,y)
for fn,h in [('fetal_clone_reference.fa','3757c4b953ccbd0133208921f42bd6aaa3850da64b46333162abea745d58e2a0'),('fetal_postnatal_cast_variants.tsv','d5d206c8c3b1faa285519b65149fd5c380b67f2a5c11c52e58398396a0a53ba4')]:
 assert hashlib.sha256((d/fn).read_bytes()).hexdigest()==h
book=load_workbook(next(d.glob('41467_2026*')),read_only=True,data_only=True)
records=read('parent_rows')
assert len(records)==82
for panel,sheet,n,w,j in [('AB','5E,F',23,8,15),('EB','6G,H',18,7,14),('EL','S8E,F',19,9,14),('EBp','6I,J',11,3,15),('ELp','S8G,H',11,3,14)]:
 raw=list(book[sheet].values)[3:3+n]
 data=[v for v in records if v['panel']==panel]
 assert len(data)==n
 for k in ['maternal','paternal']:
  vals=[];blocks=[]
  for r,q in zip(raw,data,strict=True):
   a=r[3:7];b=[1-r[j+2*i]/100 for i in range(4)]
   if k=='paternal':b[0]=1-b[0]
   ratios=[x[0]/st.geometric_mean(x[1:]) for x in [a,b]]
   vals.append(math.prod(ratios));check(vals[-1],q[k])
   blocks.append(tuple(map(math.log2,ratios)))
  fold=st.geometric_mean(vals[w:])/st.geometric_mean(vals[:w])
  for name in ['parent_comparison','pairing']:
   row=next(x for x in read(name) if x['panel']==panel and x['metric']==k)
   check(fold,row['fold'])
  # independent variance calculation via covariance
  for reverse,label in [(False,'se_max'),(True,'se_min')]:
   v=0
   for group in [blocks[:w],blocks[w:]]:
    a,b=zip(*group)
    v+=(st.variance(a)+st.variance(b)+2*st.covariance(sorted(a),sorted(b,reverse=reverse)))/len(a)
   check(math.sqrt(v),row[label])
book.close()
book=load_workbook(next(d.glob('41467_2022*')),data_only=True,read_only=True)
z=list(book['Fig.2c,d,e,f'].values)[16:31];book.close()
weight=[x[2]for x in z]
def ranks(x):
 a=sorted(x)
 assert len(set(a))==len(x)
 return [a.index(i)+1 for i in x]
def rho(x,y):
 n=len(x);return 1-6*sum((i-j)**2 for i,j in zip(ranks(x),ranks(y)))/(n**3-n)
triples=read('triples')
assert {tuple(map(int,t['excluded_rows'].split(','))) for t in triples}==set(combinations(range(17,32),3))
assert len(triples)==455
for name,v in [('pair',[a[4]/a[3]for a in z]),('Dlk1',[a[4]for a in z]),('composite',[a[4]/st.geometric_mean([a[3],a[5],a[6]])for a in z])]:
 for i,row in enumerate(read('growth_source')[:15]):
  check(v[i],row[name]);check(weight[i],row['weight'])
 for t in triples:
  keep=[i for i in range(15)if i+17 not in list(map(int,t['excluded_rows'].split(',')))]
  check(rho([v[i] for i in keep],[weight[i] for i in keep]),t[name])
 assert min(triples,key=lambda t:float(t[name]))['excluded_rows']=='29,30,31'
 for row in read('growth'):
  if row['metric']!=name:continue
  n=int(row['n']);check(rho(v[:n],weight[:n]),row['rho'])
  check(st.correlation(v[:n],weight[:n]),row['pearson'])
print('Matched the parental effects, all pairing SE extrema and all growth omissions.')

