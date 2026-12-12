"""Complementary analyses. Run after macro.py in the same folder."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib
from scipy.stats import t as student
from itertools import product
d=Path(__file__).resolve().parent
src=next(d.glob('41467_2026*.xlsx'));old=next(d.glob('41467_2022*.xlsx'))
assert hashlib.sha256(old.read_bytes()).hexdigest()=='9f0b54223656893dd92277b35dcc20e2e04b7c64cdf1b28afaea2ecd4315ebfc'
rng=np.random.default_rng(5502026)
def save(t,name):t.to_csv(d/(name+'.tsv'),sep='\t',index=False)
rows=[];eff=[];cmp=[];draws={};obs={}
genes=['Dlk1','Gtl2','Rian','Mirg']
def ci(x):return np.quantile(x,[.025,.975])
for name,s,n,shift,na in [('EB','6G,H',18,0,False),('AB','5E,F',23,0,False),('EL','S8E,F',19,0,True),('AL','S7C,D',25,0,False),('EBp','6I,J',11,0,False),('ABp','S7B',14,0,False),('ELp','S8G,H',11,0,True),('ALp','S7C,D',14,18,False)]:
 x=pd.read_excel(src,sheet_name=s,header=None)
 assert [str(q).split()[0]for q in x.iloc[2,shift+3:shift+7]]==genes
 cols=genes+([] if na else ['Dio3'])
 z=x.iloc[3:3+n,shift+1:shift+3+len(cols)].copy();z.columns=['id','genotype']+cols
 if not na:assert x.iloc[2,shift+7]=='Dio3'
 z['row']=z.index+1;z['sheet']=s;z['panel']=name;z['mut']=~z.genotype.str.startswith('WT')
 assert z.loc[z.mut,'genotype'].str.contains('P' if name.endswith('p') else 'M').all()
 assert not z.duplicated(['genotype','id']).any()
 z[cols]=z[cols].astype(float);assert (z[cols]>0).all().all()
 z['NC']=np.exp(np.log(z[genes[1:]]).mean(axis=1));z['R']=z.Dlk1/z.NC
 z['common']=np.exp(np.log(z[genes]).mean(axis=1))
 if not na:z['Dlk1_Dio3']=z.Dlk1/z.Dio3;z['NC_Dio3']=z.NC/z.Dio3
 rows.append(z)
 wt,mut=[p for k,p in z.groupby('mut')]
 iw=rng.integers(len(wt),size=(50000,len(wt)));im=rng.integers(len(mut),size=(50000,len(mut)))
 for g in cols+['NC','R','common']+([] if na else ['Dlk1_Dio3','NC_Dio3']):
  a,b=[np.log2(h[g].to_numpy()) for h in (wt,mut)]
  fc=b.mean()-a.mean()
  bd=b[im].mean(1)-a[iw].mean(1)
  draws[name,g]=bd;obs[name,g]=fc
  # Welch interval on the log scale as a second check retaining unequal variances.
  v0=a.var(ddof=1)/len(a);v1=b.var(ddof=1)/len(b)
  df=(v0+v1)**2/(v0**2/(len(a)-1)+v1**2/(len(b)-1));hw=student.ppf(.975,df)*np.sqrt(v0+v1)
  eff.append([name,g,len(a),len(b),2**fc,*ci(2**bd),2**(fc-hw),2**(fc+hw),np.mean(b[:,None]>a)])
 for g in ['R','Dlk1','NC']:
  if not na and g=='R':assert abs(obs[name,'R']-obs[name,'Dlk1_Dio3']+obs[name,'NC_Dio3'])<1e-10
save(pd.concat(rows),'eight_panels')
summary=pd.DataFrame(eff,columns='panel gene nwt nmut fold lo hi welch_lo welch_hi superiority'.split());save(summary,'panel_estimates')
for a,b in [('EB','AB'),('EL','AL'),('EB','EBp'),('AB','ABp')]:
 for g in ['Dlk1','NC','common','R','Gtl2','Rian','Mirg','Dio3','Dlk1_Dio3','NC_Dio3']:
  if (a,g)in obs and (b,g)in obs:
   cmp.append([a,b,g,2**(obs[a,g]-obs[b,g]),*ci(2**(draws[a,g]-draws[b,g]))])
save(pd.DataFrame(cmp,columns=['first','second','gene','ratio','lo','hi']),'contrasts')
# Vary assumed missing adult controls across the observed range; analytic threshold for nullification
z=rows[1];wt=z.loc[~z.mut,'R'].values;mu=z.loc[z.mut,'R'].values
th=np.exp((10*np.log(mu).mean()-np.log(wt).sum())/2)
sensitivity=[(a,np.exp(np.log(mu).mean()-(np.log(wt).sum()+2*np.log(a))/10),a/wt.max()) for a in [wt.min(),wt.max(),z.R.max(),th]]
save(pd.DataFrame(sensitivity,columns=['two_control_geomean','new_fold','relative_to_highest_control']),'denominator')
# Paternal estimates under worst and best rearrangement of total and allelic values in a group
orig=pd.read_table(d/'animal_values.tsv')
bounds=[]
for label,h in orig.groupby('stage'):
 for k in ['pat','mat']:
  def extreme(y,asc):
   return np.mean(np.sort(y.Dlk1)*np.sort(y[k])[::1 if asc else -1])/100
  w,m=[z for _,z in h.groupby('mut')]
  bounds.append([label,k,extreme(m,False)/extreme(w,True),extreme(m,True)/extreme(w,False)])
save(pd.DataFrame(bounds,columns=['panel','allele','lower','upper']),'matching_bounds')
# Independent genetic context from 2022. Estimate gene-level effects from marginal values.
out=[];source=[]
for sheet,age,ng in [('Fig.4e','E8.5',4),('Extended Data Fig.5f','E18.5',3)]:
 tab=pd.read_excel(old,sheet_name=sheet,header=None)
 group=['WT','IGDMR-M','CGI-P','Double'] if ng==4 else ['WT','CGI-P','Double']
 values={}
 for i,g in enumerate(genes):
  assert tab.iloc[1+i*ng,1]==g
  for j,grp in enumerate(group):
   ix=1+i*ng+j
   vec=np.array(tab.iloc[ix,3:6 if ng==4 else 11].dropna(),float)
   assert len(vec)==(3 if ng==4 else [6,3,8][j]) and min(vec)>0
   source.extend([[sheet,age,grp,g,ix+1,c+4,v]for c,v in enumerate(vec)])
   values[g,grp]=np.log2(vec).mean()
 for grp in group[1:]:
  v=np.array([values[k,grp]-values[k,'WT']for k in genes])
  out.append([age,grp,*2**v,2**v[1:].mean(),2**(v[0]-v[1:].mean())])
save(pd.DataFrame(source,columns='sheet age group gene row column expression'.split()),'earlier_values')
ref=pd.DataFrame(out,columns=['age','group',*genes,'NC','R']);save(ref,'earlier_estimates')
print(summary.query("gene=='R'").round(3).to_string(index=False))
print(pd.DataFrame(cmp).iloc[:10].round(3).to_string(index=False))
print(ref.round(3).to_string(index=False))
print(sensitivity)

