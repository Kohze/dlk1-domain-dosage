"""Exploratory analysis of the source workbook for Weinberg-Shukron et al., Nature Communications (2026), DOI 10.1038/s41467-026-77129-4.
Run python macro.py <source workbook>. The workbook remains unchanged.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib
root=Path(__file__).resolve().parent
src=Path(sys.argv[1]) if len(sys.argv)>1 else root/'41467_2026_77129_MOESM4_ESM.xlsx'
assert hashlib.sha256(src.read_bytes()).hexdigest()=='167ffed984293c0a1c278e9bf7f8c97c908b365434a7032a5c9e9447e85ee7fd'
rng=np.random.default_rng(20261212);N=50000
rows=[];data=[];res={}
for sheet,stage,n,ip in [('6G,H','E15.5 brain',18,14),('5E,F','9-week brain',23,15),('S8E,F','E15.5 liver',19,14),('6I,J','E15.5 brain paternal deletion',11,15),('S8G,H','E15.5 liver paternal deletion',11,14)]:
 t=pd.read_excel(src,sheet_name=sheet,header=None)
 assert list(t.iloc[2,3:7])==['Dlk1','Gtl2','Rian','Mirg'] and t.iloc[1,ip]=='Dlk1' and t.iloc[2,ip]=='pat' and t.iloc[2,ip+1]=='mat'
 z=t.iloc[3:n+3,[1,2,3,4,5,6,ip,ip+1]].copy()
 z.columns=['animal','group','Dlk1','Gtl2','Rian','Mirg','pat','mat']
 z['sheet']=sheet;z['stage']=stage;z['source_row']=z.index+1;z['mut']=~z.group.str.startswith('WT')
 cols=['Dlk1','Gtl2','Rian','Mirg','pat','mat'];z[cols]=z[cols].astype(float)
 assert (z[cols]>0).all().all() and np.allclose(z.pat+z.mat,100,atol=.02)
 z['paternal_signal']=z.Dlk1*z.pat/100;z['maternal_signal']=z.Dlk1*z.mat/100
 z['ncRNA_index']=np.exp(np.log(z[['Gtl2','Rian','Mirg']]).mean(axis=1))
 z['relative_Dlk1']=z.Dlk1/z.ncRNA_index
 for k in cols[1:4]:z['ratio_to_'+k]=z.Dlk1/z[k]
 data.append(z)
 wt,mut=[u1 for _,u1 in z.groupby('mut')]
 iw=rng.integers(len(wt),size=(N,len(wt)));im=rng.integers(len(mut),size=(N,len(mut)))
 for meas in ['Dlk1','Gtl2','Rian','Mirg','ncRNA_index','relative_Dlk1','ratio_to_Gtl2','ratio_to_Rian','ratio_to_Mirg','paternal_signal','maternal_signal','mat','total_signal']:
  geo=meas not in ['mat','paternal_signal','maternal_signal','total_signal']
  col='Dlk1' if meas=='total_signal' else meas
  w,m=[u[col].to_numpy()for u in [wt,mut]]
  if geo:w,m=np.log(w),np.log(m)
  def effect(x,y):
   if geo:return np.exp(y-x)
   if col=='mat':return y-x
   return y/x
  est=effect(w.mean(),m.mean());dist=effect(w[iw].mean(1),m[im].mean(1))
  lo,hi=np.quantile(dist,[.025,.975])
  loo=[effect(np.delete(w,i).mean(),m.mean())for i in range(len(w))]+[effect(w.mean(),np.delete(m,i).mean())for i in range(len(m))]
  res[stage,meas]=est,dist
  rows.append([stage,sheet,len(w),len(m),meas,'geometric_fold' if geo else 'percentage_points' if col=='mat' else 'arithmetic_fold',est,lo,hi,min(loo),max(loo)])
t=pd.DataFrame(rows,columns='comparison sheet nWT nMut measure scale estimate low95 high95 leave_min leave_max'.split())
pd.concat(data).to_csv(root/'animal_values.tsv',index=False,sep='\t')
t.to_csv(root/'effects.tsv',index=False,sep='\t')
p=[]
for meas in t.measure.unique():
 a,c=res['E15.5 brain',meas];b,d=res['9-week brain',meas]
 pt,dist=(a/b,c/d) if meas!='mat' else (a-b,c-d)
 p.append([meas,pt,*np.quantile(dist,[.025,.975])])
y=pd.DataFrame(p,columns=['measure','embryonic_over_adult_or_pp_difference','low95','high95'])
y.to_csv(root/'cross_stage.tsv',index=False,sep='\t')
print(t[t.measure.isin(['relative_Dlk1','mat','paternal_signal','maternal_signal','Dlk1','ncRNA_index'])].iloc[:18,[0,4,6,7,8,9,10]].round(3).to_string(index=False))
print(y.round(3).to_string(index=False))


# Rescue cross and sensitivities. These are separate comparisons, not pooled across panels.
e=pd.read_excel(src,sheet_name='8H',header=None)
assert list(e.iloc[2,[3,5,6,7]])==['Dlk1','Gtl2','Rian','Mirg']
e=e.iloc[3:25,[1,2,3,5,6,7]].copy()
e.columns=['animal','group','Dlk1','Gtl2','Rian','Mirg']
e['source_row']=e.index+1
e['relative_Dlk1']=e.Dlk1.astype(float)/np.exp(np.log(e[['Gtl2','Rian','Mirg']].astype(float)).mean(axis=1))
e.to_csv(root/'rescue_animals.tsv',index=False,sep='\t')
out=[]
for k,g1 in e.groupby('group',sort=False):
 if k=='WT':continue
 w=np.log(e.loc[e.group.eq('WT'),'relative_Dlk1'].values)
 m=np.log(g1.relative_Dlk1.values)
 b=np.exp(rng.choice(m,(N,len(m))).mean(1)-rng.choice(w,(N,len(w))).mean(1))
 out.append([k,len(w),len(m),np.exp(m.mean()-w.mean()),*np.quantile(b,[.025,.975])])
tr=pd.DataFrame(out,columns='group nWT nMut estimate low95 high95'.split());tr.to_csv(root/'rescue.tsv',index=False,sep='\t')
print('Rescue contrasts:',len(tr))
sensitivity=[]
for x in data:
 w,m=[z for _,z in x.groupby('mut')]
 def index(frame):
  v=frame[['Dlk1','Gtl2','Rian','Mirg']].mean()
  return v.Dlk1/(v.Gtl2*v.Rian*v.Mirg)**(1/3)
 sensitivity.append([x.stage.iloc[0],index(m)/index(w),m.relative_Dlk1.median()/w.relative_Dlk1.median(),m.relative_Dlk1.mean()/w.relative_Dlk1.mean()])
st=pd.DataFrame(sensitivity,columns=['stage','arithmetic_group_means_then_index','ratio_of_medians','mean_of_ratios_fold'])
st.to_csv(root/'sensitivity.tsv',index=False,sep='\t');print(st.iloc[:2].to_string(index=False))

