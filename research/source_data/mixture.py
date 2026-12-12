"""Arithmetic fold ranges under fixed component profiles. No fitted cell identities."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import ttest_ind
d=Path(__file__).resolve().parent
t=pd.read_table(d/'animal_values.tsv')
rng=np.random.default_rng(55019);N=50000
def save(rows,cols,name):
 a=pd.DataFrame(rows,columns=cols.split());a.to_csv(d/(name+'.tsv'),sep='\t',index=False);return a
out=[];curves=[];model=[];stress=[];test=[]
for label,h in t.groupby('stage'):
 w,m=[z for _,z in h.groupby('mut')]
 if label=='9-week brain':
  for k in ['Dlk1','Gtl2','Rian','Mirg','mat']:
   v=ttest_ind(w[k],m[k],equal_var=True);test.append([k,len(w),len(m),v.statistic,v.pvalue])
 iw=rng.integers(len(w),size=(N,len(w)));im=rng.integers(len(m),size=(N,len(m)))
 for variant,cols in [('direct',['Dlk1','Gtl2','Rian','Mirg']),('split',['maternal_signal','paternal_signal','Gtl2','Rian','Mirg'])]:
  a,b=w[cols].values,m[cols].values
  wa,mb=a.mean(0),b.mean(0);fc=mb/wa
  lo,hi=min(fc),max(fc);span=hi/lo
  f=b[im].mean(1)/a[iw].mean(1)
  ref=fc[0]/np.prod(fc[-3:])**(1/3)
  boot=f[:,0]/np.prod(f[:,-3:],axis=1)**(1/3)
  loo=[]
  for x,y in [(np.delete(a,i,axis=0),b)for i in range(len(a))]+[(a,np.delete(b,i,axis=0))for i in range(len(b))]:
   r=y.mean(0)/x.mean(0);loo.append((max(r)/min(r),r[0]/np.prod(r[-3:])**(1/3)))
  out.append([label,variant,cols[fc.argmax()],cols[fc.argmin()],hi,lo,span,ref,*np.quantile(boot,[.025,.975]),*np.min(loo,axis=0),*np.max(loo,axis=0)])
  # Equal wild-type weights, follow-up weights proportional to the extrema. Overall multiplier (hi+lo)/2.
  for k,g in enumerate(cols):
   prop=(fc[k]-lo)/(hi-lo)
   low=2*wa[k]*(1-prop);high=2*wa[k]*prop
   fit=(lo*low+hi*high)/2
   assert abs(fit-mb[k])<1e-10 and min(low,high)>=0
   model.append([label,variant,g,wa[k],mb[k],fc[k],low,high,hi/(hi+lo),(hi+lo)/2,fit])
  for f0 in np.linspace(.001,.999,300):
   curves.append([label,variant,f0,span*f0/(1-f0+span*f0)])
 if label not in ['E15.5 brain','9-week brain']:continue
 for z in [0.5,1.,2.]:
  for beta in [.0,.02,.04]:
   def mc(x,odds):
    p=x.mat.to_numpy()/100
    # Uniform absolute floor subtracted then clipped, followed by global odds recalibration
    p=np.maximum(0,p-beta)
    p=odds*p/(1-p+odds*p)
    return (x.Dlk1.to_numpy()*p).mean()
   if mc(w,z)<=0:continue
   other=m[['Gtl2','Rian','Mirg']].mean()/w[['Gtl2','Rian','Mirg']].mean()
   stress.append([label,'shared',z,beta,mc(m,z)/mc(w,z)/np.prod(other)**(1/3)])
 beta=0
 for z in [.25,.5,1.,2.]:
  stress.append([label,'mutant_only',z,0,mc(m,z)/mc(w,1.)/np.prod(other)**(1/3)])
 # Worst possible pairing of the two measured quantities within groups
 def pair(x,j):return (np.sort(x.Dlk1)*np.sort(x.mat)[::j]/100).mean()
 stress.append([label,'adverse_pairing',1,0,pair(m,-1)/pair(w,1)/np.prod(other)**(1/3)])
for label in ['9-week brain','E15.5 brain']:
 assert np.isclose(*[item[4] for item in stress if item[0]==label and item[1] in ('shared','mutant_only') and item[2]==1 and item[3]==0])
s=save(out,'stage variant highest lowest max_fold min_fold spread fixed lo hi min_spread min_fixed max_spread max_fixed','mixture')
save(curves,'stage variant initial final','curves')
save(model,'stage variant feature WT mutant fold low_profile high_profile weight_high scale reconstruction','witness')
save(stress,'stage perturbation odds_multiplier subtract_fraction fixed','stress')
save(test,'feature nwt nmut statistic p','adult_audit')
print(s.round(3).to_string(index=False))

