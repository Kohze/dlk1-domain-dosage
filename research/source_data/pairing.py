"""Finite-sample envelope over permutations of allele rows relative to expression rows."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
d=Path(__file__).parent
rows=pd.read_table(d/'parent_rows.tsv')
out=[]
for panel,x in rows.groupby('panel'):
 for g in ['maternal','paternal']:
  variances=[];effects=[];sizes=[]
  for mutant,z in x.groupby('mutant'):
   # Two additive blocks on log scale, holding within-block measurements together.
   a=np.log2(z.Q.to_numpy())
   p=z.mat_Dlk1 if g=='maternal' else 1-z.mat_Dlk1
   b=np.log2(p.to_numpy())-np.log2(z[['mat_Gtl2','mat_Rian','mat_Mirg']].to_numpy()).mean(axis=1)
   assert np.allclose(a+b,np.log2(z[g]))
   effects.append(a.mean()+b.mean());sizes.append(len(a))
   variances.append([np.var(v,ddof=1)/len(a)for v in [np.sort(a)+np.sort(b)[::-1],a+b,np.sort(a)+np.sort(b)]])
  lo,obs,hi=np.sqrt(np.sum(variances,axis=0))
  assert lo<=obs+1e-10 and obs<=hi+1e-10
  delta=effects[1]-effects[0];df=min(sizes)-1
  margin=t.ppf(.975,df)*hi
  out.append([panel,g,2**delta,lo,obs,hi,df,2**(delta-margin),2**(delta+margin)])
f=pd.DataFrame(out,columns='panel metric fold se_min se_observed se_max df outer_lo outer_hi'.split())
f.to_csv(d/'pairing.tsv',sep='\t',index=False)
print(f.round(4).to_string(index=False))

