"""Difference of contributions to log2(Dlk1/noncoding) between brain cohorts."""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import t
d=Path(__file__).resolve().parent
z=pd.read_table(d/'eight_panels.tsv')
rng=np.random.default_rng(5502026)
rows=[];ef={}
for pn in ['EB','AB']:
 x=z[z.panel==pn]
 a,b=[np.log2(h.Dlk1*h.NC).values for _,h in x.groupby('mut')]
 q1=rng.choice(a,(50000,len(a))).mean(1);q2=rng.choice(b,(50000,len(b))).mean(1)
 ef[pn]=[b.mean()-a.mean(),q2-q1,[a,b]]
v,w=ef.values()
ef['EB minus AB']=[v[0]-w[0],v[1]-w[1],v[2]+w[2]]
for pn,(v,bs,groups)in ef.items():
 var=[np.var(g,ddof=1)/len(g)for g in groups]
 df=sum(var)**2/sum(h**2/(len(g)-1)for h,g in zip(var,groups))
 rows.append([pn,v,*np.quantile(bs,[.025,.975]),df,*t.interval(.95,df,loc=v,scale=np.sqrt(sum(var)))])
pd.DataFrame(rows,columns='comparison difference boot_lo boot_hi df welch_lo welch_hi'.split()).to_csv(d/'contributions.tsv',index=False,sep='\t')

