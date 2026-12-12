"""Independent literature benchmark and maternal-transcript sensitivity. Public source files only."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr,rankdata,pearsonr
from itertools import combinations
d=Path(__file__).resolve().parent
def save(z,k):z.to_csv(d/(k+'.tsv'),sep='\t',index=False)
# Published IG-CGI deletion and fetal weight comparison
x=pd.read_excel(next(d.glob('41467_2022*.xlsx')),sheet_name='Fig.2c,d,e,f',header=None)
z=x.iloc[16:33,[1,2,3,4,5,6,8]].copy()
z.columns=['group','weight','Gtl2','Dlk1','Rian','Mirg','pair']
for k in z.columns[1:]:z[k]=z[k].astype(float)
z['row']=z.index+1;z['composite']=z.Dlk1/np.cbrt(z.Gtl2*z.Rian*z.Mirg)
assert np.allclose(z.pair,z.Dlk1/z.Gtl2)
assert (z.group[:15]=='ΔP').all() and (z.group[15:]=='ΔBi').all()
for k in ['weight','pair']:z['rank_'+k]=rankdata(-z[k])
assert np.isclose(pearsonr(z.rank_weight[:15],z.rank_pair[:15])[0],x.iloc[6,18])
assert np.isclose(pearsonr(z.weight[:15],z.pair[:15])[0],x.iloc[7,18])
save(z,'growth_source')
h=z.iloc[:15]
out=[]
for k in ['Dlk1','pair','composite']:
 for mode,b in [('all',h),('up_to_900mg',h[h.weight<=900])]:
  out.append([k,mode,len(b),spearmanr(b[k],b.weight)[0],pearsonr(b[k],b.weight)[0],spearmanr(b[k],b.pair)[0]])
s=pd.DataFrame(out,columns='metric comparison n rho pearson rho_pair'.split());save(s,'growth');print(s.round(4))
g=[]
for ids in combinations(range(len(h)),3):
 sel=h.drop(h.index[list(ids)])
 g.append([','.join(map(str,h.row.iloc[list(ids)])),*[spearmanr(sel[k],sel.weight)[0]for k in ['Dlk1','pair','composite']]])
f=pd.DataFrame(g,columns=['excluded_rows','Dlk1','pair','composite']);save(f,'triples')
print(f.iloc[-1].to_dict(),(f['pair']<=f['pair'].iloc[-1]+1e-10).sum(),(f['composite']<=f['composite'].iloc[-1]+1e-10).sum())
# All four allelic fractions on each common row. No imputation for zero measurements.
arr=[];results=[];rng=np.random.default_rng(55091)
book=pd.ExcelFile(next(d.glob('41467_2026*.xlsx')))
for panel,nm,n,j in [('EB','6G,H',18,14),('AB','5E,F',23,15),('EL','S8E,F',19,14),('EBp','6I,J',11,15),('ELp','S8G,H',11,14)]:
 t=pd.read_excel(book,sheet_name=nm,header=None)
 genes=['Dlk1','Gtl2','Rian','Mirg']
 assert [a.split()[0] for a in t.iloc[1,j:j+8:2]]==genes and list(t.iloc[2,j:j+8])==['pat','mat']*4
 q=t.iloc[3:n+3,[1,2,3,4,5,6,j+1,j+3,j+5,j+7]].copy()
 q.columns=['id','genotype']+genes+['mat_'+k for k in genes]
 q['row']=q.index+1;q['panel']=panel;q['sheet']=nm;q['mutant']=~q.genotype.str.startswith('WT')
 for k in genes:
  q[k]=q[k].astype(float);q['mat_'+k]=q['mat_'+k].astype(float)/100
  assert q['mat_'+k].between(0,1).all()
  assert np.allclose(1-q['mat_'+k],t.iloc[3:3+n,j+2*genes.index(k)].to_numpy(float)/100)
  q['M_'+k]=q[k]*q['mat_'+k]
 q['P_Dlk1']=q.Dlk1-q.M_Dlk1
 nc=np.cbrt(q.Gtl2*q.Rian*q.Mirg)
 mnc=np.cbrt(q.M_Gtl2*q.M_Rian*q.M_Mirg)
 q['Q']=q.Dlk1/nc;q['pair']=q.Dlk1/q.Gtl2;q['maternal']=q.M_Dlk1/mnc;q['paternal']=q.P_Dlk1/mnc
 q['M_totalNC']=q.M_Dlk1/nc
 q['P_totalNC']=q.P_Dlk1/nc
 q['denom_adjustment']=nc/mnc
 arr.append(q)
 wt,mut=[p for _,p in q.groupby('mutant')]
 iw=rng.integers(len(wt),size=(50000,len(wt)));im=rng.integers(len(mut),size=(50000,len(mut)))
 for g in ['Q','pair','maternal','paternal','M_totalNC','P_totalNC','denom_adjustment']:
  a,b=[np.log2(t1[g].values) for t1 in (wt,mut)]
  fc=2**(b.mean()-a.mean());low,high=np.quantile(2**(b[im].mean(1)-a[iw].mean(1)),[.025,.975])
  results.append([panel,g,fc,low,high])
c=pd.concat(arr);save(c,'parent_rows')
f=pd.DataFrame(results,columns='panel metric fold lo hi'.split());save(f,'parent_comparison')
print(f[f.metric.isin(['maternal','paternal','denom_adjustment'])].round(4).to_string(index=False))
# mapping based on table S4 of Weinberg-Shukron et al. (2026) and local mm10 reference
dna=''.join((d/'fetal_clone_reference.fa').read_text().splitlines()[1:]).upper()
hits=[]
for role,seq in [('forward','CGCAAGAAGAAGAACCTCCTGT'),('reverse','ACGCTGCTTAGATCTCCTCATCA'),('sequencing','CAGCCTCCTTGTTGAA')]:
 a,b=seq,seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
 assert dna.count(a)+dna.count(b)==1
 start=109452801+max(dna.find(a),dna.find(b))
 hits.append([role,seq,'+' if a in dna else '-',start,start+len(seq)-1])
assert hits[1][4]-hits[0][3]+1==130 and hits[2][3]==109460328
snp=pd.read_table(d/'fetal_postnatal_cast_variants.tsv');test=snp[snp.pos0.between(hits[0][3]-1,hits[1][4]-1)]
assert len(test)==1 and test.pos0.item()==109460326 and test.B6.item()==dna[109460327-109452801]=='T' and test.CAST.item()=='C'
save(pd.DataFrame(hits,columns='role oligo orientation start1 end1'.split()),'assay_map')

