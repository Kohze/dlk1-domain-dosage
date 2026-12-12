# Paper 5. All distances in printer's points. Coordinates of observations are checked on export.
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator,FuncFormatter,NullLocator
d=Path(__file__).resolve().parent
out=d.parent/'figures';out.mkdir(exist_ok=True)
def read(x):return pd.read_table(d/(x+'.tsv'))
dat=read('eight_panels');est=read('panel_estimates');mix=read('mixture')
early='E15.5 brain';late='9-week brain'
ink='#112d40';grey='#485F72';line='#859bae';grid='#d4e0e6';teal='#00756b';rust='#B54613';blue='#24569A';violet='#6F417E';light='#edf5f5'
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':8.6,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.edgecolor':line,'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.width':.6,'ytick.major.width':.6,'axes.labelpad':3,'pdf.fonttype':42,'axes.axisbelow':True,'lines.solid_capstyle':'round'})
W=448
def page(h):
 global f,H,points
 H=h;f=plt.figure(figsize=(W/72,H/72),facecolor='white');points=0
def ax(x,y,w,h):return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def txt(x,y,s,c=ink,sz=8.6,b=False,ha='left'):
 f.text(x/W,1-y/H,s,color=c,fontsize=sz,va='center',ha=ha,weight='bold' if b else 'normal')
def lab(x,y,a,t):
 if a:txt(x,y,a,ink,11.8,True)
 txt(x+(15 if a else 0),y,t,ink,9.7,True)
def rect(x,y,w,h,c):f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=f.transFigure,lw=0,fc=c,zorder=-2))
def sep(y):rect(2,y,444,.8,grid)
def key(x,y,s,c,m='o'):
 f.add_artist(Line2D([x/W],[1-y/H],marker=m,ms=5,mec=c,mfc=c,color=c,transform=f.transFigure,ls='none'));txt(x+7,y,s,ink,8.4)
def save(k,n=0):
 assert n==points,(k,n,points)
 f.canvas.draw()
 for a in f.axes:
  for coll in a.collections:
   if not isinstance(coll,mpl.collections.PathCollection):continue
   pos=coll.get_offset_transform().transform(coll.get_offsets())
   assert all(a.bbox.contains(*xy) for xy in pos),(k,pos)
 f.savefig(out/(k+'.pdf'),metadata={'Author':'Robin Gounder and Samuel Schmidt','CreationDate':None,'ModDate':None})
 print(k,points,'individual points verified',flush=True)
 plt.close(f)
def log(a,ls,lim,axis='x',ref=True):
 getattr(a,'set_'+axis+'scale')('log',base=2)
 getattr(a,'set_'+axis+'lim')(*lim);e=getattr(a,axis+'axis')
 e.set_major_locator(FixedLocator(ls));e.set_major_formatter(FuncFormatter(lambda v,p:f'{v:g}'));e.set_minor_locator(NullLocator())
 a.grid(axis=axis,lw=.6,color=grid)
 if ref:(a.axvline if axis=='x'else a.axhline)(1,color=grey,lw=.8,ls=(0,(3,3)),zorder=1)
def forest(a,j,v,l,h,c,m='o'):
 assert a.get_xlim()[0]<l<=v<=h<a.get_xlim()[1],(l,v,h,a.get_xlim())
 a.plot([l,h],[j,j],lw=1.45,color=c);a.scatter(v,j,s=31,marker=m,c=c,edgecolor='white',linewidth=.65,zorder=3)
def cats(a,labs):
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0);a.set_yticks(range(len(labs)),labs);a.set_ylim(max(1,len(labs))-.5,-.5)
def gm(v):return np.exp(np.mean(np.log(v)))
def dots(a,x,y,c,m='o',size=23):
 global points
 assert len(x)==len(y) and np.isfinite(np.array([x,y])).all()
 v=a.scatter(x,y,s=size,marker=m,color=c,edgecolor='white',lw=.55,zorder=4)
 assert np.allclose(v.get_offsets(),np.column_stack([x,y]))
 points+=len(x)
def spread(values,factor,gap):
 # Linear displacement along the categorical axis only, in physical points.
 lanes=[]
 for x in sorted(values):
  for lane in [0,1,-1,2,-2,3,-3,4,-4,5,-5]:
   if all(abs(np.log2(x/z))*factor>=gap or k!=lane for z,k in lanes):break
  else:raise ValueError('No free lane')
  lanes.append((x,lane))
 x,k=np.array(lanes).T
 return x,(k-(min(k)+max(k))/2)*gap
def cloud(a,v,j,c,m):
 pp=a.get_position().height*H/np.log2(np.divide(*a.get_ylim()[::-1]))
 width=a.get_position().width*W/np.ptp(a.get_xlim())
 vals,dx=spread(v,pp,5.55)
 assert max(abs(dx))<width*.31
 dots(a,j-.067+dx/width,vals,c,m)
 a.plot([j+.30,j+.446],[gm(v)]*2,color=ink,lw=1.65,zorder=5)
def agecols(y,x1=351,x2=413):
 key(x1-14,y,'E15.5',teal);key(x2-19,y,'9 weeks',rust,'s')
ages=[('EB',early,teal,'o',351,-.175),('AB',late,rust,'s',413,.175)]
seq=['EB','AB','EL','AL','EBp','ABp','ELp','ALp']
def label(n):return ('E15.5 'if n[0]=='E'else '9 wk ')+('brain' if n[1]=='B'else 'liver')
def headrow(y,txt1):txt(4,y,txt1,grey,8.3,True);agecols(y)
def num(x,y,v,c,b=True):txt(x,y,f'{v:.2f}',c,8.9,b,'center')
page(391)
lab(2,10,'a','Brain RNA after maternal IG-TRE deletion')
headrow(31,'Measure')
a=ax(79,43,235,130);cats(a,[]);a.set_ylim(5.5,-.5)
log(a,[.25,.5,1,2,4],(.18,5));a.set_xlabel('Deletion / wild type (fold)')
a.axhspan(4.5,5.5,color=light,zorder=-4);rect(2,43+130*5/6,444,130/6,light)
for j,(gn,desc) in enumerate(zip(['Dlk1','Gtl2','Rian','Mirg','NC','R'],['Dlk1','Gtl2','Rian','Mirg','RNA index','Dlk1 / index'])):
 y=43+(j+.5)*130/6
 txt(4,y,desc,ink,8.6,j==5)
 for nm,_,co,m,x,off in ages:
  q=est.query('panel==@nm and gene==@gn').iloc[0];forest(a,j+off,q.fold,q.lo,q.hi,co,m)
  num(x,y,q.fold,co,j==5)
sep(207);lab(2,222,'b','Individual brain samples');lab(232,222,'c','Contributions to the log ratio')
key(33,241,'Wild type',grey);key(101,241,'Deletion',violet,'s')
a=ax(40,258,173,92);log(a,[.5,1,2,4,8],(.32,11),'y');a.set_ylabel('Dlk1 / index (fold vs WT)')
a.set(xlim=(-.48,3.54),xticks=[]);txt(25,361,'n',grey)
for j,(n,mut) in enumerate([('EB',False),('EB',True),('AB',False),('AB',True)]):
 vals=dat.query('panel==@n and mut==@mut').R.values/gm(dat.query('panel==@n and mut==False').R)
 cloud(a,vals,j,violet if mut else grey,'s' if mut else 'o')
 txt(40+173*(j+.48)/4.02,361,str(len(vals)),grey,8.2,False,'center')
a.axvline(1.5,color=grid,lw=.7)
txt(83,377,'E15.5',teal,8.5,True,'center');txt(169,377,'9 weeks',rust,8.5,True,'center')
key(253,241,'Dlk1',blue,'s');key(313,241,'Inverse RNA index',rust,'s')
a=ax(273,258,165,92)
for j,n in enumerate(['EB','AB']):
 v1=np.log2(est.query("panel==@n and gene=='Dlk1'").fold.item());v2=-np.log2(est.query("panel==@n and gene=='NC'").fold.item())
 assert np.isclose(2**(v1+v2),est.query("panel==@n and gene=='R'").fold.item())
 for v,co,left in [(v1,blue,0),(v2,rust,v1)]:
  a.barh(j,v,left=left,color=co,height=.46);a.text(left+v/2,j,f'{v:.2f}',color='white',ha='center',va='center',size=8,weight='bold')
a.set(ylim=(1.55,-.55),xlim=(0,1.56),yticks=[0,1],yticklabels=['E15.5','9 weeks'],xticks=[0,.5,1,1.5],xlabel='Change in log$_2$ ratio');a.grid(axis='x',color=grid,lw=.6)
save('balance',41)
page(489)
lab(2,10,'a','Dlk1 relative to the noncoding RNA index')
for x,s in [(4,'Deletion'),(69,'Tissue'),(138,'WT / del.'),(351,'Fold (95% interval)')]:txt(x,31,s,grey,8.3,True)
a=ax(187,41,151,134);log(a,[.25,.5,1,2,4],(.21,5));cats(a,[]);a.set_ylim(7.5,-.5);a.set_xlabel('Deletion / wild type (fold)')
for j,n in enumerate(seq):
 q=est.query("panel==@n and gene=='R'").iloc[0]
 y=41+(j+.5)*134/8;co=teal if j<2 else blue if j<4 else grey
 if j==4:sep(y-8.5)
 if j in (0,4):txt(4,y,'Maternal' if j==0 else 'Paternal',ink,8.5,True)
 txt(69,y,label(n));txt(154,y,f'{q.nwt} / {q.nmut}',grey,8.3,False,'center')
 forest(a,j,q.fold,q.lo,q.hi,co,'s' if 'p'in n else 'o')
 txt(351,y,f'{q.fold:.2f}',co,8.5,True);txt(374,y,f'({q.lo:.2f}–{q.hi:.2f})',ink,8.3)
sep(209);lab(2,224,'b','Dlk1 expression and maternal fraction in brain')
key(313,224,'Wild type',grey);key(379,224,'Deletion',violet,'s')
z=read('animal_values')
for j,(st,name) in enumerate([(early,'E15.5'),(late,'9 weeks')]):
 x=42+j*211
 a=ax(x,256,178,91);a.grid(color=grid,lw=.6)
 sub=z[z.stage==st]
 txt(x,243,name,ink,8.5,True);txt(x+175,243,f'n = {len(sub)}',grey,8.2,False,'right')
 for mut,c,m in [(False,grey,'o'),(True,violet,'s')]:
  h=sub[sub.mut==mut];dots(a,h.mat,h.Dlk1,c,m,14)
 log(a,[5,10,20,40] if not j else [5,10,15,20],(4.5,45) if not j else (4.5,22),ref=False)
 log(a,[.25,.5,1,2,4] if not j else [.5,1,1.5,2],(.14,5.8) if not j else (.45,2.1),'y',False)
 a.set_xlabel('Maternal fraction (%)')
 if not j:a.set_ylabel('Dlk1 (rel. units)')
 else:
  assert len(sub[sub.mat.eq(20)])==2
  a.annotate('2 samples',xy=(20,1.65),xytext=(9.25,1.82),size=8.5,weight='bold',color=violet,arrowprops=dict(arrowstyle='-',lw=.8,color=violet,shrinkB=3,connectionstyle='angle,angleA=0,angleB=122,rad=1.5'))
sep(381);lab(2,397,'c','Reconstructed brain Dlk1 signal');agecols(397)
a=ax(91,409,222,46);cats(a,['Total','Paternal','Maternal']);log(a,[1,2,4,8],(.55,14));a.set_xlabel('Ratio of arithmetic means')
t=read('effects')
for j,nm in enumerate(['total_signal','paternal_signal','maternal_signal']):
 for _,st,c,m,x,of in ages:
  q=t.query('comparison==@st and measure==@nm').iloc[0];forest(a,j+of*1.25,q.estimate,q.low95,q.high95,c,m)
  num(x,409+(j+.5)*46/3,q.estimate,c)
save('controls',41)
page(388)
lab(2,10,'a','Dlk1 assays share an exon 5 amplicon')
txt(443,10,'mm10  /  chr12',grey,8.4,False,'right')
a=ax(12,30,424,70)
a.set(xlim=(230,375),ylim=(0,1));a.axis('off')
a.plot([237.5,367.5],[.49,.49],lw=9,color='#d8e6ed',solid_capstyle='butt')
for role,seq0,strand,start,end in read('assay_map').itertuples(index=False,name=None):
 x0,x1=start-109460000-.5,end-109460000+.5
 if strand=='-':x0,x1=x1,x0
 sy=.24 if role=='sequencing' else .74
 a.annotate('',xy=(x1,sy),xytext=(x0,sy),arrowprops=dict(arrowstyle='-|>',shrinkA=0,shrinkB=0,color=blue if sy>.5 else teal,lw=1.65))
 a.text((x1+x0)/2,sy+(.17 if sy>.5 else -.17),role.capitalize(),color=ink,ha='center',va='center',fontsize=8.5)
a.plot([327,327],[.19,.8],lw=1.4,c=rust)
a.text(327,.88,'B6  T / C  CAST',color=rust,ha='center',weight='bold',size=8.4)
a.text(282,.48,'130 bp',va='center',ha='center',size=8.4,color=ink)
a.text(237.5,.18,'109,460,238',color=grey,size=8.1)
a.text(325,.18,'109,460,327',color=rust,size=8.1,ha='right')
a.text(367.5,.18,'109,460,367',color=grey,size=8.1,ha='right')
sep(108);lab(2,123,'b','Dlk1 relative to maternal noncoding RNA');agecols(123)
t5=read('parent_comparison')
a=ax(87,141,223,66);cats(a,['Maternal Dlk1','Paternal Dlk1']);log(a,[1,2,4,8],(.80,14))
a.set_xlabel('Deletion / wild type (fold)')
for j,v in enumerate(['maternal','paternal']):
 for n,_,clr,mark,xc,off in ages:
  g=t5.query('panel==@n and metric==@v').iloc[0]
  forest(a,j+off,g.fold,g.lo,g.hi,clr,mark)
  num(xc,141+33*(j+.5),g.fold,clr)
sep(242);lab(2,257,'c','How much does a maternal-only denominator change the estimate?')
a=ax(147,278,189,72);a.set_xlim(-1.5,2.7);a.set_xticks([-1,0,1,2]);a.grid(axis='x',color=grid,lw=.6)
a.axvline(0,color=grey,ls=(0,(3,3)),lw=.8);cats(a,[])
a.set_ylim(4.5,-.5);a.set_xlabel('Change in fold estimate (%)')
for x,s in [(4,'Deletion'),(71,'Tissue'),(350,'Change (%)')]:txt(x,272,s,grey,8,True)
for j,n in enumerate(['EB','AB','EL','EBp','ELp']):
 y=278+(j+.5)*72/5
 if j in (0,3):txt(4,y,'Maternal' if j==0 else 'Paternal',ink,8.3,True)
 txt(71,y,label(n),ink,8.3)
 g=t5.query("panel==@n and metric=='denom_adjustment'").iloc[0];v,l,h=100*(g[['fold','lo','hi']].values-1)
 co=[teal,rust,blue,grey,grey][j];forest(a,j,v,l,h,co,['o','s','o','D','D'][j])
 txt(373,y,f'{v:+.2f}',co,8.7,True,'center')
save('parental')
page(403)
lab(2,10,'a','Expression shifts that constrain tissue composition')
headrow(31,'RNA signal')
a=ax(96,42,217,126);cats(a,[]);a.set_ylim(5.5,-.5);log(a,[.5,1,2,4,8],(.29,8.5));a.set_xlabel('Ratio of arithmetic group means')
w=read('witness')
for j,(n,desc) in enumerate(zip(['Dlk1','maternal_signal','paternal_signal','Gtl2','Rian','Mirg'],['Total Dlk1','Maternal Dlk1','Paternal Dlk1','Gtl2','Rian','Mirg'])):
 pos=42+(j+.5)*21
 txt(4,pos,desc)
 for _,st,c,m,x,of in ages:
  y=w.query('stage==@st and feature==@n').fold.iloc[0]
  ext=mix.query("stage==@st and variant=='split'").iloc[0]
  a.plot([1,y],[j+of]*2,c=c,lw=1.25);a.scatter(y,j+of,s=27,c=c,marker=m,edgecolor='white',lw=.55,zorder=3)
  num(x,pos,y,c,n in [ext.highest,ext.lowest])
sep(201);lab(2,217,'b','Minimum spread in RNA weights');lab(238,217,'c','Two-component mixtures')
key(32,237,'Total Dlk1',grey,'o');key(111,237,'Alleles separate',violet,'s')
a=ax(76,256,140,110);cats(a,['Brain, E15.5','Brain, 9 wk','Liver, E15.5','Brain, pat.','Liver, pat.']);log(a,[1,2,4,8],(.86,10));a.set_xlabel('Maximum / minimum weight ratio')
for j,st in enumerate([early,late,'E15.5 liver','E15.5 brain paternal deletion','E15.5 liver paternal deletion']):
 h=mix[mix.stage.eq(st)];x1=h.query("variant=='direct'").spread.item();x2=h.query("variant=='split'").spread.item()
 a.plot([x1,x2],[j-.16,j+.16],lw=1.1,c=line)
 for x,o,c,m in [(x1,-.16,grey,'o'),(x2,.16,violet,'s')]:a.scatter(x,j+o,c=c,s=29,marker=m,zorder=3,edgecolors='white',lw=.55)
a=ax(274,256,161,110);a.grid(color=grid,lw=.55)
a.plot([0,100],[0,100],ls=':',lw=1,c=grey)
a.plot([10,10],[0,47],ls='--',c=grey,lw=.8)
cur=read('curves')
for st,c,ls,m,dy,name in [(early,teal,'-','o',30,'E15.5'),(late,rust,'--','s',-6,'9 wk')]:
 x=cur.query("stage==@st and variant=='split'")
 r=mix.query("stage==@st and variant=='split'").spread.item()
 assert np.allclose(x.final,r*x.initial/(1-x.initial+r*x.initial))
 a.plot([0,*list(x.initial*100),100],[0,*list(x.final*100),100],lw=1.55,c=c,ls=ls)
 h=100*r/(9+r)
 a.annotate(f'{h:.1f}%',(10,h),xytext=(23 if st==early else 35,h+dy-23),bbox=dict(facecolor='white',edgecolor='none',pad=.3),color=c,fontsize=8.4,weight='bold',arrowprops=dict(arrowstyle='-',lw=.8,color=c))
 a.scatter(10,h,color=c,s=11,zorder=4,marker=m,lw=.4,edgecolor='white')
 start=272 if st==early else 362
 f.add_artist(Line2D([start/W,(start+17)/W],[1-237/H]*2,lw=1.5,color=c,ls=ls,transform=f.transFigure))
 txt(start+21,237,f'{name}  {r:.2f}×',c,8.3,True)
a.set(xlim=(0,100),ylim=(0,102),xlabel='WT RNA weight (%)',ylabel='Deletion RNA weight (%)',xticks=[0,10,25,50,75,100],yticks=[0,25,50,75,100])
save('mixture')
page(388)
lab(2,10,'a','E15.5 rescue cross');lab(220,10,'b','Expression relative to wild type')
h=read('rescue_animals');groups=h.group.unique()
colors=[grey,rust,teal,blue];labs=['WT','CGI','TRE','Both']
a=ax(41,36,161,118);log(a,[.01,.03,.1,.3,1,3],(.005,4.2),'y');a.set(ylabel='Dlk1 / index (fold vs WT)',xlim=(-.48,3.54),xticks=range(4),xticklabels=labs)
for j,g in enumerate(groups):
 sub=h[h.group==g]
 cloud(a,sub.relative_Dlk1.values/gm(h.loc[h.group=='WT','relative_Dlk1']),j,colors[j],'o')
 txt(41+161*(j+.48)/4.02,182,f'n = {len(sub)}',grey,8.1,False,'center')
gn=['Dlk1','Gtl2','Rian','Mirg']
ref=np.log2(h.loc[h.group==groups[0],gn]).mean()
r=read('earlier_estimates');s=read('rescue')
def shade(val):
 v=np.clip(np.log2(val)/2,-1,1)
 base=np.array([.955,.969,.975]);end=np.array(mpl.colors.to_rgb('#305b90' if v<0 else '#974114'))
 return tuple(base+(end-base)*abs(v)**1.37)
for j,g in enumerate(groups[1:]):
 v=np.exp2(np.log2(h.loc[h.group==g,gn]).mean()-ref)
 assert np.isclose(v.iloc[0]/gm(v.iloc[1:]),s.loc[s.group==g,'estimate'].item())
 x=295+j*59;txt(x,33,labs[j+1],ink,8.6,True,'center')
 for i,val in enumerate(v):
  y=55+28*i
  if j==0:txt(228,y,gn[i],ink,8.6,True)
  col=shade(val)
  rect(x-28,y-12.5,56,25,col)
  num(x,y,val,'white' if np.mean(col)<.51 else ink,True)
for j in range(128):rect(269+j*1.35,161,1.65,7,shade(2**(j*4/127-2)))
for j,v in enumerate(['≤0.25','0.5','1','2','≥4']):txt(271+j*41,180,v,grey,8.1,False,'center')
sep(201);lab(2,217,'c','Relative Dlk1 in two rescue designs')
key(135,238,'Paternal deletion alone',rust,'s');key(283,238,'Double deletion',blue)
a=ax(126,265,190,86);log(a,[.015625,.0625,.25,1,2],(.007,2.5));a.set_xticks([.015625,.0625,.25,1,2],['1/64','1/16','1/4','1','2'])
cats(a,[]);a.set_ylim(2.5,-.5);a.set_xlabel('Dlk1 / index (fold vs WT)')
for x,name in [(4,'Age'),(43,'Maternal lesion'),(336,'Paternal'),(398,'Double')]:txt(x,258,name,grey,8.1,True)
for j,age in enumerate(['E8.5','E18.5','E15.5']):
 Y=265+(j+.5)*86/3
 txt(4,Y,age);txt(43,Y,'Full IG-DMR' if j<2 else '550 bp IG-TRE')
 if j<2:x,y=[r.query('age==@age and group==@k').R.item()for k in ['CGI-P','Double']]
 else:x,y=s.estimate.iloc[[0,2]]
 a.plot([x,y],[j,j],c=line,lw=1.3)
 for xx,c,m,ix in [(x,rust,'s',0),(y,blue,'o',2)]:
  if j==2:
   g=s.iloc[ix];forest(a,j,xx,g.low95,g.high95,c,m)
  else:a.scatter(xx,j,c=c,s=31,marker=m,zorder=3,edgecolors='white',lw=.6)
 txt(351,Y,f'{x:.3f}' if j==2 else f'{x:.2f}',rust,8.8,True,'center');num(413,Y,y,blue)
save('rescue',22)
page(492)
lab(2,10,'','Individual brain and liver measurements')
key(302,10,'Wild type',grey);key(374,10,'Deletion',violet,'s')
txt(4,32,'Tissue and age',grey,8.3,True);txt(96,32,'n',grey,8.4,True,'center')
a=ax(110,43,325,394)
log(a,[.0625,.125,.25,.5,1,2,4,8,16,32],(.043,45))
a.set_xticks([.0625,.125,.25,.5,1,2,4,8,16,32],['1/16','1/8','1/4','1/2','1','2','4','8','16','32'])
a.set_ylim(7.5,-.5);a.set_yticks([]);a.spines['left'].set_visible(False)
for j,n in enumerate(seq):
 h=dat.query("panel==@n");w=h[~h.mut].R;ref=gm(w)
 top=43+394*(j+.5)/8
 txt(4,top-6,label(n),ink,8.7,True)
 txt(4,top+6,('Paternal' if n.endswith('p')else 'Maternal')+' deletion',grey,8.2)
 if j:
  a.axhline(j-.5,color=grid if j!=4 else line,lw=.6 if j!=4 else 1)
  rect(3,top-394/16,107,.65 if j!=4 else 1,grid if j!=4 else line)
 for mut,c,y,m in [(False,grey,j-.238,'o'),(True,violet,j+.238,'s')]:
  vals=h[h.mut==mut].R/ref
  x,dy=spread(vals,325/np.log2(45/.043),5)
  assert max(abs(dy))<=8
  dots(a,x,y+dy/(394/8),c,m,18)
  txt(96,top+(y-j)*394/8,str(len(vals)),c,8.3,True,'center')
  assert np.isclose(gm(vals),est.query("panel==@n and gene=='R'").fold.item() if mut else 1)
  a.plot([gm(vals)]*2,[j-.066,j+.066],color=c,lw=1.6,zorder=3)
a.set_xlabel('Dlk1 / index relative to the wild-type geometric mean')
txt(111,480,'Paired ticks between groups show the two geometric means.',grey,8.3)
save('animals',135)
page(462)
lab(2,10,'a','E18.5 embryo weight and RNA ratios')
key(270,10,'≤900 mg  (12)',teal);key(358,10,'>900 mg  (3)',rust,'s')
b=read('growth_source').iloc[:15];t=read('triples');g=read('growth')
for j,(k,title) in enumerate([('pair','Dlk1 / Gtl2'),('composite','Dlk1 / RNA index')]):
 a=ax(41+218*j,53,171,111)
 for v,c,marker in [(b.weight<=900,teal,'o'),(b.weight>900,rust,'s')]:
  dots(a,b.loc[v,'weight'],b.loc[v,k],c,marker,28)
 a.axvline(900,ls=(0,(3,3)),color=grey,lw=.75)
 a.grid(lw=.55,color=grid);a.set(xlim=(675,1020),ylim=(0,.7),xticks=[700,800,900,1000],yticks=[0,.2,.4,.6],xlabel='Embryo weight (mg)')
 if not j:a.set_ylabel('Individual ratio')
 txt(42+218*j,35,title,ink,8.8,True)
 txt(210+218*j,35,'ρ = %.3f'%g.query("metric==@k and comparison=='all'").rho.item(),ink,8.8,True,'right')
sep(200);lab(2,216,'b','Weight correlations across all 455 three-embryo omissions')
key(96,236,'All 15 embryos',blue);key(209,236,'Three heaviest omitted',rust,'s')
a=ax(83,260,259,147);cats(a,['Dlk1 alone','Dlk1 / Gtl2','Dlk1 / index'])
hist=[]
for k in ['Dlk1','pair','composite']:
 counts,edges=np.histogram(t[k],bins=np.linspace(.1,.94,43));assert counts.sum()==455
 hist.append(counts)
for x,v in [(367,'All 15'),(417,'12 left')]:txt(x,254,v,ink,8.4,True,'center')
for j,k in enumerate(['Dlk1','pair','composite']):
 a.bar((edges[:-1]+edges[1:])/2,-.59*hist[j]/50,bottom=j+.18,width=.0185,color='#7197ad')
 a.axhline(j+.18,color=line,lw=.4,zorder=0)
 for name,c,mark,xc in [('all',blue,'o',367),('up_to_900mg',rust,'s',417)]:
  v=g.query('metric==@k and comparison==@name').rho.item()
  if name!='all':assert np.isclose(v,t[k].min())
  a.scatter(v,j+.31,s=25,marker=mark,color=c,edgecolor='white',lw=.5,zorder=4)
  txt(xc,260+147*(j+.5)/3,f'{v:.3f}',c,8.8,True,'center')
a.set(xlim=(.1,.94),xticks=[.1,.2,.3,.4,.5,.6,.7,.8,.9],xlabel='Spearman correlation with embryo weight')
a.grid(axis='x',lw=.5,c=grid)
txt(84,448,'Histogram scale',grey,8.2,True);rect(154,436,5,14.46,'#7197ad');txt(165,448,'25 omissions per bin of width 0.02',grey,8.2)
save('growth',30)

