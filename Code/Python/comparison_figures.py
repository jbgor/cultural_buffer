from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
root=Path(__file__).resolve().parents[2]
out=root/'Output'/'figures'
def read(f):return pd.read_csv(root/'Output'/(f+'.csv'))
from figure_style import SAMPLE,MARKER,HIGH as H,LOW as L,SUPPORT as S,RESILIENCE as R,DIRECT as D,INK as K,BAND as F
X,G,T = SAMPLE[1],SAMPLE[2],SAMPLE[4]
plt.rcParams.update({'font.family':'Arial','font.size':9,'text.color':K,'axes.labelcolor':K,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8697A3','axes.linewidth':.65,'xtick.color':K,'ytick.color':K,'ytick.major.size':0,'xtick.major.size':3,'pdf.fonttype':42})
ys=['Well','LS','SDS','ULS']
nm=['Subjective well-being','Life satisfaction','Depressive symptoms','Loneliness']
m=read('mediation').set_index(['study','outcome','path']).sort_index()
def fmt(x):return f'{x:.3f}'.replace('-','−')
def ci(x,l,h):return f'{fmt(x)}  [{fmt(l)}, {fmt(h)}]'
def fig(h):return plt.figure(figsize=(8,h))
def title(x,y,t):f.text(x,y,t,fontsize=10.5,weight='bold',va='center')
def clean(a):
 a.spines['left'].set_visible(False)
 a.axvline(0,color='#8C9AA6',lw=.8,zorder=0)
def dot(a,y,x,l,h,c=K,mk='o'):
 a.plot([l,h],[y,y],lw=1.45,c=c)
 a.plot(x,y,mk,color=c,ms=5.4,mfc=c if l*h>0 else 'white',mew=1.15)
def save(i):
 name={2:'figure2_paths',3:'figure3_regions',4:'figure4_impact',5:'figure5_stages'}[i]
 f.savefig(out/(name+'.png'),dpi=300)
 f.savefig(out/(name+'.pdf'))
 plt.close(f)
def key(items,y):
 f.legend(handles=items,frameon=False,loc='center',bbox_to_anchor=(.5,y),ncol=len(items),handlelength=1.65,handletextpad=.55,columnspacing=1.7)
def band(a,y):a.axhspan(y-.5,y+.5,color=F,lw=0,zorder=-2)
f=fig(8.05)
key([Patch(color=c,label=t) for c,t in zip([S,R,D],['Via perceived support','Via resilience','Direct'])]+[Line2D([],[],color=K,marker='D',ms=5,label='Total (95% CI)')],.971)
for j,tt in enumerate(['a   Subjective well-being and life satisfaction','b   Depressive symptoms and loneliness']):
 top=.848-.456*j
 title(.019,top+.067,tt)
 a=f.add_axes([.211,top-.335,.36,.335])
 clean(a)
 a.set(xlim=[(-.055,.315),(-.43,.075)][j],ylim=(5.5,-.5),yticks=[],xticks=[np.arange(0,.31,.1),np.arange(-.4,.01,.1)][j])
 def cell(x,y,t,bold=False,col=K,align='center'):
  a.text(x,y,t,ha=align,va='center',transform=a.get_yaxis_transform(),fontsize=8.25,weight='bold' if bold else 'normal',color=col)
 for x,t,c in zip([1.12,1.33,1.53,1.925],['Support','Resilience','Direct','Total β  [95% CI]'],[S,R,K,K]):cell(x,-.88,t,True,c)
 for i in range(6):
  s=i%3+1
  k=j*2+i//3
  v=m.loc[(s,ys[k])]
  if i%3==0:cell(-.536,i+1,nm[k].replace('Subjective ','Subjective\n').replace('Depressive symptoms','Depressive\nsymptoms').replace('Life ','Life\n'),True,align='left')
  cell(-.043,i,['Xinjiang\n2022','Guangdong\n2022','Guangdong\n2023'][s-1],align='right')
  pos=neg=0
  for p,c,x in zip(['ind_PSS','ind_RS','direct'],[S,R,D],[1.12,1.33,1.53]):
   b=v.loc[p,'beta']
   a.barh(i-.13,b,left=pos if b>0 else neg,height=.42,color=c,edgecolor='white',linewidth=.35)
   cell(x,i,fmt(b),col=K if c==D else c)
   pos+=max(b,0);neg+=min(b,0)
  r=v.loc['total']
  assert abs(pos+neg-r.beta)<1e-8
  dot(a,i+.22,r.beta,r.beta_low,r.beta_high,K,'D')
  cell(1.925,i,ci(r.beta,r.beta_low,r.beta_high))
 a.plot([-.535,2.17],[2.5,2.5],transform=a.get_yaxis_transform(),clip_on=False,lw=.6,color=D)
f.text(.39,.002,'Standardized association (β)',ha='center',va='bottom')
save(2)
f=fig(6.65)
pred=read('figure3_regions_predictions')
reg=read('primary_regional').set_index('outcome')
diff=read('figure3_regions_indirect_source').set_index(['outcome','path'])
key([Line2D([],[],color=c,ls=ls,lw=2,label=t) for c,ls,t in [(X,'--','Xinjiang, 2022'),(G,'-','Guangdong, 2022')]],.958)
for i,y in enumerate(ys):
 x=.071+i*.238
 a=f.add_axes([x,.535,.19,.331])
 title(x-.032,.902,'abcd'[i]+'   '+nm[i].replace('Subjective ','Subjective\n     ').replace('Depressive symptoms','Depressive\n     symptoms'))
 for s,c,ls in [(1,X,'--'),(2,G,'-')]:
  z=pred.query('outcome==@y and study==@s')
  a.plot(z.IC,z.predicted,color=c,ls=ls,lw=1.7)
  a.fill_between(z.IC,z.CI_low,z.CI_high,color=c,alpha=.14,lw=0)
  ic=pd.read_csv(root/f'Data/Study{s}/scores.csv').IC
  a.plot(ic.quantile(np.arange(.02,1,.02)),[.025*s]*49,'|',ms=3,c=c,alpha=.65,transform=a.get_xaxis_transform())
 a.set(xlim=(2.4,7.15),xticks=[3,4,5,6,7],xlabel='Collectivism')
 a.margins(y=.14)
 a.tick_params(axis='y',length=3)
 if i==0:a.set_ylabel('Predicted score',labelpad=2)
 r=reg.loc[y]
 f.text(x+.095,.433,'B = '+fmt(r.B)+'\n'+('q < 0.001' if r.q_primary4<.001 else f'q = {r.q_primary4:.4f}'),ha='center')
for j,(p,c,t) in enumerate([('ind_PSS',S,'e   Via perceived support'),('ind_RS',R,'f   Via resilience')]):
 x=.222+.391*j
 title(x,.36,t)
 a=f.add_axes([x,.146,.35,.18])
 clean(a)
 a.set(ylim=(3.5,-.5),xlim=(-.19,.19),yticks=range(4),yticklabels=nm if j==0 else ['']*4,xticks=[-.15,-.1,-.05,0,.05,.1,.15])
 for i,y in enumerate(ys):
  r=diff.loc[y,p]
  if i%2==0:band(a,i)
  dot(a,i,r.delta_beta,r.CI_low,r.CI_high,c,'D' if j else 'o')
  a.text(-.169 if r.delta_beta>0 else .169,i,fmt(r.delta_beta),ha='left' if r.delta_beta>0 else 'right',va='center',fontsize=8.5)
f.text(.59,.078,'Difference in standardized indirect associations (Guangdong minus Xinjiang)',ha='center')
f.text(.5,.024,'Shading and horizontal lines show 95% CIs. Tick marks inside panels a–d indicate sample quantiles (2nd–98th percentiles).',ha='center',fontsize=8)
save(3)
f=fig(5.85)
title(.027,.953,'a   Differences in slopes by self-rated symptom severity')
a=f.add_axes([.222,.584,.745,.312])
clean(a)
a.set(ylim=(5.5,-.5),xlim=(-.6,1.27),xticks=[-.6,-.4,-.2,0,.2,.4],yticks=range(6),yticklabels=nm+['Perceived support','Resilience'])
a.spines['bottom'].set_bounds(-.6,.41)
a.text(.515,-.84,'B  [95% CI]',weight='bold')
a.text(1.16,-.84,'q',ha='center',weight='bold')
for i,r in enumerate(read('figure4_impact_interactions').itertuples()):
 c=H if r.outcome=='ULS' else L
 if c==H:a.axhspan(i-.5,i+.5,color=F,lw=0,zorder=-1)
 dot(a,i,r.B,r.CI_low,r.CI_high,c)
 a.text(.515,i,ci(r.B,r.CI_low,r.CI_high),va='center',color=c)
 a.text(1.16,i,fmt(r.q_primary6),ha='center',va='center',color=c,weight='bold' if c==H else 'normal')
a.text(-.1,6.92,'Interaction coefficient (higher minus lower severity)',ha='center')
title(.028,.452,'b   Predicted loneliness')
title(.673,.452,'c   Severity ratings')
a=f.add_axes([.103,.12,.485,.293])
for g,z in read('figure4_predictions').groupby('group'):
 c=[L,H][g]
 a.plot(z.IC_z,z['mean'],color=c,ls=['--','-'][g],lw=2,label=['Lower severity (n = 211)','Higher severity (n = 134)'][g])
 a.fill_between(z.IC_z,z.lo,z.hi,color=c,alpha=.14,lw=0)
a.set(xlabel='Collectivism (SD)',ylabel='Loneliness (SD)',xticks=[-2,-1,0,1,2])
a.legend(loc='lower left',fontsize=8,frameon=False)
a=f.add_axes([.723,.12,.24,.293])
h=read('figure4_impact_distribution')
assert h.n.sum()==345
a.bar(h.Sever,h.n,color=[L if x<=5 else H for x in h.Sever])
a.axvline(5.5,ls=':',color=K,lw=1)
a.set(xticks=range(0,11,2),xlabel='Severity rating',ylabel='Participants')
f.text(.5,.021,'Lines in a and shading in b show 95% CIs. The six interaction tests were adjusted for the false discovery rate.',ha='center',fontsize=8.3)
save(4)
f=fig(6.8)
pr=read('figure5_stage_predictions')
inter=read('primary_survey_year').set_index('outcome')
key([Line2D([],[],color=G,ls='-',label='Guangdong, 2022: during quarantine (n = 2,604)'),Line2D([],[],color=T,ls='--',label='Guangdong, 2024: after quarantine requirements were lifted (n = 335)')],.96)
for i,(y,t) in enumerate(zip(['Well','PSS','RS'],['a   Subjective well-being','b   Perceived support','c   Resilience'])):
 x=.092+.302*i
 title(x,.9,t)
 a=f.add_axes([x,.598,.26,.263])
 for g,c in enumerate([G,T]):
  z=pr.query('outcome==@y and survey_year==@g')
  a.plot(z.IC_z,z['mean'],color=c,ls=['-','--'][g],lw=1.7)
  a.fill_between(z.IC_z,z.CI_low,z.CI_high,color=c,alpha=.15,lw=0)
 a.set(xlim=(-2,2),xticks=[-2,-1,0,1,2],xlabel='Collectivism (SD)')
 if i==0:a.set_ylabel('Predicted score (SD)')
 r=inter.loc[y]
 f.text(x+.13,.517,'B = '+fmt(r.B)+', q '+('< 0.001' if r.q<.001 else '= '+fmt(r.q)),ha='center')
title(.023,.453,'d   Relative pathway strength at each stage')
gaps=read('check_survey_year').set_index('term')
a=f.add_axes([.231,.314,.433,.091]);clean(a)
a.set(ylim=(1.5,-.5),yticks=[0,1],yticklabels=['Guangdong, 2022','Guangdong, 2024'],xlim=(-.12,.18),xticks=[-.1,-.05,0,.05,.1,.15])
a.text(.208,-.82,'Support minus resilience [95% CI]',weight='bold',fontsize=8.6)
for j,c in enumerate([G,T]):
 r=gaps.loc['GAP'+str(j)]
 dot(a,j,r.python,r.py_low,r.py_high,c,MARKER[[2,4][j]])
 a.text(.208,j,ci(r.python,r.py_low,r.py_high),va='center')
title(.023,.227,'e   Differences between stages (2024 minus 2022)')
a=f.add_axes([.231,.041,.433,.134]);clean(a)
a.set(ylim=(2.5,-.5),yticks=[0,1,2],yticklabels=['Via support','Via resilience','Support minus resilience'],xlim=(-.12,.18),xticks=[-.1,-.05,0,.05,.1,.15])
a.text(.208,-.77,'Difference [95% CI]',weight='bold')
for i,r in enumerate(read('survey_year_path_contrast').itertuples()):
 if i==2:band(a,2)
 dot(a,i,r.difference,r.low,r.high,[S,R,K][i],['o','D','s'][i])
 a.text(.208,i,ci(r.difference,r.low,r.high),va='center',weight='bold' if i==2 else 'normal')
save(5)
