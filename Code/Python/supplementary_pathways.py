"""Study-specific parallel mediation diagrams, using the published standardized estimates."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from figure_style import SUPPORT as blue,RESILIENCE as teal,INK as ink
root=Path(__file__).resolve().parents[2]
dest=root/'Output'/'figures'
dest.mkdir(exist_ok=True,parents=True)
grey='#516476'
def fmt(x):return f'{x:.3f}'.replace('-','−')
def interval(r):return f'{fmt(r.beta)}  [{fmt(r.beta_low)}, {fmt(r.beta_high)}]'
def build():
 a=pd.read_csv(root/'Output/figure1_component_paths.csv').set_index(['study','predictor','outcome'])
 m=pd.read_csv(root/'Output/mediation.csv').set_index(['study','outcome','path'])
 ys={'Well':'Subjective well-being','LS':'Life satisfaction','SDS':'Depressive symptoms','ULS':'Loneliness'}
 rows=[]
 with plt.rc_context({'font.family':'Arial','pdf.fonttype':42}):
  for s in range(1,5):
   h=552 if s<4 else 348
   fig=plt.figure(figsize=(480/72,h/72))
   ax=fig.add_axes([0,0,1,1],xlim=(0,480),ylim=(h,0))
   ax.axis('off')
   def label(x,y,t,c=ink,size=9,bold=False,align='center'):
    ax.text(x,y,t,color=c,fontsize=size,fontweight='bold' if bold else 'normal',ha=align,va='center')
   def arrow(x,y,u,v,c,ls='-'):
    ax.annotate('',xy=(u,v),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',color=c,lw=1.05,linestyle=ls,mutation_scale=9))
   def rule(y):ax.plot([3,477],[y,y],c='#C6D3DB',lw=.65)
   for j,(y,name) in enumerate(ys.items()):
    if s==4 and j:break
    o=j*138
    sub=m.loc[s,y,:]
    if j:rule(o-1)
    if s<4:label(5,o+11,'abcd'[j]+'   '+name,ink,10.5,True,'left')
    mid=o+60
    label(42,mid,'Collectivism\nscore',ink,9.5,True)
    label(431,mid,name.replace(' ','\n'),ink,9.5,True)
    arrow(86,mid,380,mid,grey,'--')
    label(233,mid-7,'Direct  '+fmt(sub.loc['direct'].beta),grey,8.7)
    rec=dict(study=s,outcome=y,direct=sub.loc['direct'].beta,total=sub.loc['total'].beta)
    for k,(r,lab,c,sign) in enumerate([('PSS','Perceived support',blue,-1),('RS','Resilience',teal,1)]):
     u=a.loc[s,'IC',r].beta;v=a.loc[s,r,y].beta
     b=sub.loc['ind_'+r]
     assert abs(u*v-b.beta)<1e-8
     rec.update({r+'_a':u,r+'_b':v,r+'_indirect':b.beta,r+'_low':b.beta_low,r+'_high':b.beta_high})
     yy=mid+sign*31
     label(233,yy,lab,c,9.7,True)
     gap=49 if k==0 else 32
     arrow(86,mid+sign*6,233-gap,yy,c)
     arrow(233+gap,yy,380,mid+sign*6,c)
     label(129,mid+sign*29,fmt(u),c)
     label(337,mid+sign*29,fmt(v),c)
     if s<4:
      x=8+k*237
      label(x,o+117,'Via '+('support' if not k else 'resilience'),c,9,True,'left')
      label(x+71,o+117,interval(b),ink,9,False,'left')
    assert abs(rec['direct']+rec['PSS_indirect']+rec['RS_indirect']-rec['total'])<1e-8
    rows.append(rec)
   if s==4:
    rule(124)
    label(6,149,'Association',ink,10,True,'left')
    label(211,149,'Standardized estimate',ink,10,True)
    label(402,149,'β  [95% CI]',ink,10,True)
    def pos(v):return 211+520*v
    ax.plot([211,211],[162,309],color='#9DACB6',lw=.75)
    for v in [-.2,-.1,0,.1,.2]:label(pos(v),322,f'{v:g}'.replace('-','−'),grey,8.5)
    for j,(p,lab,c) in enumerate([('ind_PSS','Via support',blue),('ind_RS','Via resilience',teal),('ind_total','Combined indirect',ink),('direct','Direct',grey),('total','Total',ink)]):
     r=sub.loc[p];yy=179+j*29
     label(6,yy,lab,c,9,True,'left')
     ax.plot([pos(r.beta_low),pos(r.beta_high)],[yy,yy],lw=1.3,color=c)
     ax.plot(pos(r.beta),yy,'D' if p=='total' else 'o',ms=5,color=c)
     label(402,yy,interval(r),ink,9)
   fig.savefig(dest/f'pathways{s}.pdf')
   plt.close(fig)
 pd.DataFrame(rows).to_csv(root/'Output/supplementary_pathways.csv',index=False)
if __name__=='__main__':build()

