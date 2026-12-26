"""Compute the statistics used in Figures 1-5 and S1-S4."""
from pathlib import Path
import argparse, json, platform
import numpy as np
import pandas as pd
import scipy
from scipy import stats
import statsmodels
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'Output';FIG=ROOT/'Output'/'figures'
CORE=['Well','LS','SDS','ULS']
LABEL={'Well':'Subjective well-being','LS':'Life satisfaction','SDS':'Depressive symptoms','ULS':'Loneliness',
       'PSS':'Perceived support','RS':'Resilience'}
SEED=20261008

def z(x):return (x-x.mean())/x.std(ddof=0)
def term(m,name):
    ci=m.conf_int().loc[name]
    return dict(B=float(m.params[name]),SE=float(m.bse[name]),statistic=float(m.tvalues[name]),
                p=float(m.pvalues[name]),CI_low=float(ci.iloc[0]),CI_high=float(ci.iloc[1]),
                n=int(m.nobs),df=float(m.df_resid),R2=float(m.rsquared))
def bh(rows,keys):
    d=pd.DataFrame(rows)
    for _,ix in d.groupby(keys,dropna=False).groups.items():d.loc[ix,'q']=multipletests(d.loc[ix,'p'],method='fdr_bh')[1]
    return d
def fit(d,y,rhs,robust=True):return smf.ols(f'{y} ~ {rhs}',data=d).fit(cov_type='HC3' if robust else 'nonrobust',use_t=True)

def mediation(d,ys,B,seed):
    cols=['IC','PSS','RS','Age','Gen']+ys
    d=d[cols].dropna();a=d.to_numpy(float);sx=d.IC.std(ddof=0);sy=d[ys].std(ddof=0).to_numpy()
    def calc(v):
        x=np.column_stack([np.ones(len(v)),v[:,0],v[:,3],v[:,4]==2])
        ac=np.linalg.lstsq(x,v[:,1:3],rcond=None)[0][1]
        q=np.column_stack([x,v[:,1:3]])
        bc=np.linalg.lstsq(q,v[:,5:],rcond=None)[0]
        direct=bc[1];ip=ac[0]*bc[-2];ir=ac[1]*bc[-1]
        total=np.linalg.lstsq(x,v[:,5:],rcond=None)[0][1]
        assert np.max(np.abs(total-direct-ip-ir))<1e-7
        return np.stack([total,direct,ip,ir,ip+ir])
    point=calc(a);rng=np.random.default_rng(seed);boots=np.empty((B,5,len(ys)))
    for b in range(B):boots[b]=calc(a[rng.integers(len(a),size=len(a))])
    ci=np.percentile(boots,[2.5,97.5],axis=0);rows=[]
    for i,path in enumerate(['total','direct','ind_PSS','ind_RS','ind_total']):
        for j,y in enumerate(ys):
            rows.append(dict(outcome=y,path=path,n=len(d),B=point[i,j],CI_low=ci[0,i,j],CI_high=ci[1,i,j],
                             beta=point[i,j]*sx/sy[j],beta_low=ci[0,i,j]*sx/sy[j],beta_high=ci[1,i,j]*sx/sy[j]))
    return rows,boots*(sx/sy)[None,None,:]


def main(B=5000):
    OUT.mkdir(exist_ok=True)
    data={s:pd.read_csv(ROOT/f'Data/Study{s}/scores.csv') for s in range(1,5)}
    paths=[]; med=[]; bootstrap={};gaps=[]
    for s,d in data.items():
        ys=CORE if s<4 else ['Well']
        r,b=mediation(d,ys,B,SEED+s)
        med += [dict(study=s,**x) for x in r];bootstrap[s]=b
        for y in ['PSS','RS']:
            paths.append(dict(study=s,outcome=y,path='a',**term(fit(d,y,'IC + Age + C(Gen)',False),'IC')))
        for y in ys:
            model=fit(d,y,'IC + PSS + RS + Age + C(Gen)',False)
            for x in ['PSS','RS']:paths.append(dict(study=s,outcome=y,path='b_'+x,**term(model,x)))
        if s in (2,4):
            lo,hi=np.percentile(b[:,2,0]-b[:,3,0],[2.5,97.5])
            v={t['path']:t['beta'] for t in r if t['outcome']=='Well'}
            gaps.append(dict(term='GAP'+str(int(s==4)),python=v['ind_PSS']-v['ind_RS'],py_low=lo,py_high=hi))
    pd.DataFrame(gaps).to_csv(OUT/'check_survey_year.csv',index=False)
    pd.DataFrame(paths).to_csv(OUT/'path_coefficients.csv',index=False)
    md=pd.DataFrame(med);md.to_csv(OUT/'mediation.csv',index=False)
    diff=[]
    for a,b,ys,tag in [(1,2,CORE,'Guangdong_minus_Xinjiang'),(2,4,['Well'],'2024_minus_2022')]:
        for j,y in enumerate(ys):
            for k,path in enumerate(['total','direct','ind_PSS','ind_RS','ind_total']):
                v=bootstrap[b][:,k,j]-bootstrap[a][:,k,j];lo,hi=np.percentile(v,[2.5,97.5])
                p1=md[(md.study==a)&(md.outcome==y)&(md.path==path)].beta.iloc[0]
                p2=md[(md.study==b)&(md.outcome==y)&(md.path==path)].beta.iloc[0]
                diff.append(dict(comparison=tag,outcome=y,path=path,delta_beta=p2-p1,CI_low=lo,CI_high=hi))
    # Compare the two indirect estimates within and between independent samples.
    draws = bootstrap[4][:,2:4,0] - bootstrap[2][:,2:4,0]
    contrasts = []
    for label, weights in [('Support',[1,0]),('Resilience',[0,1]),('Support minus resilience',[1,-1])]:
        def estimate(study):
            subset = md[(md.study==study)&(md.outcome=='Well')].set_index('path')
            return subset.loc[['ind_PSS','ind_RS'],'beta'].to_numpy() @ weights
        lo, hi = np.percentile(draws @ weights,[2.5,97.5])
        contrasts.append(dict(path=label,GD22=estimate(2),GD24=estimate(4),
                              difference=estimate(4)-estimate(2),low=lo,high=hi))
    pd.DataFrame(contrasts).to_csv(OUT/'survey_year_path_contrast.csv',index=False)
    pd.DataFrame(diff).to_csv(OUT/'indirect_differences.csv',index=False)

    d=data[3].copy()
    for c in ['IC','Age']+CORE+['PSS','RS']:d[c+'_z']=z(d[c])
    d['High']=(d.Sever>5).astype(int)
    rows=[dict(outcome=y,**term(fit(d,y+'_z','IC_z * High + Age_z + C(Gen)',False),'IC_z:High')) for y in CORE+['PSS','RS']]
    tab=pd.DataFrame(rows)
    tab['q_primary6']=multipletests(tab.p,method='fdr_bh')[1]
    tab.to_csv(OUT/'primary_study3.csv',index=False)
    interactions(data)

def interactions(data):
 O=OUT
 frames=[]
 for s in [1,2]:
  d=data[s].copy();d['Region']=s-1;frames.append(d)
 d=pd.concat(frames,ignore_index=True);rows=[]
 for y in CORE:
  m=fit(d,y,'IC * Region + Age + C(Gen)',False)
  rows.append(dict(outcome=y,**term(m,'IC:Region')))
 region=pd.DataFrame(rows);ix=region.outcome.isin(CORE)
 region.loc[ix,'q_primary4']=multipletests(region.loc[ix,'p'],method='fdr_bh')[1]
 region.to_csv(O/'primary_regional.csv',index=False)
 d=data[3].copy()
 for c in ['IC','Age','Sever']+CORE+['PSS','RS']:d[c+'_z']=z(d[c])
 d['High']=(d.Sever>d.Sever.median()).astype(int)
 m=fit(d,'ULS_z','IC_z * High + Age_z + C(Gen)',False)
 simple=[];pred=[]
 for group in [0,1]:
  t=m.t_test('IC_z = 0' if group==0 else 'IC_z + IC_z:High = 0');ci=t.conf_int()[0]
  simple.append(dict(group=group,n=int((d.High==group).sum()),B=float(np.asarray(t.effect).item()),CI_low=ci[0],CI_high=ci[1],p=float(np.asarray(t.pvalue).item())))
  grid=pd.DataFrame({'IC_z':np.linspace(-2,2,81),'High':group,'Age_z':0,'Gen':2})
  pr=m.get_prediction(grid).summary_frame()
  for i in range(len(grid)):pred.append(dict(group=group,IC_z=grid.IC_z.iloc[i],mean=pr['mean'].iloc[i],lo=pr.mean_ci_lower.iloc[i],hi=pr.mean_ci_upper.iloc[i]))
 pd.DataFrame(simple).to_csv(O/'primary_study3_slopes.csv',index=False)
 pd.DataFrame(pred).to_csv(O/'figure4_predictions.csv',index=False)
 frames=[]
 for s in [2,4]:
  d=data[s].copy()
  assert s!=2 or d.Age.between(18,80).all()
  d['SurveyYear']=int(s==4)
  for c in ['IC','Age','Well','PSS','RS']:d[c]=z(d[c])
  frames.append(d)
 d=pd.concat(frames,ignore_index=True);rows=[];slopes=[]
 for y in ['Well','PSS','RS']:
  m=fit(d,y,'IC * SurveyYear + Age + C(Gen)',False)
  rows.append(dict(outcome=y,n_2022=len(frames[0]),n_2024=len(frames[1]),**term(m,'IC:SurveyYear')))
  for group in [0,1]:
   t=m.t_test('IC = 0' if group==0 else 'IC + IC:SurveyYear = 0');ci=t.conf_int()[0]
   slopes.append(dict(outcome=y,survey_year=group,B=float(np.asarray(t.effect).item()),CI_low=ci[0],CI_high=ci[1],p=float(np.asarray(t.pvalue).item())))
 survey_year=pd.DataFrame(rows);survey_year['q']=multipletests(survey_year.p,method='fdr_bh')[1];survey_year.to_csv(O/'primary_survey_year.csv',index=False)
 slopes=pd.DataFrame(slopes);slopes.to_csv(O/'primary_survey_year_slopes.csv',index=False)

if __name__=='__main__':main()
