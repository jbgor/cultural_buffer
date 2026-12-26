"""Generate the five main figures from adult-sample estimates."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from assemble import fit, z, CORE, LABEL

R = Path(__file__).resolve().parents[2]
O = R / 'Output'
F = R / 'Output' / 'figures'
from figure_style import SAMPLE, MARKER, SUPPORT, RESILIENCE, INK, DIRECT
XJ,GZ,ST = SAMPLE[1],SAMPLE[2],SAMPLE[4]
plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 8, 'axes.labelsize': 8,
    'axes.titlesize': 9, 'axes.linewidth': 0.6, 'axes.spines.top': False,
    'axes.spines.right': False, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 3, 'ytick.major.size': 3, 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'savefig.facecolor': 'white', 'figure.facecolor': 'white',
})
D = {s: pd.read_csv(R / 'Data' / f'Study{s}/scores.csv') for s in [1, 2, 3, 4]}
M = pd.read_csv(O / 'mediation.csv')


def save(fig, name):
    fig.savefig(F / (name + '.pdf'), bbox_inches='tight')
    fig.savefig(F / (name + '.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)


def excludes(lo, hi):
    return (lo > 0) or (hi < 0)


def overview():
    fig = plt.figure(figsize=(7.2, 8.46))
    ax = fig.add_axes([0,0,1,1], xlim=(0,520), ylim=(610,0))
    ax.axis('off')
    ink, grey, rule = INK, '#526574', '#C7D3D7'

    def label(x,y,txt,size=10,colour=ink,bold=False,align='center'):
        ax.text(x,y,txt,ha=align,va='center',fontsize=size,color=colour,
                fontweight='bold' if bold else 'normal')

    def heading(y,key,txt):
        label(4,y,key,13,ink,True,'left')
        label(26,y,txt,11,ink,True,'left')

    def path(start,end,direct=False):
        ax.annotate('',xy=end,xytext=start,arrowprops=dict(
            arrowstyle='-|>',mutation_scale=11,shrinkA=0,shrinkB=0,
            lw=.95 if direct else 1.4, color=DIRECT if direct else (SUPPORT if start[1]<97 else RESILIENCE),
            linestyle=(0,(4,3)) if direct else '-'))

    heading(12,'a','Proposed parallel pathways')
    label(57,97,'Collectivism',11.5,ink,True)
    label(463,97,'Mental health',11.5,ink,True)
    label(260,46,'Perceived social support',11,SUPPORT,True)
    label(260,148,'Resilience',11,RESILIENCE,True)
    path((99,89),(187,49))
    path((333,49),(418,89))
    path((99,105),(220,146))
    path((300,146),(418,105))
    path((100,97),(416,97),True)
    label(260,87,'Direct association',9,grey)
    heading(180,'b','Associations of collectivism with support and resilience')
    heading(295,'c','Associations of support and resilience with mental health')
    paths = pd.read_csv(O/'path_coefficients.csv')
    records = []
    groups = [('Collectivism to resource',None,[1,2,3,4]),
              ('Subjective well-being','Well',[1,2,3,4]),
              ('Life satisfaction','LS',[1,2,3]),
              ('Depressive symptoms','SDS',[1,2,3]),
              ('Loneliness','ULS',[1,2,3])]
    samples = {1:'Xinjiang, 2022',2:'Guangdong, 2022',3:'Guangdong, 2023',4:'Guangdong, 2024'}
    centres = [218,409]
    for y,titles in [(202,['Collectivism → Support','Collectivism → Resilience']),
                     (316,['Support → Outcome','Resilience → Outcome'])]:
        label(8,y,'Sample' if y==202 else 'Outcome and sample',9.5,ink,True,'left')
        for x,title in zip(centres,titles):
            label(x,y,title,9.5,SUPPORT if x==centres[0] else RESILIENCE,True)
            label(x+83,y,'β',9,ink,True)
            for tick in [-.5,0,.5]:
                xx=x+118*tick
                ax.plot([xx,xx],[y+10,265 if y==202 else 582],lw=.8 if tick==0 else .45,
                        color='#8E9FA9' if tick==0 else '#DFE6E9',zorder=0)
                label(xx,274 if y==202 else 592,str(tick).replace('-','−'),8.5,grey)
    y=212
    for title,outcome,studies in groups:
        if outcome=='Well':y=326
        ax.plot([6,514],[y,y],lw=.6,color=rule)
        if outcome:
            label(8,y+9,title,9.2,ink,True,'left')
            y+=22
        else:y+=9
        for study in studies:
            label(18 if outcome else 8,y,samples[study],8.7,grey,False,'left')
            for j,resource in enumerate(['PSS','RS']):
                a = outcome is None
                predictor,target = ('IC',resource) if a else (resource,outcome)
                code = 'a' if a else 'b_'+resource
                r, = paths[(paths.study==study)&(paths.outcome==target)&(paths.path==code)].itertuples()
                scale = D[study][predictor].std()/D[study][target].std()
                b,lo,hi = np.array([r.B,r.CI_low,r.CI_high])*scale
                records.append(dict(study=study,predictor=predictor,outcome=target,
                                    n=r.n,beta=b,low=lo,high=hi))
                if not a:
                    first = next(t['beta'] for t in records if t['study']==study and
                                 t['predictor']=='IC' and t['outcome']==resource)
                    expected = M[(M.study==study)&(M.outcome==target)&(M.path=='ind_'+resource)].beta.item()
                    assert np.isclose(first*b,expected,atol=1e-8)
                x = centres[j]
                colour = SUPPORT if resource == 'PSS' else RESILIENCE
                ax.plot([x+118*lo,x+118*hi],[y,y],color=colour,lw=1.15)
                ax.plot(x+118*b,y,marker=MARKER[study],ms=5,
                        color=colour,mfc=colour if excludes(lo,hi) else 'white')
                label(x+92,y,f'{b:.3f}'.replace('-','−'),8.4,ink,False,'right')
            y += 12.3
        y += 2
    pd.DataFrame(records).to_csv(O/'figure1_component_paths.csv',index=False)
    save(fig, 'figure1_framework')
    (O / 'figure1_design_source.json').write_text(json.dumps({
        'samples': {s: len(d) for s, d in D.items()},
        'total_independent_records': 3996,
        'reused_guangdong_2022_n': 2604,
        'component_paths': 'figure1_component_paths.csv',
        'model': 'IC -> perceived support and resilience -> mental health, plus a direct association',
    }, indent=2), encoding='utf-8')



def sources():
    M[M.study.isin([1,2,3]) & M.outcome.isin(CORE) & (M.path!='ind_total')].to_csv(O/'figure2_paths_source_data.csv',index=False)
    frames = []
    for s in [1, 2]:
        d = D[s].copy()
        d['Region'] = s - 1
        frames.append(d)
    d = pd.concat(frames, ignore_index=True)
    reg = pd.read_csv(O / 'primary_regional.csv')
    diff = pd.read_csv(O / 'indirect_differences.csv')
    diff = diff[(diff.comparison == 'Guangdong_minus_Xinjiang') & (diff.path.isin(['ind_PSS', 'ind_RS']))]
    diff=diff[diff.outcome.isin(CORE)].copy()
    diff['scale']='standardized'
    diff['contrast']='Guangdong minus Xinjiang'
    diff[['outcome','path','delta_beta','CI_low','CI_high','scale','contrast']].to_csv(O/'figure3_regions_indirect_source.csv',index=False)
    pred_rows=[]
    for y in CORE:
        m = fit(d, y, 'IC * Region + Age + C(Gen)', False)
        for s, color, name in [(1, XJ, 'Xinjiang'), (2, GZ, 'Guangdong')]:
            x = np.linspace(D[s].IC.quantile(.01), D[s].IC.quantile(.99), 70)
            grid = pd.DataFrame({'IC': x, 'Region': s - 1, 'Age': d.Age.mean(), 'Gen': 2})
            pr = m.get_prediction(grid).summary_frame()
            for k in range(len(x)):
                pred_rows.append(dict(outcome=y, study=s, IC=x[k], predicted=pr['mean'].iloc[k],
                                      CI_low=pr.mean_ci_lower.iloc[k], CI_high=pr.mean_ci_upper.iloc[k],
                                      age_fixed=d.Age.mean(), Gen=2))
    pd.DataFrame(pred_rows).to_csv(O / 'figure3_regions_predictions.csv', index=False)
    counts=D[3].Sever.value_counts().sort_index()
    s=pd.read_csv(O/'primary_study3.csv')
    s=s[s.outcome.isin(CORE+['PSS','RS'])]
    counts.rename_axis('Sever').reset_index(name='n').to_csv(O / 'figure4_impact_distribution.csv', index=False)
    s.to_csv(O / 'figure4_impact_interactions.csv', index=False)
    frames = []
    for s in [2, 4]:
        part = D[s].copy()
        part['SurveyYear'] = int(s == 4)
        for c in ['IC', 'Age', 'Well', 'PSS', 'RS']:
            part[c] = z(part[c])
        frames.append(part)
    d = pd.concat(frames, ignore_index=True)
    inter = pd.read_csv(O / 'primary_survey_year.csv')
    pred_rows = []
    panels = [('Well', 'b', 'Subjective well-being'), ('PSS', 'c', 'Perceived support'), ('RS', 'd', 'Resilience')]
    for j, (y, letter, title) in enumerate(panels):
        m = fit(d, y, 'IC * SurveyYear + Age + C(Gen)', False)
        for s, g, color, name in [(2, 0, GZ, 'Guangdong, 2022'), (4, 1, ST, 'Guangdong, 2024')]:
            grid = pd.DataFrame({'IC': np.linspace(-2, 2, 81), 'SurveyYear': g, 'Age': 0, 'Gen': 2})
            pr = m.get_prediction(grid).summary_frame()
            for k in range(len(grid)):
                pred_rows.append(dict(outcome=y, survey_year=g, IC_z=grid.IC.iloc[k], mean=pr['mean'].iloc[k],
                                      CI_low=pr.mean_ci_lower.iloc[k], CI_high=pr.mean_ci_upper.iloc[k]))
    pd.DataFrame(pred_rows).to_csv(O / 'figure5_stage_predictions.csv', index=False)
    p = pd.read_csv(O / 'path_coefficients.csv')
    p[p.study == 4].to_csv(O / 'figure5_path_coefficients.csv', index=False)

if __name__=='__main__':
    F.mkdir(exist_ok=True)
    overview()
    sources()
    import comparison_figures
