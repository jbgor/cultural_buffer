"""Build Mplus working files from the processed survey scores."""
from pathlib import Path
import shutil
import pandas as pd
root=Path(__file__).resolve().parents[2]
def prepare():
 work=root/'Output'/'Mplus'
 shutil.copytree(root/'Code'/'Mplus',work,dirs_exist_ok=True)
 for s in range(1,5):
  d=pd.read_csv(root/f'Data/Study{s}/scores.csv')
  assert len(d)==[712,2604,345,335][s-1] and d.notna().all().all()
  for f in (work/f'Mediation/Study{s}').glob('*.inp'):
   a=d[['IC','PSS','RS','Age','Gen',f.stem]].copy()
   for c in a.columns:
    if c!='Gen': a[c]=(a[c]-a[c].mean())/a[c].std(ddof=0)
   a.to_csv(f.with_suffix('.dat'),index=False,header=False,sep=' ')
 assert len(list(work.rglob('*.inp')))==13
if __name__=='__main__':prepare()
