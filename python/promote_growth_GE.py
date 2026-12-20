"""Promote growth-rate grammar outputs to the canonical GE result files; preserve old lag-GE files."""
from pathlib import Path
import argparse, os, shutil,numpy as np,pandas as pd
from scipy import stats
ap=argparse.ArgumentParser();ap.add_argument('--data',default=os.getenv('GE_DATA','data/history.xlsx'));ap.add_argument('--outputs',default=os.getenv('GE_OUTPUT_DIR','outputs'));a=ap.parse_args()
R=Path(a.outputs);R.mkdir(parents=True,exist_ok=True);BK=R/'lag_GE_archive';BK.mkdir(exist_ok=True)
for n in ['rolling_forecasts.csv','metrics_summary.csv','scenario2_horizon_below1.csv','dm_tests.csv','longterm_GE_runs.csv']:
 p=R/n;q=BK/n
 if p.exists() and not q.exists():shutil.copy2(p,q)
old=pd.read_csv(BK/'rolling_forecasts.csv'); alt=pd.read_csv(R/'rolling_forecasts_altgrammars.csv')
g=alt[alt.grammar=='Growth'].copy();g['model']='GE';g=g.drop(columns=['grammar']);g['err']=g.actual-g.forecast
# preserve same columns/order and baselines
rf=pd.concat([g[old.columns],old[old.model!='GE']],ignore_index=True).sort_values(['series','origin','model','run','h'])
rf.to_csv(R/'rolling_forecasts.csv',index=False)
hist=pd.read_excel(a.data).iloc[:,:5];hist.columns=['Year','Household','Industry','Commercial-Public','Total'];SER=list(hist.columns[1:])
scale={s:np.mean(np.abs(np.diff(hist.loc[hist.Year<=2010,s]))) for s in SER}
def met(a,f,s):
 e=a-f;return dict(MAE=np.mean(abs(e)),RMSE=np.sqrt(np.mean(e**2)),MAPE=100*np.mean(abs(e)/a),sMAPE=100*np.mean(2*abs(e)/(abs(a)+abs(f))),MASE=np.mean(abs(e))/scale[s])
rows=[]
scens=[('S1 one-step 2006-2020',lambda d:d[(d.h==1)&(d.year>=2006)]),('S1 one-step excl 2020',lambda d:d[(d.h==1)&d.year.between(2006,2019)]),('S3 origin 2010 h1-10',lambda d:d[d.origin==2010])]
for sn,sel in scens:
 for s in SER:
  for m,z in sel(rf[rf.series==s]).groupby('model'):
   if m=='GE':
    pp=[met(x.actual.values,x.forecast.values,s) for _,x in z.groupby('run')];v={k:np.mean([p[k] for p in pp]) for k in pp[0]};sd=np.std([p['MAPE'] for p in pp],ddof=1)
   else:v=met(z.actual.values,z.forecast.values,s);sd=0
   rows.append(dict(scenario=sn,series=s,model=m,**v,SD_MAPE=sd))
pd.DataFrame(rows).to_csv(R/'metrics_summary.csv',index=False)
# Scenario 2 and 10-year per run
def below(x):
 x=x.sort_values('h');q=np.where(x.ape.values>=1)[0];return len(x) if len(q)==0 else int(q[0])
s2=[]
for (s,run),x in g[g.origin==2010].groupby(['series','run']):s2.append(dict(series=s,model='GE',run=run,horizon_below1=below(x),MAPE10=x.ape.mean()))
pd.DataFrame(s2).to_csv(R/'scenario2_horizon_below1.csv',index=False)
# DM growth ensemble against baselines
def dmtest(e1,e2,h=1):
 d=e1**2-e2**2;n=len(d);db=d.mean();gam=[np.sum((d[k:]-db)*(d[:n-k]-db))/n for k in range(h)];v=(gam[0]+2*sum(gam[1:]))/n;st=db/np.sqrt(v);st*=np.sqrt((n+1-2*h+h*(h-1)/n)/n);return st,2*stats.t.cdf(-abs(st),n-1)
dr=[]
for s in SER:
 z=g[(g.series==s)&(g.h==1)&(g.year>=2006)].groupby(['year','actual'],as_index=False).forecast.median().sort_values('year');e1=(z.actual-z.forecast).values
 for m in ['Naive','Drift','ETS','ARIMA','LinearTrend']:
  b=old[(old.series==s)&(old.model==m)&(old.h==1)&(old.year>=2006)].set_index('year').loc[z.year];st,p=dmtest(e1,(b.actual-b.forecast).values);dr.append(dict(series=s,vs=m,DM=st,p=p))
pd.DataFrame(dr).to_csv(R/'dm_tests.csv',index=False)
# Long-term growth runs canonical
lt=pd.read_csv(R/'longterm_GE_altgrammars_bootstrap.csv');lt=lt[lt.grammar=='Growth'][['run','year','forecast','expr']]
lt.to_csv(R/'longterm_GE_runs.csv',index=False)
print('Promoted growth-rate GE:',len(g),'forecast rows;',len(lt),'long-term rows')
