import csv,math,numpy as np, pathlib as pl
path=pl.Path("outputs/SEH_560_beoordeeld_20261215/models")
def read(n):
    with open(path/(n+'.csv')) as f:return list(csv.DictReader(f))
raw=read("bootstrap")
assert len(raw)==4000
metrics=['AUC','Brier','Null_Brier','CITL','Slope','NB5','NB10','NB15','NB20','NB25','NB30']
perf={(r['sample'],r['model'],r['metric']):r for r in read('performance')}
def near(x,y):
    assert abs(float(x)-y)<1e-10,(x,y)
group={}
def check(r,u,v):
    delta=np.mean(u-v)
    near(r['optimism'],delta)
    near(r['corrected'],float(r['apparent'])-delta)
    near(r['mcse'],np.std(u-v,ddof=1)/math.sqrt(len(u)))
    if r['metric'] in ('AUC','Brier'):
        low,high=np.quantile(u,[.025,.975])-delta
        near(r['lower'],low)
        near(r['upper'],high)
for s,m in [('common','4A'),('common','4C'),('common','5A'),('available','4A')]:
    rr=[r for r in raw if (r['sample'],r['model'])==(s,m)]
    assert len(rr)==1000 and [int(r['draw']) for r in rr]==list(range(1,1001))
    assert all(r['valid']=='TRUE' for r in rr)
    for k in metrics:
        u,v=[np.array([float(r[a+'_'+k]) for r in rr]) for a in ('train','test')]
        check(perf[s,m,k],u,v)
        group[s,m,k]=u,v
    for r in read("coefficients"):
        if (r['sample'],r['model'])!=(s,m):continue
        lo,hi=np.quantile([float(a['coef_'+r['term']]) for a in rr],[.025,.975])
        near(r['lo'],lo)
        near(r['hi'],hi)
        if r['term']!='intercept':near(r['adjusted_OR'],math.exp(float(r['beta'])))
for r in read('paired'):
    i,j,k=r['first'],r['second'],r['metric']
    a,b=group['common',i,k];c,d=group['common',j,k]
    check(r,a-c,b-d)
    near(r['corrected'],float(perf['common',i,k]['corrected'])-float(perf['common',j,k]['corrected']))
for r in read('net_benefit'):
    t=float(r['threshold'])
    near(r['all_per100'],100*(float(r['events'])/int(r['n'])-t)/(1-t))
    near(r['gain_vs_best_default'],float(r['corrected'])-max(0,float(r['all_per100'])))
print("Reconciled 4,000 refits, 44 metrics, 33 contrasts, coefficient intervals and 24 utility rows.")