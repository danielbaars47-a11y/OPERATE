"""Verify Step 5 aggregate tables. Run from OPERATE or alongside the CSVs."""
from pathlib import Path
import numpy as np
import csv
root=Path("outputs/SEH_560_beoordeeld_20261215/models") if not Path("s5_counts.csv").exists() else Path(".")
def read(name):
    with open(root/("s5_"+name+".csv")) as f:return list(csv.DictReader(f))
def index(r):return (r["sample"],r["model"],float(r["threshold"]))
def xnum(v):return float(v or "nan")
def same(x,y):np.testing.assert_allclose(x,y,atol=2e-10,equal_nan=True)
def verify(r):
    a,b,c,d=[int(r[k]) for k in ("TP","FP","TN","FN")]
    t=float(r["threshold"])
    assert a+d==int(r["cases"]) and b+c==int(r["controls"]) and a+b==int(r["flagged"])
    vals=[a/(a+d),c/(b+c),a/(a+b) if a+b else np.nan,c/(c+d) if c+d else np.nan,100*(a-b*t/(1-t))/(a+b+c+d)]
    same([xnum(r[k]) for k in metrics],vals)
metrics=["sensitivity","specificity","PPV","NPV","NB100"]
counts=read("counts")
assert len(counts)==48
for r in counts:verify(r)
raw=read("replicates")
assert len(raw)==24000
keys=set(map(index,counts))
assert len(keys)==24
by={k:[] for k in keys}
for r in raw:by[index(r)].append(r)
values={}
for key,rows in by.items():
    assert [int(r['draw']) for r in rows]==list(range(1,1001))
    for group in ["train_","test_"]:
        def col(name):return np.array([xnum(r[group+name]) for r in rows])
        tp,tn,fp,fn=map(col,("TP","TN","FP","FN"))
        with np.errstate(divide='ignore',invalid='ignore'):
            v=[tp/(tp+fn),tn/(tn+fp),tp/(tp+fp),tn/(tn+fn),100*(tp-fp*key[-1]/(1-key[-1]))/(tp+fp+tn+fn)]
        for k,calc in zip(metrics,v):
            same(col(k),calc)
            values[key,group,k]=calc
def check(r,keys):
    m=r['metric']
    def get(group):
        v=values[keys[0],group,m]
        if len(keys)==2:v=v-values[keys[1],group,m]
        return v
    train,test=get("train_"),get("test_")
    ok=np.isfinite(train)&np.isfinite(test)
    assert sum(ok)==int(r["valid"])
    if r["corrected"]:
        op=np.mean(train[ok]-test[ok])
        same(float(r["apparent"])-op,float(r["corrected"]))
        if r["lower"]:
            q=np.quantile(train[ok],[.025,.975])-op
            if m!="NB100":q=np.clip(q,-1 if len(keys)==2 else 0,1)
            same(q,[float(r["lower"]),float(r["upper"])])
for r in read('corrected'):check(r,[index(r)])
for r in read('paired'):check(r,[("common",m,float(r['threshold'])) for m in ['4C','4A']])
for r in read('discordance'):
    for m in ["4A","4C"]:
        row=next(x for x in counts if x['sample']=='common' and x['method']=='OOB_mean' and x['model']==m and x['threshold']==r['threshold'])
        assert int(row['TP' if r['outcome']=='1' else 'FP'])==int(r['both_flag'])+int(r['only_'+m])
print('All 48 count rows, 24000 draw-threshold rows, corrected and paired summaries and paired flag counts reconciled.')
