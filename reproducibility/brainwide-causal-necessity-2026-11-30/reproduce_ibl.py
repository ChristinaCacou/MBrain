"""Reproduce new IBL summary-level analyses. No historical PUI pipeline included.
Usage: python reproduce_ibl.py [optional original region_info.csv]
Bundled extract uses the exact two-decimal score fields read from the pinned source;
independent acquisition: https://github.com/int-brain-lab/paper-brain-wide-map/blob/118fc36cb3602934466ad2c6087c2b3b441f9f1f/brainwidemap/meta/region_info.csv
Source Git blob SHA: cfe0bde94843a03bccf4e3a4bc31903fa62c75a1.
"""
import sys, json, itertools
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr, binomtest
from sklearn.metrics import roc_auc_score
P=Path(__file__).resolve().parent
scores=['stim_dec','choice_dec','fback_dec','speed_dec']; flags=[s+'_sig' for s in scores]
if len(sys.argv)>1:
    d=pd.read_csv(sys.argv[1])[['Beryl','Cosmos']+scores+flags].dropna().reset_index(drop=True)
else:
    rows=[]
    for l in (P/'region_extract.txt').read_text().splitlines():
        g,rec=l.split(' ',1)
        for t in rec.split(';'):
            name,v=t.split(':'); *v,b=v.split(','); rows.append([name.replace('_',' '),g,*[int(x)/100 for x in v],*map(int,b)])
    d=pd.DataFrame(rows,columns=['Beryl','Cosmos']+scores+flags)
assert len(d)==201 and d[flags].sum().tolist()==[40,172,198,163]
assert d.Beryl.is_unique

def pca(d, balanced=False):
    X=d[scores].to_numpy(); w=(1/d.groupby('Cosmos')['Beryl'].transform('size')).to_numpy() if balanced else np.ones(len(d));w=w/w.sum()
    m=w@X;sd=np.sqrt(w@((X-m)**2)); Z=(X-m)/sd; C=Z.T@(Z*w[:,None]);v,U=np.linalg.eigh(C);v=v[::-1];U=U[:,::-1];U[:,0]*=np.sign(U[:,0].sum());U[:,1]*=np.sign(U[0,1]);return v/v.sum(),U,Z@U
v,U,pc=pca(d);vb,Ub,_=pca(d,True)
assert np.allclose(v[:2],[.599049610618595,.2132592457821263],atol=1e-10)
assert np.allclose(vb[:2],[.6486266765121279,.20038341121965556],atol=1e-10)
counts=d.groupby('Cosmos',sort=False)[flags].sum();n=d.groupby('Cosmos',sort=False).size();macro=counts.div(n,axis=0)
loo=[]
for g in n.index:
    sub=d[d.Cosmos!=g]; vv,_,_=pca(sub); s=sub[flags].mean().to_numpy();loo.append([g,*s,*list(s[1:]-s[0]),*vv[:2]])
loo=pd.DataFrame(loo,columns=['omitted','stim','choice','feedback','speed','choice_minus_stim','feedback_minus_stim','speed_minus_stim','pc1','pc2'])
# Four labels based on published qualitative visual-decision contrast, not a new independent trial-level test.
d['pc2']=pc[:,1]; mappings={'VISp':['VISp'],'MOs':['MOs'],'MOp':['MOp'],'SSp':d[d.Beryl.str.startswith('SSp-')].Beryl.tolist()}; b=[]
for r,ids in mappings.items():
    a=d[d.Beryl.isin(ids)];b.append([r,int(r in ('VISp','MOs')),';'.join(ids),a.stim_dec.mean(),a.pc2.mean()])
b=pd.DataFrame(b,columns=['region','published_label','mapping','stim_dec','pc2']); auc={s:roc_auc_score(b.published_label,b[s]) for s in ['stim_dec','pc2']}
pairs=[]
for a,c in itertools.combinations(flags,2):
    x=int(((d[a]==1)&(d[c]==0)).sum());y=int(((d[a]==0)&(d[c]==1)).sum());pairs.append([a,c,x,y,binomtest(x,x+y,.5).pvalue if x+y else 1.])
res={'region_count':len(d),'counts':d[flags].sum().tolist(),'macro_equal_mean':macro.mean().tolist(),'pc_variance':v.tolist(),'pc_loadings':U.tolist(),'macro_equal_pc_variance':vb.tolist(),'macro_equal_pc_loadings':Ub.tolist(),'four_label_auc':auc,'spearman':d[scores].corr(method='spearman').to_dict()}
(P/'ibl_results.json').write_text(json.dumps(res,indent=2));d.to_csv(P/'ibl_201_region_extract.csv',index=False);counts.assign(n=n).to_csv(P/'macro_counts.csv');loo.to_csv(P/'leave_macro_out.csv',index=False);b.to_csv(P/'four_label_check.csv',index=False);pd.DataFrame(pairs,columns=['a','b','a_only','b_only','p']).to_csv(P/'paired_checks.csv',index=False)
print(json.dumps(res,indent=2));print(b.to_string(index=False));print(loo.iloc[:,5:].agg(['min','max']))
