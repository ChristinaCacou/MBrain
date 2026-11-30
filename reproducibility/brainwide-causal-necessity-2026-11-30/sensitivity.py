"""Post hoc four-label sensitivity: all label permutations, seven single-SSp alternatives, and all source decoder baselines."""
from pathlib import Path
import itertools,json
import pandas as pd,numpy as np
from sklearn.metrics import roc_auc_score
p=Path(__file__).parent
d=pd.read_csv(p/'ibl_201_region_extract.csv'); scores=['stim_dec','choice_dec','fback_dec','speed_dec','pc2']; d=d.set_index('Beryl'); ssp=d.loc[d.index.str.startswith('SSp-')]; rows=[]
y=np.array([1,1,0,0]); ys=[]
for ids in itertools.combinations(range(4),2):
 z=np.zeros(4,int);z[list(ids)]=1;ys.append(z)
for name,ss in [('pooled',ssp[scores].mean()),*[(i,r[scores]) for i,r in ssp.iterrows()]]:
 X=pd.concat([d.loc[['VISp','MOs','MOp'],scores],ss.to_frame().T]); auc={s:roc_auc_score(y,X[s]) for s in scores}; perm={s:[roc_auc_score(z,X[s]) for z in ys] for s in scores}; diff=auc['pc2']-auc['stim_dec']; rows.append({'SSp_mapping':name,**auc,'delta_pc2_stim':diff,'p_pc2_upper':sum(x>=auc['pc2']-1e-12 for x in perm['pc2'])/6,'p_stim_upper':sum(x>=auc['stim_dec']-1e-12 for x in perm['stim_dec'])/6,'p_delta_upper':sum(a-b>=diff-1e-12 for a,b in zip(perm['pc2'],perm['stim_dec']))/6})
r=pd.DataFrame(rows);r.to_csv(p/'four_label_sensitivity.csv',index=False); print(r.to_string(index=False));print('ranges:',r[scores+['delta_pc2_stim']].agg(['min','max']).to_string())
