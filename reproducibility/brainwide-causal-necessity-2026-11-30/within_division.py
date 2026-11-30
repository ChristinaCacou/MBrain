"""Descriptive decomposition of regional score covariance; not animal-level inference.
Total standardized covariance = within-division + between-division covariance.
Rank PCA sensitivity and within-division restandardized PCA.
"""
from pathlib import Path
import json
import pandas as pd
import numpy as np
from scipy.stats import rankdata, norm
p=Path(__file__).resolve().parent
s=['stim_dec','choice_dec','fback_dec','speed_dec']
d=pd.read_csv(p/'ibl_201_region_extract.csv'); X=d[s].to_numpy(); n=len(X)
Z=(X-X.mean(0))/X.std(0); g=d.Cosmos.to_numpy(); groupmean=np.vstack([Z[g==a].mean(0) for a in g]); W=Z-groupmean
T=Z.T@Z/n; C=W.T@W/n; B=groupmean.T@groupmean/n
assert np.allclose(T,C+B,atol=1e-12)
def eig(c):
 v,u=np.linalg.eigh(c); v=v[::-1];u=u[:,::-1];u[:,0]*=np.sign(u[:,0].sum());u[:,1]*=np.sign(u[0,1]);return v/v.sum(),u
v,u=eig(T);vw,uw=eig(C);sd=W.std(0); vr,ur=eig((W/sd).T@(W/sd)/n)
R=np.apply_along_axis(rankdata,0,X);R=(R-R.mean(0))/R.std(0);vk,uk=eig(R.T@R/n)
# Axis-specific decomposition along original globally fitted loadings, no refitting.
fraction=np.diag(u.T@C@u)/np.diag(u.T@T@u)
res={'within_fraction_total_variance':float(np.trace(C)/np.trace(T)),'within_fraction_original_pc':fraction.tolist(),'within_fraction_by_variable':np.diag(C).tolist(),'within_global_scale_variance':vw.tolist(),'within_global_scale_loadings':uw.tolist(),'within_restandardized_variance':vr.tolist(),'within_restandardized_loadings':ur.tolist(),'rank_pca_variance':vk.tolist(),'rank_pca_loadings':uk.tolist(),'within_restandardized_axis_cosine':np.diag(u.T@ur).tolist(),'rank_axis_cosine':np.diag(u.T@uk).tolist(),'redundancy_delta_check':{str(k):float(norm.cdf(np.sqrt(k)/2)-norm.cdf(np.sqrt(k-1)/2)) for k in [2,16,64]}}
(p/'within_division.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
