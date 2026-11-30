from pathlib import Path
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
import pandas as pd, numpy as np, json
from scipy.stats import norm, binomtest
from statsmodels.stats.proportion import proportion_confint
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
D=pd.read_csv(P/'ibl_201_region_extract.csv'); R=json.loads((P/'ibl_results.json').read_text()); B=pd.read_csv(P/'four_label_check.csv'); M=pd.read_csv(P/'macro_counts.csv'); pairs=pd.read_csv(P/'paired_checks.csv'); pairs['BH_q']=multipletests(pairs.p,method='fdr_bh')[1]; pairs.to_csv(P/'paired_checks.csv',index=False)
fig=P/'Figures';fig.mkdir(exist_ok=True); plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':180,'savefig.dpi':300,'font.family':'DejaVu Sans'}); names=['Stimulus','Choice','Feedback','Wheel speed']; colors=['#3B6FA1','#379D90','#B97545','#8771A8']; fs=[s+'_sig' for s in ['stim_dec','choice_dec','fback_dec','speed_dec']]
def save(f,n): f.tight_layout();f.savefig(fig/f'Figure_{n}.png',bbox_inches='tight');plt.close(f)
n=len(D); c=np.array(R['counts']); low,high=proportion_confint(c,n,method='wilson'); f,a=plt.subplots(figsize=(6.4,3.5));a.bar(names,c/n,color=colors,yerr=np.array([c/n-low,high-c/n]),capsize=4);a.set_ylim(0,1.12);a.set_ylabel('Fraction of regions');a.bar_label(a.containers[-1],labels=[f'{x}/{n}' for x in c],padding=5);save(f,1)
C=D[['stim_dec','choice_dec','fback_dec','speed_dec']].corr(method='spearman');f,a=plt.subplots(figsize=(5.3,4.4));im=a.imshow(C,vmin=0,vmax=1,cmap='Blues');a.set_xticks(range(4),names,rotation=25,ha='right');a.set_yticks(range(4),names);[a.text(j,i,f'{C.iloc[i,j]:.2f}',ha='center',va='center',color='white' if C.iloc[i,j]>.65 else '#222') for i in range(4) for j in range(4)];f.colorbar(im,ax=a,label='Spearman ρ');save(f,2)
U=np.array(R['pc_loadings']);Ub=np.array(R['macro_equal_pc_loadings']);f,axs=plt.subplots(1,2,figsize=(8.1,3.5),sharey=True);x=np.arange(4)
for j,a in enumerate(axs):a.bar(x-.18,U[:,j],.36,label='Region weighted',color='#3B6FA1');a.bar(x+.18,Ub[:,j],.36,label='Equal macrostructure',color='#D19A51');a.axhline(0,color='black',lw=.7);a.set_xticks(x,names,rotation=30,ha='right');a.set_title(f'PC{j+1} ({100*R["pc_variance"][j]:.1f}% / {100*R["macro_equal_pc_variance"][j]:.1f}%)');a.set_ylim(-.7,1)
axs[0].set_ylabel('Loading');axs[1].legend(frameon=False,fontsize=8);save(f,3)
X=D[['stim_dec','choice_dec','fback_dec','speed_dec']].to_numpy();Z=(X-X.mean(0))/X.std(0); pc=Z@U;f,a=plt.subplots(figsize=(6.5,4.6));
for g,part in D.groupby('Cosmos',sort=False):a.scatter(pc[part.index,0],pc[part.index,1],s=20,alpha=.8,label=g)
a.set_xlabel('PC1');a.set_ylabel('PC2');a.legend(ncol=2,fontsize=7,frameon=False);save(f,4)
f,a=plt.subplots(figsize=(7,4.7));mat=M[fs].to_numpy()/M.n.to_numpy()[:,None];im=a.imshow(mat,vmin=0,vmax=1,cmap='Blues',aspect='auto');a.set_yticks(range(len(M)),[f'{g} (n={n})' for g,n in zip(M.Cosmos,M.n)]);a.set_xticks(range(4),names);[a.text(j,i,f'{100*mat[i,j]:.0f}%',ha='center',va='center',color='white' if mat[i,j]>.65 else '#222') for i in range(len(M)) for j in range(4)];f.colorbar(im,ax=a,label='Fraction significant');save(f,5)
k=np.arange(1,65);ac=norm.cdf(np.sqrt(k)/2);delta=ac-norm.cdf(np.sqrt(k-1)/2);f,axs=plt.subplots(1,2,figsize=(8,3.3));axs[0].plot(k,ac,label='Aggregate accuracy',color=colors[1]);axs[0].axhline(norm.cdf(np.sqrt(2)/2),ls='--',label='Single-channel AUC',color=colors[0]);axs[0].set_xlabel('Number of channels');axs[0].set_ylabel('Metric');axs[0].legend(frameon=False,fontsize=8);axs[1].semilogy(k,delta,color=colors[2]);axs[1].set_xlabel('Number of channels');axs[1].set_ylabel('Accuracy loss after removal');save(f,6)
f,axs=plt.subplots(1,2,figsize=(7.3,3.4));a=axs[0];a.bar(np.arange(4)-.17,c/n,.34,color='#3B6FA1',label='Region weighted');a.bar(np.arange(4)+.17,R['macro_equal_mean'],.34,color='#D19A51',label='Equal macrostructure');a.set_xticks(range(4),names,rotation=30,ha='right');a.set_ylim(0,1.1);a.set_ylabel('Fraction significant');a.legend(frameon=False,fontsize=7);a=axs[1];a.bar(['Stimulus','PC2'],[R['four_label_auc'][s] for s in ['stim_dec','pc2']],color=['#3B6FA1','#D19A51']);a.set_ylim(0,1.1);a.axhline(.5,ls='--',color='gray');a.set_ylabel('AUROC (4 historical labels)');save(f,7)
