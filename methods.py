"""IID weak factors: Sup-Wald and Mean-Wald, BN ICp1 and Guo ICprop only."""
import os
for v in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[v]=os.environ.get('WF_BLAS_THREADS','1')
import argparse, json, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import eigh
STATS=['Sup_W','Mean_W']

def loadings(n,r,rng,design):
    if design=='gaussian': return rng.normal(.5,1,(n,r))
    L=np.zeros((n,r)); ds=np.geomspace(2,.5,r) if r>1 else [2.]
    for j,ix in enumerate(np.array_split(np.arange(n),r)):
        L[ix,j]=np.sqrt(n*ds[j]/len(ix))
    return L

def pca(X,m):
    t,n=X.shape
    if t<=n:
        ev,u=eigh(X@X.T,subset_by_index=(t-m,t-1),check_finite=False)
        ev=ev[::-1]; u=u[:,::-1]
    else:
        ev,v=eigh(X.T@X,subset_by_index=(n-m,n-1),check_finite=False)
        ev=ev[::-1]; u=(X@v[:,::-1])/np.sqrt(ev)
    return np.sqrt(t)*u,ev

def select(ev,total,n,t,s0=.5,cstar=2):
    k=np.arange(len(ev)+1); v=(total-np.r_[0,np.cumsum(ev)])/(n*t)
    if np.any(v<=0): raise ValueError('Nonpositive residual variance')
    sig=v[-1]; a=(n+t)/(n*t)
    g=(sig*a)**s0*(ev[0]/(n*t))**(1-s0) if ev[0]/ev[-1]>cstar else sig*a*np.log(min(n,t))
    return dict(BN_ICp1=int(np.argmin(np.log(v)+k*a*np.log(1/a))),Guo_IC=int(np.argmin(np.log(v)+k*g/sig)))

def stats(F,trim):
    t,r=F.shape; i,j=np.triu_indices(r); Z=F[:,j]*F[:,i]-(i==j)
    ks=np.arange(int(np.ceil(trim*t-1e-10)),int(np.floor((1-trim)*t+1e-10))+1)
    pi=ks/t; cz=np.cumsum(Z,axis=0)[ks-1]
    a=np.sqrt(t)*(cz/ks[:,None]-(Z.sum(0)-cz)/(t-ks)[:,None])
    gram=Z.T@Z; cg=np.cumsum(Z[:,:,None]*Z[:,None,:],axis=0)[ks-1]
    wmat=cg/ks[:,None,None]/pi[:,None,None]+(gram-cg)/(t-ks)[:,None,None]/(1-pi)[:,None,None]
    try:
        np.linalg.cholesky(wmat)
        w=np.einsum('ij,ij->i',a,np.linalg.solve(wmat,a[...,None])[...,0])
        if not np.all(np.isfinite(w)) or np.min(w)<-1e-8: raise np.linalg.LinAlgError('Invalid Wald path')
        return np.array([w.max(),w.mean()])
    except np.linalg.LinAlgError: return np.full(2,np.nan)

