"""Paired adjacent-alpha Monte Carlo contrasts. Conditional denominators may differ."""
import numpy as np
import pandas as pd

def adjacent_contrasts(c,key,B,sizes,alphas,mode='Conditional'):
    raw=pd.read_sql_query('SELECT N,alpha,rep,method,rhat,sup,mean FROM raw WHERE id=? AND rep<=?',c,params=[key,B])
    cv=pd.read_sql_query('SELECT r,sup,mean FROM cv WHERE id=?',c,params=[key]).set_index('r')
    rows=[]
    for (n,method),g in raw.groupby(['N','method']):
        if n not in sizes: continue
        for hi,lo in zip(sorted(alphas,reverse=True),sorted(alphas,reverse=True)[1:]):
            a=g[g.alpha==hi].set_index('rep').sort_index(); b=g[g.alpha==lo].set_index('rep').sort_index()
            if len(a)!=B or len(b)!=B or not a.index.equals(b.index): continue
            for stat in ['sup','mean']:
                vals=[]
                for x in (a,b):
                    rh=x.rhat.to_numpy(); v=x[stat].to_numpy(float); crit=x.rhat.map(cv[stat]).to_numpy(float)
                    good=(rh>0)&np.isfinite(v)&np.isfinite(crit)
                    if np.any((rh>0)&np.isfinite(v)&~np.isfinite(crit)) or (mode=='Unconditional' and np.any((rh>0)&~np.isfinite(v))): break
                    denom=good.astype(float) if mode=='Conditional' else np.ones(B)
                    reject=(good&(v>crit)).astype(float)
                    if denom.mean()==0: break
                    p=reject.mean()/denom.mean(); influence=(reject-p*denom)/denom.mean(); vals.append((p,influence,int(good.sum())))
                if len(vals)!=2: continue
                p1,u1,v1=vals[0]; p2,u2,v2=vals[1]; diff=100*(p2-p1); se=100*np.std(u2-u1,ddof=1)/np.sqrt(B) if B>1 else np.nan
                rows.append(dict(N=int(n),method=method,test=stat,alpha_high=hi,alpha_low=lo,valid_high=v1,valid_low=v2,change_pp=diff,mcse_pp=se,lower_95=diff-1.96*se,upper_95=diff+1.96*se))
    return pd.DataFrame(rows)
