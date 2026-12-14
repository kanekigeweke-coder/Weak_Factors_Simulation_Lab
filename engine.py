"""Persistent Monte Carlo runner. Run from any directory; data live beside this file."""
from methods import pca, select, stats, loadings, STATS
import argparse, hashlib, json, math, sqlite3, time, os
from pathlib import Path
import numpy as np
import pandas as pd
from filelock import FileLock
ROOT=Path(__file__).resolve().parent
DB=Path(os.environ.get('WF_DATA_DIR',str(ROOT/'data')))/'results.sqlite3'
SIZES=[50,100,150,200,250,300,450,500]
ALPHAS=[1.,.9,.8,.7,.6,.5,.4]
METHODS=['BN_ICp1','Guo_IC']
DEFAULT=dict(version='iid-fresh-v2',r=3,rmax=8,seed=2015,trim=.15,kappa=math.sqrt(3.75),s0=.5,cstar=2.,cv_seed=92741,cv_draws=30000,cv_grid=2000,level=.05)

def power_config(dgp, strength=None):
    if dgp not in ("A1", "A3"): raise ValueError("Unknown power DGP")
    b=float(strength if strength is not None else 1.) if dgp=="A1" else 1.
    c2=float(strength if strength is not None else .75) if dgp=="A3" else 1.
    if not (b>0 and 0<=c2<=1 and (dgp!="A3" or c2<1)): raise ValueError("Invalid break strength")
    return {**DEFAULT,"version":"power-v1","dgp":dgp,"b":b,"c2":c2,"kappa":math.sqrt(3*(1+b*b/4)),"target_rank":4 if dgp=="A1" else 3}

def break_signal(F,L,cfg):
    signal=F@L.T
    post=slice(len(F)//2,None)
    if cfg.get("dgp")=="A1": signal[post]-=cfg["b"]*F[post].sum(axis=1)[:,None]
    elif cfg.get("dgp")=="A3": signal[post]*=math.sqrt(cfg["c2"])
    return signal

def connect():
    DB.parent.mkdir(parents=True,exist_ok=True)
    c=sqlite3.connect(DB,timeout=60)
    c.execute('PRAGMA busy_timeout=60000')
    c.execute('PRAGMA journal_mode=WAL')
    c.executescript('''CREATE TABLE IF NOT EXISTS configs(id TEXT PRIMARY KEY, params TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS raw(id TEXT,N INTEGER,T INTEGER,alpha REAL,rep INTEGER,method TEXT,rhat INTEGER,sup REAL,mean REAL,PRIMARY KEY(id,N,T,alpha,rep,method));
    CREATE TABLE IF NOT EXISTS cv(id TEXT,r INTEGER,sup REAL,mean REAL,origin TEXT,PRIMARY KEY(id,r));''')
    return c

def config_id(cfg):
    return hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()[:20]

def register(c,cfg):
    key=config_id(cfg)
    with c: c.execute('INSERT OR IGNORE INTO configs VALUES(?,?)',(key,json.dumps(cfg,sort_keys=True)))
    return key

def validate(cfg,sizes,alphas,reps):
    r,m=cfg['r'],cfg['rmax']; trim=cfg['trim']
    if cfg.get('dgp') in ('A1','A3') and (r!=3 or m<=cfg['target_rank'] or cfg!= {**power_config(cfg['dgp'], cfg['b'] if cfg['dgp']=='A1' else cfg['c2']), **{k:cfg[k] for k in ('rmax','seed','trim','s0','cstar','cv_seed','cv_draws','cv_grid','level')}}): raise ValueError('Inconsistent power configuration')
    if not (1<=r<=m and 0<trim<.5 and 0<cfg['level']<1 and cfg['kappa']>0 and 0<cfg['s0']<1 and cfg['cstar']>1 and cfg['seed']>=0 and cfg['cv_seed']>=0 and cfg['cv_draws']>=100 and cfg['cv_grid']>=100 and reps>=1 and sizes and alphas and all(0<a<=1 for a in alphas) and all(n>max(m,m*(m+1)//2) and math.ceil(trim*n)<=math.floor((1-trim)*n) for n in sizes)):
        raise ValueError('Invalid configuration: require N=T>rmax(rmax+1)/2; positive noise, valid trimming and alpha; CV >=100 draws/grid.')

def critical(r,cfg):
    # Independent reproducible stream by rank; no imported critical values.
    p=r*(r+1)//2; G=cfg['cv_grid']; B=cfg['cv_draws']; trim=cfg['trim']
    rng=np.random.default_rng(np.random.SeedSequence([cfg['cv_seed'],r]))
    ts=np.arange(1,G+1)/G; idx=np.flatnonzero((ts>=trim-1e-12)&(ts<=1-trim+1e-12)); den=ts[idx]*(1-ts[idx]); out=[]
    if not len(idx): raise ValueError('Empty Brownian grid')
    for start in range(0,B,32):
        w=rng.standard_normal((min(32,B-start),G,p)); np.cumsum(w,axis=1,out=w); w/=np.sqrt(G)
        b=w[:,idx,:]-ts[idx][None,:,None]*w[:,-1:,:]; q=np.einsum('ijk,ijk->ij',b,b)/den
        out.append(np.column_stack([q.max(1),q.mean(1)]))
    return np.quantile(np.concatenate(out),1-cfg['level'],axis=0)

def run_size(n,alphas,reps,cfg,key,batch=100):
    c=connect(); r,m=cfg['r'],cfg['rmax']; L=loadings(n,r,np.random.default_rng(cfg['seed']),'gaussian')
    if cfg.get('dgp')=='A1': L=L+(cfg['b']-1)/2
    # Original stream: nested loadings and SeedSequence([seed,N,T]); replay RNG for skipped panels.
    rng=np.random.default_rng(np.random.SeedSequence([cfg['seed'],n,n])); done={}
    for a in alphas:
        done[a]=set(x[0] for x in c.execute('SELECT rep FROM raw WHERE id=? AND N=? AND T=? AND alpha=? AND rep<=? GROUP BY rep HAVING COUNT(*)=2',(key,n,n,a,reps)))
    if all(len(v)==reps for v in done.values()):
        print(f'N=T={n}: already complete',flush=True); c.close(); return
    rows=[]
    for b in range(1,reps+1):
        F=rng.standard_normal((n,r)); E=cfg['kappa']*rng.standard_normal((n,n))
        todo=[a for a in alphas if b not in done[a]]
        if todo:
            signal=break_signal(F,L,cfg)
            for a in todo:
                X=n**((a-1)/2)*signal+E; U,ev=pca(X,m); choices=select(ev,np.sum(X*X),n,n,cfg['s0'],cfg['cstar'])
                cache={rh:stats(U[:,:rh],cfg['trim']) if rh else [np.nan,np.nan] for rh in set(choices.values())}
                for method,rh in choices.items():
                    v=[float(x) if np.isfinite(x) else None for x in cache[rh]]
                    rows.append((key,n,n,a,b,method,rh,*v))
        if b%batch==0 or b==reps:
            with c: c.executemany('INSERT OR REPLACE INTO raw VALUES(?,?,?,?,?,?,?,?,?)',rows)
            rows=[]; print(f'N=T={n}: {b}/{reps} (checkpoint)',flush=True)
    c.close()

def summarize(c,key,reps=None):
    cfg=json.loads(c.execute('SELECT params FROM configs WHERE id=?',(key,)).fetchone()[0]); r=cfg.get('target_rank',cfg['r'])
    q='SELECT * FROM raw WHERE id=?'; args=[key]
    if reps is not None: q+=' AND rep<=?'; args.append(reps)
    raw=pd.read_sql_query(q,c,params=args); cv=pd.read_sql_query('SELECT * FROM cv WHERE id=?',c,params=[key]).set_index('r'); out=[]
    for (n,t,a,method),g in raw.groupby(['N','T','alpha','method']):
        rh=g.rhat.to_numpy(); B=len(g); pos=rh>0
        row=dict(N=n,T=t,alpha=a,method=method,B=B,mean_r=rh.mean(),correct=100*np.mean(rh==r),zero=100*np.mean(rh==0),under=100*np.mean(rh<r),over=100*np.mean(rh>r),rmse=np.sqrt(np.mean((rh-r)**2)),mae=np.mean(abs(rh-r)))
        for st in ['sup','mean']:
            val=g[st].to_numpy(dtype=float); crit=g.rhat.map(cv[st]).to_numpy(dtype=float); good=pos & np.isfinite(val); missing_cv=good & ~np.isfinite(crit); valid=good & np.isfinite(crit); reject=valid & (val>crit)
            row[st+'_valid']=int(valid.sum()); row[st+'_reject']=int(reject.sum()); row[st+'_fail']=int((pos & ~np.isfinite(val)).sum()); row[st+'_missing_cv']=int(missing_cv.sum())
            # No silent nonrejection on failures. No conditional result with pending critical values.
            row[st+'_C']=100*reject.sum()/valid.sum() if valid.any() and not missing_cv.any() else np.nan
            row[st+'_U']=100*reject.sum()/B if not (row[st+'_fail'] or missing_cv.any()) else np.nan
            p=reject.sum()/valid.sum() if valid.any() else np.nan
            row[st+'_mcse']=100*np.sqrt(p*(1-p)/valid.sum()) if valid.any() and not missing_cv.any() else np.nan
        out.append(row)
    return pd.DataFrame(out)

def main():
    p=argparse.ArgumentParser(); p.add_argument('--sizes',type=int,nargs='+',default=SIZES); p.add_argument('--alphas',type=float,nargs='+',default=ALPHAS); p.add_argument('--reps',type=int,default=5000); p.add_argument('--config',default=json.dumps(DEFAULT)); p.add_argument('--workers',type=int,default=1); p.add_argument('--dgp',choices=['A1','A3']); p.add_argument('--strength',type=float); args=p.parse_args(); cfg=power_config(args.dgp,args.strength) if args.dgp else json.loads(args.config); sizes=sorted(set(args.sizes)); alphas=sorted(set(args.alphas),reverse=True); validate(cfg,sizes,alphas,args.reps)
    DB.parent.mkdir(parents=True,exist_ok=True)
    with FileLock(str(DB)+'.run.lock',timeout=0):
        c=connect(); key=register(c,cfg); c.close(); print('Configuration',key,flush=True)
        if args.workers>1:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(max_workers=min(args.workers,len(sizes))) as pool:
                futures=[pool.submit(run_size,n,alphas,args.reps,cfg,key) for n in sizes]
                for f in futures: f.result()
        else:
            for n in sizes: run_size(n,alphas,args.reps,cfg,key)
        c=connect(); ranks=[x[0] for x in c.execute('SELECT DISTINCT rhat FROM raw WHERE id=? AND rhat>0 AND (sup IS NOT NULL OR mean IS NOT NULL) AND rhat NOT IN (SELECT r FROM cv WHERE id=?)',(key,key))]
        for r in sorted(ranks):
            fields=('cv_seed','cv_draws','cv_grid','trim','level')
            match=None
            for other,params,sv,mv,origin in c.execute('SELECT configs.id,params,sup,mean,origin FROM configs JOIN cv ON configs.id=cv.id WHERE cv.r=?',(r,)):
                old=json.loads(params)
                if origin=='rank-specific SeedSequence([cv_seed,r])' and all(old.get(f)==cfg[f] for f in fields): match=(sv,mv); break
            if match is None:
                print(f'Brownian critical values: r={r}',flush=True); sup,mean=critical(r,cfg)
            else:
                print(f'Reusing identical Brownian critical values: r={r}',flush=True); sup,mean=match
            with c: c.execute('INSERT INTO cv VALUES(?,?,?,?,?)',(key,r,float(sup),float(mean),'rank-specific SeedSequence([cv_seed,r])'))
        c.close(); print('COMPLETE',flush=True)
if __name__=='__main__': main()
