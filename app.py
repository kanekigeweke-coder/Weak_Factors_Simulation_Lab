"""Streamlit viewer. Opening or filtering the page never launches simulations."""
import streamlit as st
from engine import *
from presentation import *
import subprocess,sys,shlex,os
import plotly.express as px
st.set_page_config(page_title='Weak Factors Lab',layout='wide')
st.title('Weak Factors — Monte Carlo Lab')
st.caption('Gaussian iid DGP • Sup-Wald / Mean-Wald • White covariance • persistent results')
page=st.sidebar.radio('Navigation',['Results','Visualization','New simulation','Database & export'])
study=st.sidebar.radio('Study',['Size (H0)','Power A1','Power A3'])
dgp={'Size (H0)':None,'Power A1':'A1','Power A3':'A3'}[study]
if st.sidebar.button('Refresh saved results'): st.rerun()
c=connect(); cfgs={key:json.loads(p) for key,p in c.execute('SELECT id,params FROM configs')}; key0=config_id(power_config(dgp) if dgp else DEFAULT); cfgs={k:v for k,v in cfgs.items() if v.get('dgp')==dgp}
if page=='New simulation':
    st.header('New simulation / resume')
    st.info('No computation starts until you explicitly launch the engine. Completed replications are skipped; each checkpoint is durable. The engine runs in a separate local process.')
    with st.form('simulation'):
        sizes=st.multiselect('N = T',SIZES,default=SIZES)
        st.write('Factor strengths'); ac=st.columns(7); alphas=[a for i,a in enumerate(ALPHAS) if ac[i].checkbox(f'{a:.1f}',value=a==1.0,key=f'run_alpha_{a}')]; custom=st.text_input('Additional alpha values (comma-separated)','')
        strength=st.number_input('Break b' if dgp=='A1' else 'Break c squared',min_value=.01 if dgp=='A1' else 0.,max_value=10. if dgp=='A1' else .999,value=1. if dgp=='A1' else .75) if dgp else None
        r=3 if dgp else int(st.number_input('True r',1,20,3)); m=int(st.number_input('Maximum r',1,20,8)); B=int(st.number_input('Replications',1,100000,5000,step=100))
        trim=float(st.number_input('Symmetric trimming',.01,.45,.15,step=.01)); level=float(st.number_input('Nominal level',.001,.2,.05,step=.005,format='%.3f'))
        noise='' if dgp else st.text_input('Noise scale κ (blank = sqrt(1.25 × r))',''); seed=int(st.number_input('Panel seed',0,2147483647,2015)); workers=int(st.number_input('Parallel processes (one per sample size)',1,max(1,min(16,os.cpu_count() or 1)),1))
        cvB=int(st.number_input('Brownian draws',100,200000,30000,step=1000)); cvG=int(st.number_input('Brownian grid',100,10000,2000,step=100))
        start=st.form_submit_button('Launch / resume simulations',type='primary')
    if start:
        try:
            alphas=sorted(set(alphas+[float(x.strip()) for x in custom.split(',') if x.strip()]),reverse=True)
            cfg={**(power_config(dgp,strength) if dgp else DEFAULT),'r':r,'rmax':m,'trim':trim,'level':level,'kappa':power_config(dgp,strength)['kappa'] if dgp else (float(noise) if noise.strip() else math.sqrt(1.25*r)),'seed':seed,'cv_draws':cvB,'cv_grid':cvG}; validate(cfg,sizes,alphas,B)
            # Check current runner lock before launching; engine itself also enforces it.
            lock=FileLock(str(DB)+'.run.lock',timeout=0)
            with lock: pass
            cmd=[sys.executable,'-u',str(ROOT/'engine.py'),'--sizes',*map(str,sizes),'--alphas',*map(str,alphas),'--reps',str(B),'--workers',str(workers),'--config',json.dumps(cfg)]
            log=ROOT/'data'/'simulation.log'
            with log.open('a',encoding='utf-8') as f:
                f.write('\n--- '+time.strftime('%Y-%m-%d %H:%M:%S')+' ---\n'); f.flush(); proc=subprocess.Popen(cmd,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NEW_PROCESS_GROUP',0) if os.name=='nt' else 0,start_new_session=(os.name!='nt'))
            st.success(f'Process started (PID {proc.pid}). Check the log for actual progress or errors. You may return to Results.')
        except Exception as e: st.error(str(e))
    st.subheader('Runner log'); log=ROOT/'data'/'simulation.log'
    if log.exists():
        with log.open('rb') as f: f.seek(max(0,log.stat().st_size-16000)); st.code(f.read().decode('utf-8',errors='replace'),language='text')
    else: st.caption('No run launched from the interface yet.')
else:
    if not cfgs: st.warning('No simulations available. Use New simulation.'); st.stop()
    keys=list(cfgs); key=st.sidebar.selectbox('Experiment',keys,index=keys.index(key0) if key0 in keys else 0,format_func=lambda k:f'{cfgs[k].get("dgp","Size")} b={cfgs[k].get("b","-")} c2={cfgs[k].get("c2","-")} r={cfgs[k]["r"]}, rmax={cfgs[k]["rmax"]}, seed={cfgs[k]["seed"]} • {k[:8]}')
    cfg=cfgs[key]; B=int(st.sidebar.number_input('Replications to use per cell',1,100000,5000,step=100)); s=summarize(c,key,B)
    if s.empty: st.warning('No saved replications for this experiment.'); st.stop()
    if page=='Database & export':
        st.header('Saved data and provenance'); st.json(cfg); st.dataframe(s,use_container_width=True,hide_index=True); st.download_button('Download summary (CSV)',s.to_csv(index=False),'summary.csv','text/csv'); cv=pd.read_sql_query('SELECT r,sup,mean,origin FROM cv WHERE id=?',c,params=[key]); st.dataframe(cv,hide_index=True); st.download_button('Critical values (CSV)',cv.to_csv(index=False),'critical_values.csv','text/csv'); raw=pd.read_sql_query('SELECT N,T,alpha,rep,method,rhat,sup,mean FROM raw WHERE id=? AND rep<=?',c,params=[key,B]); st.download_button('Raw replication results (CSV)',raw.to_csv(index=False),'replications.csv','text/csv'); st.caption('Results below the requested B are partial. Critical values are cached by experiment and rank.')
    else:
        sizes=st.sidebar.multiselect('Display sample sizes',sorted(set(SIZES)|set(s.N)),default=SIZES); st.sidebar.write('Display factor strengths'); aa=[a for a in sorted(set(ALPHAS)|set(s.alpha),reverse=True) if st.sidebar.checkbox(f'{a:g}',value=a==1.,key=f'view_alpha_{a}')]; mode=st.sidebar.radio('Rejection frequency',['Conditional','Unconditional','Both']); wanted={(n,a) for n in sizes for a in aa}
        counts=s.groupby(['N','alpha']).B.agg(['min','max','count']); complete={(int(n),float(a)) for (n,a),x in counts.iterrows() if x['min']==B and x['max']==B and x['count']==2}; missing=wanted-complete
        if missing: st.info(f'{len(missing)} selected configuration(s) not complete at B={B}: '+', '.join(f'({n}, {a:g})' for n,a in sorted(missing)))
        s=s[s.apply(lambda x:(x.N,x.alpha) in wanted & complete,axis=1)]
        if s.empty: st.warning('No complete selected configurations. Change filters or run simulations.'); st.stop()
        failures=int(s.sup_fail.sum()+s.mean_fail.sum()); pending=int(s.sup_missing_cv.sum()+s.mean_missing_cv.sum()); zeros=s[s.zero>0]
        if failures: st.error(f'{failures} positive-rank statistic failures (counts across tests and criteria). Conditional rates exclude failures; unconditional rates are undefined in affected cells.')
        if pending: st.warning('Some critical values are pending. Affected rejection frequencies are undefined until the runner finishes.')
        if not zeros.empty: st.warning(f'Maximum zero-factor frequency: {zeros.zero.max():.2f}%. Interpret conditional rates jointly with test applicability.'); st.dataframe(zeros[['N','alpha','method','zero','sup_valid','mean_valid']],hide_index=True)
        if page=='Results':
            caption=f'Empirical power of Wald tests — {dgp}' if dgp else 'Empirical size of Wald tests with an estimated number of factors'
            st.header(caption); extra=[]
            with st.expander('Optional columns',expanded=True):
                cc=st.columns(3)
                for i,x in enumerate(LABELS):
                    if cc[i%3].checkbox(LABELS[x],value=x=='mean_r',key=f'column_{x}'): extra.append(x)
            t=make_table(s,mode,extra); note=notes(mode,cfg,B)+f' Maximum zero-factor frequency in displayed cells: {s.zero.max():.2f}%. Positive-rank failures across displayed tests and criteria: {failures}; missing critical-value evaluations: {pending}.'
            st.markdown('<style>.wf-table table{border-collapse:collapse;width:100%;font-size:0.9rem}.wf-table th,.wf-table td{text-align:center!important;padding:6px 10px;white-space:nowrap}.wf-table thead tr:first-child{border-top:2px solid currentColor}.wf-table thead tr:last-child{border-bottom:1px solid currentColor}.wf-table tbody tr:last-child{border-bottom:2px solid currentColor}</style><div class="wf-table" style="overflow-x:auto">'+t.to_html(na_rep='—',float_format=lambda x:f'{x:.2f}',border=0,sparsify=True)+'</div>',unsafe_allow_html=True)
            st.caption(note); a,b,d=st.columns(3); a.download_button('LaTeX (.tex)',latex(t,note,caption.replace('—','-')),f'Table_Wald_{dgp or "Size"}.tex','text/plain'); b.download_button('Excel (.xlsx)',excel(t,note),'Table_Wald_Weak_Factors.xlsx'); d.download_button('CSV',t.to_csv(),'Table_Wald_Weak_Factors.csv','text/csv')
        else:
            st.header('Visualization'); metric=st.selectbox('Metric',['sup_C','mean_C','sup_U','mean_U','mean_r','correct','zero','under','over','rmse','mae'],format_func=lambda x:{'sup_C':'Sup-Wald conditional (%)','mean_C':'Mean-Wald conditional (%)','sup_U':'Sup-Wald unconditional (%)','mean_U':'Mean-Wald unconditional (%)',**LABELS}.get(x,x)); axis=st.radio('Horizontal axis',['alpha','N'],horizontal=True,index=0 if dgp else 1); plot=s.sort_values(axis).copy(); plot['alpha_F']=plot.alpha.map(lambda x:f'{x:g}'); plot['Criterion']=plot.method.map(NAMES); plot['Sample size']=plot.N.astype(str); fig=px.line(plot,x=axis,y=metric,color='Criterion',line_dash='alpha_F' if axis=='N' else 'Sample size',markers=True,labels={'N':'N = T','alpha':'Factor strength'});
            if axis=='alpha': fig.update_xaxes(autorange='reversed')
            if dgp and metric in ['sup_C','mean_C','sup_U','mean_U']: fig.update_yaxes(range=[0,100]) 
            if metric in ['sup_C','mean_C','sup_U','mean_U']: fig.add_hline(y=100*cfg['level'],line_dash='dot',annotation_text='Nominal level')
            if metric=='mean_r': fig.add_hline(y=cfg.get('target_rank',cfg['r']),line_dash='dot',annotation_text='Target rank')
            st.plotly_chart(fig,use_container_width=True)
            if dgp:
                from power_trends import adjacent_contrasts
                st.subheader('Adjacent factor-strength contrasts')
                st.caption('Change = power at lower alpha minus power at higher alpha (percentage points). Negative values indicate declining power. Pointwise paired Monte Carlo intervals; conditional denominators may differ. Not a simultaneous monotonicity test.')
                cmode=st.radio('Contrast convention',['Conditional','Unconditional'],horizontal=True)
                if st.button('Calculate contrasts from saved results'):
                    contrast=adjacent_contrasts(c,key,B,sizes,aa,cmode)
                    if contrast.empty: st.info('Select at least two completed alpha values with defined results.')
                    else:
                        st.dataframe(contrast.round(3),hide_index=True,use_container_width=True)
                        st.download_button('Download contrasts CSV',contrast.to_csv(index=False),'power_contrasts.csv','text/csv')
c.close()
