"""Scientific tables, with the same grouped headers for display and export."""
import io
import pandas as pd
LABELS={'mean_r':'Mean r-hat','correct':'Correct (%)','zero':'Zero (%)','under':'Under (%)','over':'Over (%)','rmse':'RMSE','mae':'MAE','sup_valid':'Valid Sup','mean_valid':'Valid Mean','sup_fail':'Failed Sup','mean_fail':'Failed Mean','sup_mcse':'MCSE Sup (pp)','mean_mcse':'MCSE Mean (pp)','B':'Replications'}
NAMES={'BN_ICp1':'Bai and Ng (2002)','Guo_IC':'Guo et al. (2023)'}
def make_table(s,mode,extra):
    core={'Conditional':[('sup_C','Sup-W'),('mean_C','Mean-W')],'Unconditional':[('sup_U','Sup-W'),('mean_U','Mean-W')],'Both':[('sup_C','Sup-W (C)'),('mean_C','Mean-W (C)'),('sup_U','Sup-W (U)'),('mean_U','Mean-W (U)')]}[mode]
    metrics=core+[(x,LABELS[x]) for x in extra]
    idx=pd.MultiIndex.from_frame(s[['N','alpha']].drop_duplicates().sort_values(['N','alpha'],ascending=[True,False])); t=pd.DataFrame(index=idx)
    for method,title in NAMES.items():
        d=s[s.method==method].set_index(['N','alpha'])
        for x,label in metrics: t[(title,label)]=d[x].reindex(idx)
    t.columns=pd.MultiIndex.from_tuples(t.columns); t.index.names=['N = T','alpha']; return t

def notes(mode,cfg,B):
    if cfg.get('dgp') in ('A1','A3'):
        d=cfg['dgp']; strength=f'b={cfg["b"]:g}' if d=='A1' else f'c squared={cfg["c2"]:g}'
        return (f'DGP {d}, {strength}; break at T/2, unknown to the test. B={B}; only complete cells. Structural r={cfg["r"]}, full-sample target rank={cfg["target_rank"]}, rmax={cfg["rmax"]}. Gaussian iid factors and errors, fixed loadings; both regimes scaled by N^((alpha-1)/2); noise scale {cfg["kappa"]:.8g}. White covariance, trimming={cfg["trim"]}, nominal level={100*cfg["level"]:g}%. C: conditional rejection frequency among valid tests. U: no rejection when rhat=0; undefined with positive-rank failures. Rank diagnostics use all replications and target full-sample rank. Brownian critical values: {cfg["cv_draws"]} draws, {cfg["cv_grid"]} subdivisions. Fixed relative break, not fixed absolute break. Display mode: {mode}.')
    return (f'Replications requested per cell: {B}. Only complete cells are displayed. True r={cfg["r"]}, rmax={cfg["rmax"]}, trimming={cfg["trim"]:.2f}, nominal size={100*cfg["level"]:g}%, lag-zero White covariance. '
    'Gaussian iid factors and errors; nested fixed Gaussian loadings N(0.5,1); noise scale '+f'{cfg["kappa"]:.8g}. '+
    'C: rejection frequencies conditional on valid Wald statistics (zero selected factors excluded). U: unconditional rejection frequencies under a no-rejection convention for zero selected factors; undefined if positive-rank numerical failures occur. Rank diagnostics use all replications. Missing values denote undefined results or pending critical values. Positive-rank failures, if any, must be reported. Brownian-bridge critical values: '+f'{cfg["cv_draws"]} draws, {cfg["cv_grid"]} grid subdivisions. '+f'Display mode: {mode}.')

def latex(t,note,caption="Empirical size of Wald tests with an estimated number of factors"):
    # Custom booktabs table; all numerical columns centered, N grouped by multirow.
    groups=list(dict.fromkeys(t.columns.get_level_values(0))); k=len(t.columns)//len(groups)
    esc=lambda x:str(x).replace('%',r'\%').replace('_',r'\_')
    labels={'Mean r-hat':r'$\overline{\widehat r}$'}
    lines=[r'\documentclass[11pt,a4paper]{article}',r'\usepackage[margin=1.5cm]{geometry}',r'\usepackage{amsmath,booktabs,multirow,threeparttable,graphicx}',r'\begin{document}',r'\begin{table}[htbp]',r'\centering',r'\caption{'+esc(caption)+'}',r'\begin{threeparttable}',r'\small',r'\setlength{\tabcolsep}{4pt}',r'\resizebox{\textwidth}{!}{%',r'\begin{tabular}{'+'c'*(2+len(t.columns))+'}',r'\toprule',' & & '+' & '.join(r'\multicolumn{'+str(k)+r'}{c}{'+g+'}' for g in groups)+r' \\', ''.join(r'\cmidrule(lr){'+str(3+j*k)+'-'+str(2+(j+1)*k)+'}' for j in range(len(groups))), '$N=T$ & $\\alpha_F$ & '+' & '.join(labels.get(x,esc(x)) for _,x in t.columns)+r' \\',r'\midrule']
    for j,n in enumerate(t.index.get_level_values(0).unique()):
        g=t.xs(n,level=0)
        if j: lines.append(r'\addlinespace[5pt]')
        for i,(a,row) in enumerate(g.iterrows()):
            first=(r'\multirow{'+str(len(g))+r'}{*}{'+str(n)+'}') if i==0 else ''
            v=['--' if pd.isna(x) else f'{x:.0f}' if col[1] in ['Replications','Valid Sup','Valid Mean','Failed Sup','Failed Mean'] else f'{x:.2f}' for col,x in zip(t.columns,row)]
            lines.append(first+' & '+f'{a:g}'+' & '+' & '.join(v)+r' \\')
    lines += [r'\bottomrule',r'\end{tabular}}',r'\begin{tablenotes}[flushleft]',r'\footnotesize',r'\item \textit{Notes:} '+esc(note),r'\end{tablenotes}',r'\end{threeparttable}',r'\end{table}',r'\end{document}']; return '\n'.join(lines)+'\n'

def excel(t,note):
    b=io.BytesIO()
    with pd.ExcelWriter(b,engine='openpyxl') as w:
        t.to_excel(w,sheet_name='Results'); pd.DataFrame({'Notes':[note]}).to_excel(w,sheet_name='Notes',index=False)
        from openpyxl.styles import Alignment
        for row in w.sheets['Results'].iter_rows():
            for cell in row: cell.alignment=Alignment(horizontal='center',vertical='center')
    return b.getvalue()
