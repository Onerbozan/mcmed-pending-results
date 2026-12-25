# MC-MED v13 - 04: landmark analizi (120/180/240 dk). Yarisan sonlanimlar ayri kategoriler: 60 dk icinde sansur olmadigindan oranlar kumulatif insidanstir.
import os, polars as pl, numpy as np
C=os.environ['CACHE'].rstrip('/')+'/'; OUT=os.environ['OUT'].rstrip('/')+'/'
d=pl.read_csv(C+'landmark.csv'); rows=[]
Y=['Discharge','Inpatient','Observation','ICU','any']
for L in (120,180,240):
    for m in ('lab','xr','us','ct','mri'):
        x=d.filter((pl.col('L')==L)&(pl.col('m')==m)); p=x['pend'].to_numpy().astype(float); g=x['pid'].to_numpy(); n1=int(p.sum()); n0=len(p)-n1
        u,gi=np.unique(g,return_inverse=True); G=len(u)
        for y in Y:
            o=(x['y']!='none').to_numpy().astype(float) if y=='any' else (x['y']==y).to_numpy().astype(float)
            r1=o[p==1].mean() if n1 else np.nan; r0=o[p==0].mean() if n0 else np.nan
            inf=np.where(p==1,(o-r1)/n1,-(o-r0)/n0) if n1 and n0 else np.zeros(len(o))
            s=np.bincount(gi,weights=inf,minlength=G); se=np.sqrt((s**2).sum()*G/(G-1)); dd=r1-r0
            rows.append(dict(L=L,m=m,y=y,n_pend=n1,ev_pend=int(o[p==1].sum()),pct_pend=100*r1,n_done=n0,ev_done=int(o[p==0].sum()),pct_done=100*r0,diff=100*dd,lo=100*(dd-1.96*se),hi=100*(dd+1.96*se)))
r=pl.DataFrame(rows).with_columns(pl.col(pl.Float64).round(2)); r.write_csv(OUT+'landmark.csv'); 
with pl.Config(tbl_rows=100,tbl_cols=20,tbl_width_chars=200): print(r)
