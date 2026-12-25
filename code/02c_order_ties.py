# MC-MED v13 - 02c: karar zamaniyla ayni dakikada girilen istemler (o == T)
# Ana kodlamada (02_events.py, build) t < T kosulu nedeniyle sonuc zamani istemden once olmayan bu istemler Cox modellerine girmez; negatif sureli olanlar sonuc anindan itibaren istenmis-sonuclanmis sayilir.
# Burada tersi sinanir: istem karardan 0,5 saniye once girilmis ve karar aninda bekliyor sayilir -> cp_otie_pend.csv
import os, polars as pl
C=os.environ['CACHE'].rstrip('/')+'/'; D=1/120; MODS=['lab','xr','us','ct','mri']; tat=pl.col('r')-pl.col('o'); eq=pl.col('o')==pl.col('T')
L=pl.read_parquet(C+'labs_pre.parquet').group_by('vid','o','r').agg(pl.col('T').first()).filter(eq&(tat>=0)).select('vid',pl.lit('lab').alias('m'))
s=pl.col('Study').fill_null('').str.to_uppercase()
R=pl.read_parquet(C+'rads_pre.parquet').with_columns(pl.when(s.str.contains(r'\bMR\b|MRI|MAGNETIC')).then(pl.lit('mri')).when(s.str.contains(r'\bCT\b|COMPUTED')).then(pl.lit('ct')).when(s.str.contains(r'\bUS\b|ULTRASOUND|DOPPLER')).then(pl.lit('us')).when(s.str.contains(r'\bXR\b|X-RAY')).then(pl.lit('xr')).otherwise(pl.lit('other')).alias('m')).filter(eq&(tat>=0)&(pl.col('m')!='other')).select('vid','m')
x=pl.concat([L,R]).group_by('vid').agg([(pl.col('m')==m).any().alias('t_'+m) for m in MODS]).with_columns(pl.col('vid').cast(pl.Int64))
g=pl.read_csv(C+'cp_main.csv').join(x,on='vid',how='left').with_columns([pl.col('t_'+m).fill_null(False) for m in MODS])
hit=(pl.col('ev')>0)&pl.any_horizontal(['t_'+m for m in MODS]); a=g.filter(~hit); h=g.filter(hit).with_columns((pl.col('stop')-pl.min_horizontal(pl.lit(D),(pl.col('stop')-pl.col('start'))/2)).round(5).alias('c'))
h1=h.with_columns(pl.col('c').alias('stop'),pl.lit(0).cast(pl.Int64).alias('ev'))
h2=h.with_columns([pl.col('c').alias('start')]+[pl.when(pl.col('t_'+m)).then(1).otherwise(pl.col(k+m)).cast(pl.Int64).alias(k+m) for m in MODS for k in ('p_','o_')])
cols=['vid','start','stop','ev']+[k+m for m in MODS for k in ('p_','o_')]
o=pl.concat([z.select(cols) for z in (a,h1,h2)]).sort('vid','start'); assert (o['stop']>o['start']).all() and (o['ev']>0).sum()==(g['ev']>0).sum()
o.write_csv(C+'cp_otie_pend.csv'); print('karar aninda istemi olan basvuru',h.height,'satir',o.height); print(h.group_by('ev').agg([pl.col('t_'+m).sum() for m in MODS]).sort('ev'))
print('karar aninda bekleyen (son satir) ana -> yeni',{m:(int(g.filter(pl.col('ev')>0)['p_'+m].sum()),int(o.filter(pl.col('ev')>0)['p_'+m].sum())) for m in MODS})
