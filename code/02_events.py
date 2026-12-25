# MC-MED v13 - 02: sayma sureci (counting process) senaryolari, istem denetimi, tanimlayici tablolar, landmark verisi
import os, json, polars as pl, numpy as np, gc
C=os.environ['CACHE'].rstrip('/')+'/'; OUT=os.environ['OUT'].rstrip('/')+'/'
log=open(OUT+'02_audit_log.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); log.write(s+'\n')
base=pl.read_parquet(C+'base.parquet'); key=base.select('vid','T','ED_dispo'); DS=['Discharge','Inpatient','Observation','ICU']
MODS=['lab','xr','us','ct','mri']
# ---------- istem denetimi (orders) ----------
O=pl.scan_parquet(C+'orders_pre.parquet')
P('orders tur: n, sonucsuz',O.group_by('Order_type').agg(pl.len(),pl.col('r').is_null().sum()).sort('len',descending=True).head(14).collect().rows())
Lv=pl.scan_parquet(C+'labs_pre.parquet').select('vid').unique().collect()['vid']; Rv=pl.scan_parquet(C+'rads_pre.parquet').select('vid').unique().collect()['vid']
for nm,types,hv in (('LAB',['Lab','Lab Panel','Lab Only','Microbiology Culture','Microbiology'],Lv),('IMAGING',['Imaging'],Rv)):
    q=O.filter(pl.col('Order_type').is_in(types)); nr=q.filter(pl.col('r').is_null())
    ov=q.select('vid').unique().collect()['vid']
    P(nm,'istem',q.select(pl.len()).collect().item(),'sonuc zamani yok',nr.select(pl.len()).collect().item(),'| istemli basvuru',len(ov),'sonuc tablosunda kaydi olmayan',len(set(ov)-set(hv)),'| sonuc tablosunda olup orders istemi olmayan',len(set(hv)-set(ov)))
    P('   sonucsuz sonlanima gore',nr.group_by('ED_dispo').len().collect().rows()); P('   sonucsuz en sik',nr.group_by('Procedure_name').len().sort('len',descending=True).head(12).collect().rows())
P('Kabul istemi adi x ED_dispo',O.filter(pl.col('Order_type')=='Admission').select('vid','Procedure_name','ED_dispo').unique().group_by('ED_dispo','Procedure_name').len().sort('len',descending=True).collect().rows())
ao=O.filter(pl.col('Order_type')=='Admission').group_by('vid','ED_dispo').agg(pl.col('o').min(),pl.col('T').first()).with_columns((pl.col('T')-pl.col('o')).alias('g')).collect()
P('ilk kabul istemi->Dispo_time: esit / >1 dk / >30 dk',ao.group_by('ED_dispo').agg(pl.len(),(pl.col('g')==0).mean().round(3).alias('a'),(pl.col('g')>1).mean().round(3).alias('b'),(pl.col('g')>30).mean().round(3).alias('c')).rows())
consult=O.filter(pl.col('Order_type')=='Consult').group_by('vid').agg(pl.col('o').min()).collect(); P('karar oncesi konsultasyon istemi olan basvuru',len(consult), consult.join(key,on='vid').group_by('ED_dispo').len().rows())
P('eszamanli konsultasyon==karar',consult.join(key,on='vid').filter(pl.col('o')==pl.col('T')).height)
# ---------- laboratuvar ----------
sars=(pl.col('Component_name').fill_null('').str.to_uppercase().str.contains('SARS|COVID'))|(pl.col('Display_name').fill_null('').str.to_uppercase().str.contains('SARS|COVID'))
L=pl.scan_parquet(C+'labs_pre.parquet').with_columns(sars.alias('sars')).group_by('vid','o','r').agg(pl.col('T').first(),pl.col('ED_dispo').first(),(~pl.col('sars')).any().alias('nonsars'),pl.col('Display_name').first()).collect()
P('SARS adlari',pl.scan_parquet(C+'labs_pre.parquet').filter(sars).group_by('Display_name').len().sort('len',descending=True).head(8).collect().rows())
tat=pl.col('r')-pl.col('o')
P('lab tekil',len(L),'neg',L.select((tat<0).sum()).item(),'sifir',L.select((tat==0).sum()).item(),'eksik',L['r'].null_count(),'>=0',L.select((tat>=0).sum()).item(),'>1440',L.select((tat>1440).sum()).item(),'SARS-only',(~L['nonsars']).sum())
P('tam esit r==T',L.select((pl.col('r')==pl.col('T')).sum()).item(),'| |r-T|<=1 dk',L.select(((pl.col('r')-pl.col('T')).abs()<=1).sum()).item(),'| o==T',L.select((pl.col('o')==pl.col('T')).sum()).item())
neg=L.filter(tat<0); P('NEG medyan/IQR dk',neg.select(tat).to_series().quantile(.5),neg.select(tat).to_series().quantile(.25),neg.select(tat).to_series().quantile(.75))
nt=neg.group_by('Display_name').agg(pl.len().alias('n'),*[(pl.col('ED_dispo')==d).sum().alias(d) for d in DS]).sort('n',descending=True); nt.write_csv(OUT+'neg_tat_by_test.csv'); P('NEG test',nt.head(15).rows())
zz=L.filter(tat==0); P('SIFIR test',zz.group_by('Display_name').len().sort('len',descending=True).head(8).rows(),'basvuru',zz.n_unique('vid'))
hasok=set(L.filter(tat>=0)['vid']); nv=set(neg['vid']); mv=set(L.filter(pl.col('r').is_null())['vid'])
nd=[]
for d in DS:
    s=set(key.filter(pl.col('ED_dispo')==d)['vid']); nd.append((d,len(s),neg.filter(pl.col('ED_dispo')==d).height,len(nv&s),len((nv-hasok)&s),zz.filter(pl.col('ED_dispo')==d).n_unique('vid')))
pl.DataFrame(nd,schema=['dispo','visits','neg_records','visits_any_neg','visits_only_neg','visits_zero_tat'],orient='row').write_csv(OUT+'neg_tat_by_dispo.csv'); P('NEG sonlanim (basvuru, kayit, negli basvuru, YALNIZ negli, sifir TAT basvuru)',nd)
# ---------- radyoloji ----------
s=pl.col('Study').fill_null('').str.to_uppercase()
R=pl.read_parquet(C+'rads_pre.parquet').with_columns(pl.when(s.str.contains(r'\bMR\b|MRI|MAGNETIC')).then(pl.lit('mri')).when(s.str.contains(r'\bCT\b|COMPUTED')).then(pl.lit('ct')).when(s.str.contains(r'\bUS\b|ULTRASOUND|DOPPLER')).then(pl.lit('us')).when(s.str.contains(r'\bXR\b|X-RAY')).then(pl.lit('xr')).otherwise(pl.lit('other')).alias('m')).drop('Study')
P('rad',len(R),dict(R['m'].value_counts().rows()),'neg',R.select((tat<0).sum()).item(),'sifir',R.select((tat==0).sum()).item(),'r==T',R.select((pl.col('r')==pl.col('T')).sum()).item(),'|r-T|<=1',R.select(((pl.col('r')-pl.col('T')).abs()<=1).sum()).item(),'>1440',R.select((tat>1440).sum()).item())
# ayni modalitede cakisan bekleme
for m in MODS:
    q=(L.filter(tat>=0) if m=='lab' else R.filter(pl.col('m')==m)).group_by('vid').len(); P('basvuru basina istem',m,'>1 olan oran',round((q['len']>1).mean(),3),'medyan',q['len'].median())
# ---------- sayma sureci kurucu ----------
labv=L.filter(tat>=0).select('vid','o','r'); labn=neg.select('vid','o','r'); labm=L.filter(pl.col('r').is_null()).select('vid','o'); radv=R.filter(pl.col('m')!='other').select('vid','m','o','r')
INF=1e9
def ev(df,m,lag=0.0,rshift=0.0):
    """istem o aninda ordered=1,pending=1; sonuc r aninda pending azalir. lag: istem ancak o+lag sonrasinda maruziyet sayilir (yalniz gecmis bilgi)."""
    d=df.with_columns((pl.max_horizontal(pl.col('o'),pl.lit(0.0))+lag).alias('a'),(pl.col('r')-rshift).alias('z')).with_columns(pl.max_horizontal('a','z').alias('z'))
    mm=pl.col('m') if m is None else pl.lit(m)
    return pl.concat([d.select('vid',mm.alias('m'),pl.col('a').alias('t'),pl.lit(1,dtype=pl.Int32).alias('dp'),pl.lit(1,dtype=pl.Int32).alias('do')),
                      d.select('vid',mm.alias('m'),pl.col('z').alias('t'),pl.lit(-1,dtype=pl.Int32).alias('dp'),pl.lit(0,dtype=pl.Int32).alias('do'))])
def only_ordered(df,m,col,lag=0.0):   # bekleme olusturmayan istem (negatif TAT: sonuc aninda 'istenmis-sonuclanmis')
    return df.select('vid',pl.lit(m).alias('m'),(pl.max_horizontal(pl.col(col),pl.lit(0.0))+lag).alias('t'),pl.lit(0,dtype=pl.Int32).alias('dp'),pl.lit(1,dtype=pl.Int32).alias('do'))
def build(evs,name,mods=MODS,keep=None,ordonly=()):
    k=key if keep is None else key.filter(pl.col('vid').is_in(keep))
    e=pl.concat(evs).join(k.select('vid','T'),on='vid').filter(pl.col('t')<pl.col('T')).drop('T')
    aggs=[]
    for m in mods+list(ordonly):
        aggs+= [pl.col('dp').filter(pl.col('m')==m).sum().alias('p_'+m),pl.col('do').filter(pl.col('m')==m).sum().alias('o_'+m)]
    g=pl.concat([e,k.select('vid',pl.lit('none').alias('m'),pl.lit(0.0).alias('t'),pl.lit(0,dtype=pl.Int32).alias('dp'),pl.lit(0,dtype=pl.Int32).alias('do'))]).group_by('vid','t').agg(aggs).sort('vid','t')
    g=g.with_columns([pl.col(c).cum_sum().over('vid').gt(0).cast(pl.Int8) for c in g.columns if c[:2] in('p_','o_')]).drop(['p_'+m for m in ordonly])
    cols=[c for c in g.columns if c[:2] in('p_','o_')]
    chg=pl.any_horizontal([pl.col(c)!=pl.col(c).shift(1).over('vid') for c in cols]).fill_null(True)   # durum degismeyen satirlari birlestir
    g=g.filter(chg).join(k.select('vid','T','ED_dispo'),on='vid').with_columns(pl.col('t').shift(-1).over('vid').alias('n')).with_columns(pl.coalesce('n','T').alias('stop'),pl.when(pl.col('n').is_null()).then(pl.col('ED_dispo').replace_strict({d:i+1 for i,d in enumerate(DS)},return_dtype=pl.Int8)).otherwise(0).alias('ev'))
    g=g.select(['vid',pl.col('t').round(5).alias('start'),pl.col('stop').round(5),'ev']+cols).sort('vid','start')
    assert (g['stop']>g['start']).all() and (g['ev']>0).sum()==len(k) and all((g['p_'+m]<=g['o_'+m]).all() for m in mods), name
    g.write_csv(C+f'cp_{name}.csv'); P('senaryo',name,'satir',len(g),'basvuru',len(k)); 
    if name=='main': P('  durumlar (ordered,pending) kisi-dakika %',{m:{str(a[:2]):round(a[2],2) for a in g.group_by('o_'+m,'p_'+m).agg(((pl.col('stop')-pl.col('start')).sum()/1.0).alias('w')).with_columns(pl.col('w')/pl.col('w').sum()*100).sort('o_'+m,'p_'+m).rows()} for m in mods})
    return g
radE=ev(radv,None); negE=only_ordered(labn,'lab','r')
m0=build([ev(labv,'lab'),negE,radE],'main'); del m0
first=labv.group_by('vid').agg(pl.col('o').min().alias('f')); li=labv.join(first,on='vid'); l1=li.filter(pl.col('o')<=pl.col('f')+15).drop('f'); l2=li.filter(pl.col('o')>pl.col('f')+15).drop('f')
P('ilk set istem',len(l1),'orani',round(len(l1)/len(labv),4),'ilk istem zamani medyan(IQR)',[first['f'].quantile(q) for q in (.5,.25,.75)],'ilk istemi >60 dk olan',round((first['f']>60).mean(),3),'>120',round((first['f']>120).mean(),3),'sonraki istemi olan basvuru',l2.n_unique('vid'))
build([ev(l1,'lab'),negE,radE],'init15'); 
build([ev(l1,'lab'),ev(l2,'lab2'),negE,radE],'split15',mods=MODS+['lab2'])
build([ev(labv,'lab'),negE,ev(radv.filter(pl.col('o')<=120),None)],'early2h')
build([ev(labv,'lab'),negE,ev(labm.with_columns(pl.lit(INF).alias('r')),'lab'),radE],'misspend')
def ties(df): return df.with_columns(pl.when(pl.col('r')==pl.col('T')).then(pl.col('T')-1/120).otherwise(pl.col('r')).alias('r')).drop('T')
build([ev(ties(labv.join(key.select('vid','T'),on='vid')),'lab'),negE,ev(ties(radv.join(key.select('vid','T'),on='vid')),None)],'tie_exact')
build([ev(labv,'lab',rshift=1.0),negE,ev(radv,None,rshift=1.0)],'tie_shift1')
build([ev(labv,'lab'),radE],'neg_dropped')
build([ev(labv,'lab'),radE],'neg_visits_excl',keep=[x for x in key['vid'].to_list() if x not in nv])
ls=L.filter((tat>=0)&pl.col('nonsars')).select('vid','o','r'); P('SARS haric istem',len(ls),'cikarilan',len(labv)-len(ls)); build([ev(ls,'lab'),negE,radE],'nosars')
build([ev(labv,'lab'),negE,radE,only_ordered(consult.select('vid','o'),'cons','o')],'consult',ordonly=('cons',))
for g_ in (5,15,30): build([ev(labv,'lab',lag=g_),only_ordered(labn,'lab','r',lag=g_),ev(radv,None,lag=g_)],f'lag{g_}')
odd=set(base.filter((pl.col('T')>pl.col('Dep'))|pl.col('DC_dispo').is_in(['ED Only - Left Without Being Seen','ED Only - Erroneous Registration']))['vid']); build([ev(labv,'lab'),negE,radE],'chrono_excl',keep=[x for x in key['vid'].to_list() if x not in odd])
# v12 kodlamasinin birebir tekrari: sifir TAT kayitlari karara kadar beklemede kalir, negatif TAT yok sayilir
z12=labv.with_columns(pl.when(pl.col('r')<=pl.max_horizontal(pl.col('o'),pl.lit(0.0))).then(INF).otherwise(pl.col('r')).alias('r')); zr=radv.with_columns(pl.when(pl.col('r')<=pl.max_horizontal(pl.col('o'),pl.lit(0.0))).then(INF).otherwise(pl.col('r')).alias('r'))
build([ev(z12,'lab'),ev(zr,None)],'v12code')
# ---------- Tablo 2 ----------
q3=lambda x:[round(float(x.quantile(q)),1) for q in (.5,.25,.75)]
t2=[]
allr=pl.concat([labv.with_columns(pl.lit('lab').alias('m')).select('vid','m','o','r'),R.select('vid','m','o','r')]).join(key,on='vid').with_columns(tat.alias('tat'),(pl.min_horizontal('r','T')-pl.max_horizontal(pl.col('o'),pl.lit(0.0))).alias('w'),(pl.col('r')>=pl.col('T')).alias('pend'),((pl.col('T')-pl.col('o'))<=30).alias('l30'))
for m in MODS+['other']:
    x=allr.filter(pl.col('m')==m); vp=x.group_by('vid').agg(pl.col('pend').any(),pl.col('l30').any(),pl.col('ED_dispo').first())
    row=dict(m=m,orders=len(x),visits=x.n_unique('vid'),visit_pct=round(x.n_unique('vid')/len(key)*100,1),delay=q3(x['o']),tat=q3(x['tat']),wait=q3(x['w']),pend_orders=int(x['pend'].sum()),pend_pct=round(x['pend'].mean()*100,1),pend_visits=int(vp['pend'].sum()),pend_visit_pct=round(vp['pend'].mean()*100,1),over24=int((x['tat']>1440).sum()))
    for d in DS: y=vp.filter(pl.col('ED_dispo')==d); row['l30_'+d]=[int(y['l30'].sum()),len(y),round(y['l30'].mean()*100,1) if len(y) else None]; row['ord_'+d]=len(y)
    t2.append(row)
json.dump(t2,open(OUT+'table2.json','w'),indent=1); [P('T2',r) for r in t2]
done=allr.filter((pl.col('r')<pl.col('T'))).group_by('vid').agg(pl.col('r').max(),pl.col('T').first(),pl.col('ED_dispo').first()).with_columns((pl.col('T')-pl.col('r')).alias('g'))
last={'all':q3(done['g']),**{d:q3(done.filter(pl.col('ED_dispo')==d)['g']) for d in DS},'n':len(done)}; P('son sonuc->karar',last)
# ---------- Tablo 1 ----------
t1={}
rate={m:set(allr.filter(pl.col('m')==m)['vid']) for m in MODS+['other']}; rate['lab']=rate['lab']|nv; anyt=set().union(*rate.values()); cset=set(consult['vid'])
for d in ['All']+DS:
    x=base if d=='All' else base.filter(pl.col('ED_dispo')==d); S=set(x['vid']); r={'n':len(x),'patients':x.n_unique('pid'),'female':[int((x['male']==0).sum()),round((x['male']==0).mean()*100,1)],'ems':[int(x['ems'].sum()),round(x['ems'].mean()*100,1)]}
    for c in ('Age','ccs','temp','hr','rr','spo2','sbp','T'): r[c]=q3(x[c].drop_nulls()); r[c+'_na']=x[c].null_count()
    r['los']=q3(x['Dep'].drop_nulls()); r['esi']={int(a):[b,round(b/len(x)*100,1)] for a,b in x['esi'].value_counts().sort('esi').rows()}; r['cc']={a:[b,round(b/len(x)*100,1)] for a,b in x['cc'].value_counts().rows()}
    r['tests']={m:[len(rate[m]&S),round(len(rate[m]&S)/len(x)*100,1)] for m in rate}; r['notest']=[len(S-anyt),round(len(S-anyt)/len(x)*100,1)]; r['consult']=[len(cset&S),round(len(cset&S)/len(x)*100,1)]; r['last']=last['all' if d=='All' else d]
    t1[d]=r
json.dump(t1,open(OUT+'table1.json','w'),indent=1); P('T1 All',t1['All'])
# ---------- landmark verisi ----------
lm=[]
for Lm in (120,180,240):
    risk=base.filter(pl.col('T')>Lm).select('vid','pid','T','ED_dispo')
    for m in MODS:
        x=allr.filter((pl.col('m')==m)&(pl.col('o')<=Lm)).group_by('vid').agg((pl.col('r')>Lm).any().cast(pl.Int8).alias('pend'))
        lm.append(risk.join(x,on='vid').with_columns(pl.lit(Lm).alias('L'),pl.lit(m).alias('m'),pl.when(pl.col('T')<=Lm+60).then(pl.col('ED_dispo')).otherwise(pl.lit('none')).alias('y')).select('pid','L','m','pend','y'))
    P('landmark',Lm,'risk',len(risk))
pl.concat(lm).write_csv(C+'landmark.csv')
P('tamam'); log.close()
