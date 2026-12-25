# MC-MED v13 - 01: kohort, kovaryatlar, istem/sonuc olaylari ve veri denetimi
# Kullanim: MCMED_DIR=<ham csv klasoru> CACHE=<gecici klasor> OUT=<cikti klasoru> python 01_prep.py
import os, polars as pl, numpy as np
D=os.environ['MCMED_DIR'].rstrip('/')+'/'; C=os.environ['CACHE'].rstrip('/')+'/'; OUT=os.environ['OUT'].rstrip('/')+'/'
os.makedirs(C,exist_ok=True); os.makedirs(OUT,exist_ok=True)
log=open(OUT+'01_audit_log.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); log.write(s+'\n')
E=lambda c: pl.when(pl.col(c).str.strip_chars()=='').then(None).otherwise(pl.col(c)).alias(c)
ts=lambda c: pl.col(c).str.strip_suffix('Z').str.to_datetime('%Y-%m-%dT%H:%M:%S',strict=False).dt.epoch('s').alias(c)
# ---------- 1. visits ----------
v=pl.read_csv(D+'visits.csv',infer_schema=False); v=v.with_columns([E(c) for c in v.columns])
v=v.with_columns([ts(c) for c in ['Arrival_time','Roomed_time','Dispo_time','Admit_time','Departure_time']])
v=v.with_columns(pl.col('ED_LOS').cast(pl.Float64),pl.col('Age').cast(pl.Float64),
   ((pl.col('Dispo_time')-pl.col('Arrival_time'))/60).alias('T'),((pl.col('Departure_time')-pl.col('Arrival_time'))/60).alias('Dep'))
P('ham basvuru',len(v),'hasta',v.n_unique('MRN'))
f1=(pl.col('ED_LOS')>0)&(pl.col('ED_LOS')<72); f2=(pl.col('T')>0)&(pl.col('T')<4320)
a=v.filter(f1); b=a.filter(f2); c=b.filter(pl.col('Gender').is_in(['M','F'])&pl.col('Triage_acuity').is_not_null()&pl.col('Age').is_not_null())
P('LOS dislanan',len(v)-len(a),'(LOS eksik',v['ED_LOS'].null_count(),', >=72 sa',(v['ED_LOS']>=72).sum(),')')
P('T dislanan',len(a)-len(b),'(karar zamani eksik',a['T'].null_count(),', <=0',(a['T']<=0).sum(),', >=72 sa',(a['T']>=4320).sum(),')')
P('kovaryat eksik',len(b)-len(c),'(cinsiyet U',(b['Gender']=='U').sum(),', ESI eksik',b['Triage_acuity'].null_count(),')')
coh=c.sort('Arrival_time','CSN').with_row_index('vid')
P('kohort',len(coh),coh.n_unique('MRN'),dict(coh['ED_dispo'].value_counts().rows()))
P('T>=24 sa',(coh['T']>=1440).sum(),'| karar > ayrilis',(coh['T']>coh['Dep']).sum(),'| LWBS/hatali kayit',coh.filter(pl.col('DC_dispo').is_in(['ED Only - Left Without Being Seen','ED Only - Erroneous Registration'])).height)
P('Admit_time==Dispo_time',coh.filter(pl.col('Admit_time').is_not_null()).group_by('ED_dispo').agg(pl.len(),(pl.col('Admit_time')==pl.col('Dispo_time')).mean()).sort('ED_dispo').rows())
P('Karar->ayrilis dk medyan(IQR)',coh.group_by('ED_dispo').agg(*[((pl.col('Dep')-pl.col('T'))).quantile(q).round(0).alias(str(q)) for q in (.25,.5,.75)]).sort('ED_dispo').rows())
# ---------- 2. yakinma siniflamasi (duzeltilmis; ilk yakinma oncelikli) ----------
rules=[('GU',r'URIN|UTI\b|DYSURIA|HEMATURIA|VAGINAL|PREGNAN|PELVIC PAIN|TESTIC|GENITAL|SCROT|PENI|MISCARR'),
('Psych',r'PSYCH|SUICID|DEPRESS|ANXI|AGITAT|ALCOHOL|OVERDOSE|INTOX|WITHDRAW|BEHAV|DRUG/|HALLUC'),
('ChestPain',r'CHEST PAIN|CHEST PRESS|CHEST TIGHT|CHEST DISCOMF|ANGINA|STEMI'),
('Resp',r'BREATH|DYSPN|COUGH|ASTHMA|COPD|RESPIR|HYPOX|WHEEZ|OXYGEN|HEMOPTY'),
('Cardio',r'SYNCOP|FAINT|PALPIT|HEART|TACHY|BRADY|ARRHYTH|HYPERTENS|HYPOTENS|EDEMA|LEG SWELLING|ATRIAL|PACEMAKER|DEFIB'),
('Neuro',r'HEADACHE|MIGRAINE|DIZZ|VERTIGO|STROKE|CVA|SEIZ|WEAKNESS|NUMB|ALTERED|CONFUS|NEURO|SPEECH|LETHARG|GAIT|TREMOR|FACIAL DROOP'),
('GI',r'ABDOM|EMESIS|NAUSEA|VOMIT|DIARRH|MELENA|RECTAL|EPIGASTR|CONSTIP|FLANK|\bGI\b|STOOL|FEEDING TUBE|HERNIA|JAUNDICE|SWALLOW|HEMORRHOID'),
('Infection',r'FEVER|SEPSIS|INFECT|COVID|\bFLU\b|INFLUENZA|CHILLS|CELLULITIS|ABSCESS|SORE THROAT|BODY ACHES|SWAB|EXPOSURE'),
('TraumaMSK',r'FALL|TRAUMA|INJUR|FRACTURE|\bLAC|LACERAT|CRASH|MVC|MVA|COLLISION|PEDESTRIAN|ASSAULT|BITE|BURN|BACK PAIN|NECK PAIN|\bLEG|\bARM|KNEE|ANKLE|FOOT|\bHIP\b|SHOULDER|\bHAND|FINGER|\bTOE|WRIST|ELBOW|JOINT|\bRIB|GROIN|EXTREMITY|MUSC')]
def cls(col):
    e=pl.lit(None,dtype=pl.String)
    for n,r in reversed(rules): e=pl.when(col.str.contains(r)).then(pl.lit(n)).otherwise(e)
    return e
u=pl.col('CC').fill_null('').str.to_uppercase()
coh=coh.with_columns(pl.coalesce(cls(u.str.split(',').list.get(0,null_on_oob=True).fill_null('')),cls(u),pl.lit('Other')).alias('cc'))
# v12 siniflamasi (karsilastirma icin)
old=[('Chest_Pain',r'CHEST PAIN|CHEST|ACS|ANGINA|MI\b'),('Abdominal_GI',r'ABDOM|NAUSEA|VOMIT|DIARRHEA|GI |BLEED|FLANK|EPIGASTR|CONSTIP'),('Respiratory',r'SHORTNESS OF BREATH|SOB|DYSPNEA|COUGH|ASTHMA|COPD|RESPIR|HYPOX|WHEEZ'),
('Neurologic',r'HEADACHE|DIZZ|VERTIGO|STROKE|CVA|SEIZURE|WEAKNESS|NUMBNESS|ALTERED|CONFUS|NEURO|SPEECH'),('Trauma_MSK',r'FALL|TRAUMA|INJURY|FRACTURE|LACERAT|MVC|MVA|BACK PAIN|EXTREMITY|KNEE|ANKLE|SHOULDER|HIP|PAIN'),
('Infection_Fever',r'FEVER|SEPSIS|INFECT|COVID|FLU|CHILLS|CELLULITIS|ABSCESS|SORE THROAT'),('Cardiovascular',r'SYNCOPE|PALPITAT|TACHY|BRADY|ARRHYTHM|HYPERTENS|BP |HEART|EDEMA'),('Psych_Substance',r'PSYCH|SUICID|DEPRESS|ANXIET|AGITAT|ALCOHOL|OVERDOSE|INTOX|WITHDRAW|BEHAVIOR'),('Genitourinary',r'URIN|UTI|DYSURIA|HEMATURIA|VAGINAL|PREGNAN|PELVIC|TESTIC')]
e=pl.lit('Other')
for n,r in reversed(old): e=pl.when(u.str.contains(r)).then(pl.lit(n)).otherwise(e)
coh=coh.with_columns(e.alias('cc_v12'))
P('CC yeni',dict(coh['cc'].value_counts(sort=True).rows())); P('CC v12',dict(coh['cc_v12'].value_counts(sort=True).rows()))
P('CC capraz',coh.group_by('cc_v12','cc').len().sort('len',descending=True).filter(pl.col('len')>=300).rows())
P('Other en sik',coh.filter(pl.col('cc')=='Other')['CC'].fill_null('(bos)').value_counts(sort=True).head(25).rows())
# ---------- 3. vitaller, gelis sekli ----------
lim={'Triage_Temp':('temp',30,43),'Triage_HR':('hr',20,250),'Triage_RR':('rr',4,70),'Triage_SpO2':('spo2',50,100),'Triage_SBP':('sbp',40,300)}
for k,(n,lo,hi) in lim.items():
    x=pl.col(k).cast(pl.Float64,strict=False)
    P(n,'eksik',coh[k].null_count(),'sinir disi',coh.select(((x<lo)|(x>hi)).sum()).item())
    coh=coh.with_columns(pl.when((x>=lo)&(x<=hi)).then(x).otherwise(None).alias(n))
P('vital eksikligi sonlanima gore',coh.group_by('ED_dispo').agg(*[pl.col(n).is_null().mean().round(4).alias(n) for n in ('temp','hr','rr','spo2','sbp')],pl.any_horizontal([pl.col(n).is_null() for n in ('temp','hr','rr','spo2','sbp')]).mean().round(4).alias('herhangi')).sort('ED_dispo').rows())
P('gelis sekli',dict(coh['Means_of_arrival'].fill_null('(bos)').value_counts().rows()))
coh=coh.with_columns((pl.col('Means_of_arrival').fill_null('')=='EMS').cast(pl.Int8).alias('ems'),(pl.col('Gender')=='M').cast(pl.Int8).alias('male'),
  pl.col('Triage_acuity').str.slice(0,1).cast(pl.Int8).clip(1,4).alias('esi'))
# ---------- 4. ozgecmis: yalniz basvuru gununden ONCE kaydedilen tanilar ----------
coh=coh.with_columns(pl.from_epoch('Arrival_time').dt.date().alias('ad'))
p=pl.read_csv(D+'pmh.csv',infer_schema=False,columns=['MRN','Noted_date','CCS']); p=p.with_columns([E(c) for c in p.columns]).with_columns(pl.col('Noted_date').str.slice(0,10).str.to_date('%Y-%m-%d').alias('nd'))
P('pmh satir',len(p),'tarih eksik',p['nd'].null_count(),'CCS eksik',p['CCS'].null_count(),'saat bileseni 00:00 orani',(p['Noted_date'].str.slice(11,8)=='00:00:00').mean())
j=p.drop('Noted_date').join(coh.select('MRN','vid','ad'),on='MRN'); g=(j['nd']-j['ad']).dt.total_days()
P('basvuru-tani cifti',len(j),'gelis gununden sonra',round((g>0).mean(),4),'ayni gun',round((g==0).mean(),4),'once',round((g<0).mean(),4))
P('gun farki -3..3',{d:int((g==d).sum()) for d in range(-3,4)})
P('ayni hasta-ayni gun en cok tani',p.group_by('MRN','nd').len()['len'].sort(descending=True).head(5).to_list(),'| >=20 tani/gun olan hasta-gun',(p.group_by('MRN','nd').len()['len']>=20).sum())
for n,f in (('ccs_all',pl.lit(True)),('ccs',pl.col('nd')<pl.col('ad')),('ccs_same',pl.col('nd')<=pl.col('ad'))):
    coh=coh.join(j.filter(f).group_by('vid').agg(pl.col('CCS').drop_nulls().n_unique().alias(n)),on='vid',how='left').with_columns(pl.col(n).fill_null(0))
    P(n,'medyan(IQR)',[coh[n].quantile(q) for q in (.5,.25,.75)],'sonlanima gore medyan',coh.group_by('ED_dispo').agg(pl.col(n).median()).sort('ED_dispo').rows(),'0 orani',round((coh[n]==0).mean(),4))
P('v12 sayisi degisen basvuru',round((coh['ccs_all']!=coh['ccs']).mean(),4),'korelasyon',round(float(np.corrcoef(coh['ccs_all'],coh['ccs'])[0,1]),3))
del p,j
mrn=coh.select('MRN').unique(maintain_order=True).with_row_index('pid'); coh=coh.join(mrn,on='MRN')
base=coh.select('vid','pid','T','Dep','ED_dispo','Age','male','esi','cc','cc_v12','temp','hr','rr','spo2','sbp','ems','ccs','ccs_all','DC_dispo')
base.write_parquet(C+'base.parquet'); base.drop('DC_dispo').write_csv(C+'base.csv')
key=coh.select('CSN','vid','T','ED_dispo','Arrival_time'); key.write_parquet(C+'key.parquet')
P('DC_dispo taburcu',coh.filter(pl.col('ED_dispo')=='Discharge')['DC_dispo'].fill_null('(bos)').value_counts(sort=True).head(12).rows())
P('Expired (hastane sonlanimi)',coh.filter(pl.col('DC_dispo').fill_null('').str.starts_with('Expired')).group_by('ED_dispo').len().rows(),'| AMA',coh.filter(pl.col('DC_dispo')=='Left Against Medical Advice').group_by('ED_dispo').len().rows())
# ---------- 5. olaylar ----------
def load(f,cols):
    lf=pl.scan_csv(D+f+'.csv',infer_schema=False).select(cols).join(key.lazy(),on='CSN',how='inner')
    lf=lf.with_columns(ts('Order_time'),ts('Result_time')).with_columns(((pl.col('Order_time')-pl.col('Arrival_time'))/60).alias('o'),((pl.col('Result_time')-pl.col('Arrival_time'))/60).alias('r'))
    return lf.filter(pl.col('o')<=pl.col('T')).drop('Order_time','Result_time','Arrival_time','CSN')
load('labs',['CSN','Order_time','Result_time','Display_name','Component_name']).sink_parquet(C+'labs_pre.parquet')
load('rads',['CSN','Order_time','Result_time','Study']).sink_parquet(C+'rads_pre.parquet')
load('orders',['CSN','Order_time','Result_time','Order_type','Procedure_name']).sink_parquet(C+'orders_pre.parquet')
P('tamam'); log.close()
