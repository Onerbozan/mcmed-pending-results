# Her hastanin ilk basvurusu (gelis zamanina gore) -> first_vid.csv
import os,polars as pl; C=os.environ['CACHE'].rstrip('/')+'/'
k=pl.read_parquet(C+'key.parquet').with_columns(pl.col('vid').cast(pl.Int64)); b=pl.read_csv(C+'base.csv',columns=['vid','pid'])
k.join(b,on='vid').sort(['pid','Arrival_time','vid']).group_by('pid',maintain_order=True).first().select('vid').sort('vid').write_csv(C+'first_vid.csv')
