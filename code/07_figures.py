# Sekil 2: birincil analiz forest grafigi (all_models_hr.csv, model=primary)
import os,csv,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
O=os.environ['OUT'].rstrip('/')+'/'; T=['p_lab','p_xr','p_us','p_ct','p_mri']; names=['Laboratuvar','Direkt grafi','Ultrasonografi','BT','MRG']
R={(int(r['y']),r['term']):tuple(float(r[k]) for k in ('hr','lo','hi')) for r in csv.DictReader(open(O+'all_models_hr.csv')) if r['model']=='primary'}
tit=['Tüm kararlar (n = 116.973)','Taburculuk (olay = 69.388)','Servis yatışı (olay = 29.147)','Gözlem (olay = 15.744)']; fig,ax=plt.subplots(2,2,figsize=(6.4,4.5),sharex=True,sharey=True)
for y,a in enumerate(ax.flat):
    for i,t in enumerate(T): h,l,u=R[(y,t)]; a.plot([l,u],[4-i]*2,color='#1f3b57',lw=1.6); a.plot(h,4-i,'s',color='#1f3b57',ms=4); a.text(6.6,4-i,f'{h:.3f}'.replace('.',','),ha='right',va='center',fontsize=8)
    a.axvline(1,color='#6B6B6B',lw=.8,ls='--',zorder=0); a.set_xscale('log'); a.set_xlim(.1,7); a.set_ylim(-.6,4.6); a.set_yticks(range(5)); a.set_yticklabels(names[::-1]); a.set_title('ABCD'[y]+'  '+tit[y],loc='left',fontsize=9)
    a.set_xticks([.125,.25,.5,1,2,4]); a.set_xticklabels(['0,125','0,25','0,5','1','2','4']); a.minorticks_off(); a.grid(axis='x',color='#E6E6E6',lw=.6); a.set_axisbelow(True); a.spines[['top','right']].set_visible(False)
fig.text(.565,.02,'Hazard oranı, sonuç beklenen / sonuçlanmış (log ölçek)',ha='center',fontsize=9); fig.subplots_adjust(left=.15,right=.98,top=.93,bottom=.14,hspace=.3,wspace=.12); fig.savefig(O+'sekil2_forest.png',dpi=400)
