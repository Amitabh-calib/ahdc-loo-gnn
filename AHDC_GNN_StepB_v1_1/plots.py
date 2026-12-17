import numpy as np,collections as co,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
navy='#12324e';orange='#b6471d';teal='#007567';colors=[navy,'#7e5497','#ac6d16',teal,orange]
arms='BCFGN';names=['Original LOO','LOO + reset','Regrouped','Bank precision','Native GNN']
L=[11,21,22,31,32,41,42,51]
def med(r,k):
 v=[abs(t[k]) for t in r if k in t and np.isfinite(t[k])]
 return '—' if not v else '%.3f'%np.median(v)
def draw(out,rows,controls,shared,examples):
 ref=json.loads((out/'Reference.json').read_text());pilot=ref['measured']['records']==24
 pdf=PdfPages(out/'StepB.pdf');page=0
 def start(title,sub):
  nonlocal page
  page+=1
  f=plt.figure(figsize=(14,8));f.text(.055,.93,'AHDC    /    RUN 022522      •      STEP B      /      '+('PILOT' if pilot else 'UNCHANGED RECONSTRUCTION')+'                                      TRACKING BEFORE CALIBRATION',color=teal,size=12,weight='bold')
  f.text(.055,.845,title,color=navy,size=23,weight='bold');f.text(.055,.785,sub,size=13,color=navy)
  f.text(.935,.05,str(page),color=teal,size=12);return f
 def end(f,text):
  f.text(.055,.068,text,size=11,color=navy);pdf.savefig(f);plt.close(f)
 def table(f,headers,data):
  a=f.add_axes([.055,.21,.89,.5]);a.axis('off')
  t=a.table(cellText=data,colLabels=headers,bbox=[0,0,1,1],cellLoc='center')
  t.auto_set_font_size(False);t.set_fontsize(11)
  for (i,j),c in t.get_celld().items():
   c.set_facecolor(navy if i==0 else '#e8f2f5' if i%2 else '#f6f9fa');c.set_edgecolor('white');c.set_text_props(color='white' if i==0 else navy)
 paired={a:[r for r in rows if r['arm']==a and r['paired']] for a in arms}
 sets=[{(r['ordinal'],r['parent'],r['omit']) for r in paired[a] if 'residual' in r and 'max_sep' in r} for a in arms]
 stat=[];log=['Diagnostic only. No calibration released.','Parents %d. G all-hit final states exactly reproducing ordinary fit %d.'%(len(controls),sum(r['same_final'] for r in controls))]
 log.append('Cohort comparison '+str(ref))
 f=start('Which tracks entered the comparison?', 'Each original parent supplies eight omissions. All attempts remain in the count, including failures.')
 table(f,['Quantity','Previous study','This run'],[[label,ref['previous'][k],ref['measured'][k]] for k,label in zip(['records','parents','attempts','strict','normal','success','paired'],['Input records','All parents','All LOO attempts','One hit per layer','Usable normal fits','LOO successes','Paired omissions'])])
 end(f,'Pilot only. Full reference counts are shown for context.' if pilot else ('All seven reference counts reproduced.' if ref['match'] else 'Reference counts differ. Investigate the cohort before drawing conclusions.'))
 for a,name in zip(arms,names):
  rs=[r for r in rows if r['arm']==a];q=paired[a];ct=co.Counter(r['status'] for r in rs)
  log.append(a+' '+name+' '+str(dict(ct))+' paired '+str(len(q)))
  stat.append([a+'  '+name,len(rs),ct['exact'],len(q),sum('max_sep' in r for r in q),sum('residual' in r for r in q),sum(r['flip'] for r in q) if q else '—'])
 f=start('How often do the same seven hits survive?',f'{len(controls):,} original tracks with one hit per layer. Each omission starts again from the same reference event.')
 table(f,['Procedure','Attempts','Exact fits','Paired','Valid paths','Predictions','pz reversals'],stat)
 f.text(.055,.146,'B, C, F and G keep the seven hits fixed. N repeats track finding. Paired counts require a complete normal reference.',size=12,color=navy)
 end(f,'C resets x,y after 25 cycles. F also uses GNN superlayer grouping. G adds bank precision. Predictions and reversals use paired fits.')
 f=start('Which tracks came back after native track finding?', 'A partial track contains a strict subset of the seven hits. Ambiguous or unrelated tracks stay outside the paired analysis.')
 data=[]
 for l in L:
  q=[r for r in rows if r['arm']=='N' and r['omit']==l];t=co.Counter(r['status'] for r in q)
  data.append([str(l)[0]+'/'+str(l)[1],len(q),t['exact'],t['partial'],t['no_track'],len(q)-t['exact']-t['partial']-t['no_track']])
 table(f,['Omit SL/L','Attempts','Seven hits','Subset','No KF track','Other / incomplete'],data)
 end(f,'All hits in the selected layer were removed before native GNN track finding. The original parent defines the seven target hits.')
 f=start('How often does a refit fail before reaching the wire?', 'The original and regrouped procedures attempt a fixed set of seven hits. Native status codes separate seed, fit and prediction failures.')
 data=[]
 for a in 'BCFG':
  q=[r for r in rows if r['arm']==a];ct=co.Counter(r['native'] for r in q)
  data.append([a,len(q),ct['1'],ct['-3'],ct['-4'],ct['-5'],len(q)-sum(ct[k] for k in ['1','-3','-4','-5'])])
 table(f,['Procedure','Attempts','Success','Seed −3','Fit −4','Probe −5','Other'],data)
 end(f,'N repeats full track finding. A missing N track cannot be assigned to the fixed-hit seed gate.')
 for seq in ['BCFG','BGN']:
  common=set.intersection(*(sets[arms.index(a)] for a in seq));log.append(seq+' matched omissions with paths and predictions '+str(len(common)))
  f=start('What changes on identical omission attempts?',f'{len(common):,} paired omissions common to {", ".join(seq)} with a verified path and a held-wire prediction. Entries are medians of absolute changes.')
  data=[]
  for a in seq:
   q=[r for r in paired[a] if (r['ordinal'],r['parent'],r['omit']) in common]
   data.append([a,len(q),sum(r['flip'] for r in q) if q else '—']+[med(q,k) for k in ['dz','dpt','dpz','max_sep','residual']]);log.append(str(data[-1]))
  table(f,['Method','Pairs','pz flips','Δz mm','ΔpT MeV/c','Δpz MeV/c','Max gap mm','Residual mm'],data)
  end(f,'Gap uses closest approach at shared wires. Residual is the omitted-hit DOCA minus predicted distance. No eligible comparisons are marked —.')
 f=start('Does the measured vertex constraint matter?', 'Groups use the normal fit’s first beam update. A variance of 64 mm² corresponds to an 8 mm uncertainty.')
 data=[]
 for a in 'BGN':
  for label,func in [('8 mm',lambda v:v==64),('100,000 mm',lambda v:v==1e10),('Other / unknown',lambda v:v not in (64,1e10))]:
   q=[r for r in paired[a] if func(r['var_z'])]
   data.append([a,label,len(q),sum(r['electrons']>0 for r in q),sum(r['flip'] for r in q) if q else '—',med(q,'dz'),sum(abs(r['dz'])>=100 for r in q)])
 table(f,['Method','Normal σz','Pairs','Electron seen','pz flips','|Δz| mm','≥100 mm'],data)
 end(f,'Counts are omission attempts. Electron presence and applied constraints are separate. Tracks may differ between groups.')
 f=start('Do the starting directions already differ?', 'Only paired fits with recorded starting momentum enter the first two counts. Direction means the sign of longitudinal momentum.')
 data=[]
 for a in arms:
  q=paired[a];s=[r for r in q if np.isfinite(r['seed_pz'])]
  data.append([a,len(s),sum(r['seed_pz']*r['normal_pz']<0 for r in s),sum(r['seed_pz']*r['pz']<0 for r in s),len(q),sum(r['flip'] for r in q)])
 table(f,['Procedure','Seeds','Opposite to ref.','Seed to final flip','Paired','Final vs ref. flip'],data)
 end(f,'Reference means the final eight-hit momentum. A GNN seed built before cleaning can include hits absent from its final fit.')
 f=start('How far apart are the post-KF paths?', 'Distances use the two points of closest approach to each shared wire. A partial track is shown separately.')
 data=[]
 for a,status in [(k,'exact') for k in arms]+[('N','partial')]:
  q=[r for r in rows if r['arm']==a and r['status']==status and 'median_xy' in r]
  data.append([a+' '+status,len(q),med(q,'median_xy'),med(q,'median_abs_z'),med(q,'max_sep'),sum(r['max_sep']>=100 for r in q)])
 table(f,['Group','Fits','Median x–y','Median |z|','Max gap¹','≥100 mm'],data)
 end(f,'Distances in mm. Each fit contributes its median wire gap per view. ¹ Median of each fit’s maximum 3D gap. Last column counts fits.')
 f=start('Did the refit use a different beam constraint?', 'Each comparison checks the recorded first beam update against its parent. An ATOF count change can also affect the fit.')
 data=[]
 for a in arms:
  q=[r for r in paired[a] if np.isfinite(r['var_z']) and np.isfinite(r['fit_var_z'])]
  data.append([a,len(q),len(paired[a])-len(q),sum(r['var_z']!=r['fit_var_z'] for r in q),sum(r['target_z']!=r['fit_target_z'] for r in q),sum(r['atof']!=r['fit_atof'] for r in q)])
 table(f,['Method','Comparable','Unknown','Variance change','Target z change','ATOF count Δ'],data)
 end(f,'Equal counts do not establish identical ATOF associations. A matching beam update alone cannot establish physical accuracy.')
 for k,title,label in [('dp','Total momentum','Δ|p| (MeV/c)'),('dpz','Longitudinal momentum','Δpz (MeV/c)'),('dpt','Transverse momentum','ΔpT (MeV/c)'),('dz','Beamline position','Δz (mm)'),('max_sep','Largest gap at a shared wire','3D distance (mm)'),('residual','Prediction for the omitted hit','Signed residual (mm)')]:
  f=start(title,'Each point is a paired omission. The horizontal offsets distinguish methods. Solid marks show medians.')
  ax=f.add_axes([.11,.23,.83,.48])
  for i,a in enumerate(arms):
   for j,l in enumerate(L):
    v=[r[k] for r in paired[a] if r['omit']==l and k in r and np.isfinite(r[k])]
    x=j+(i-2)*.15
    ax.scatter([x]*len(v),v,color=colors[i],alpha=.36,s=9,label=a+'  '+names[i] if j==0 else None)
    if v:ax.plot([x-.055,x+.055],[np.median(v)]*2,color=colors[i],lw=3)
  ax.set_yscale('symlog',linthresh=1);ax.set(xticks=range(8),xticklabels=[str(l)[0]+'/'+str(l)[1] for l in L],xlabel='Omitted superlayer / layer',ylabel=label)
  ax.grid(axis='y',alpha=.2);ax.legend(ncol=5,loc='lower center',bbox_to_anchor=(.5,1),frameon=False)
  end(f,'Vertical scale is linear within ±1 and logarithmic farther out. The available sample can differ by method.')
 for a in 'BGN':
  q=[v for v in shared if v['arm']==a and v['status']=='exact']
  f=start(a+'   /   Changes on the retained wires','Median change in signed residual (mm) per shared layer. Rows are omissions. Blank cells have no retained comparison.')
  ax=f.add_axes([.17,.205,.66,.51]);m=np.full((8,8),np.nan)
  for i,l in enumerate(L):
   for j,h in enumerate(L):
    v=[r['r_fit']-r['r_normal'] for r in q if r['omit']==l and r['layer']==h]
    if v:m[i,j]=np.median(v)
  top=max(.001,np.nanmax(abs(m))) if np.isfinite(m).any() else 1
  im=ax.imshow(m,cmap='RdBu_r',vmin=-top,vmax=top,aspect='auto');f.colorbar(im,ax=ax,label='Residual change (mm)')
  for i,j in zip(*np.where(np.isfinite(m))):ax.text(j,i,'%.3f'%m[i,j],ha='center',va='center',color='white' if abs(m[i,j])>.55*top else navy)
  ll=[str(l)[0]+'/'+str(l)[1] for l in L];ax.set(xticks=range(8),yticks=range(8),xticklabels=ll,yticklabels=ll,xlabel='Retained SL/L',ylabel='Omitted SL/L')
  end(f,'Each pair compares the same measured hit in the two fits. Color limits are specific to this page.')
  f=start(a+'   /   Does the retained-hit fit improve?', 'The same seven wires enter each RMS value. A smaller retained RMS alone does not establish a better omitted-hit prediction.')
  ax=f.add_axes([.1,.235,.81,.46]);data=[r for r in paired[a] if 'rms_after' in r]
  for k,c,label in [('rms_before',navy,'Original'),('rms_after',orange,'Seven hits')]:
   if data:ax.ecdf([r[k] for r in data],label=label,color=c)
  if data:ax.legend()
  ax.set(xlabel='RMS of retained residuals (mm)',ylabel='Cumulative fraction',ylim=(0,1.02));ax.set_xscale('symlog',linthresh=.1)
  end(f,'%d of %d paired fits have a lower RMS after omission.'%(sum(r['rms_after']<r['rms_before'] for r in data),len(data)))
  for mode,title in [('pred','Predicted distance'),('residual','Signed residual'),('early','First 30 ns')]:
   f=start(a+'   /   '+title,'Blue shows the original value. Orange shows the held-wire prediction. Each panel uses the same hits for both series.')
   for i,l in enumerate(L):
    ax=f.add_axes([.072+.235*(i%4),.47-.31*(i//4),.19,.21]);q=[r for r in paired[a] if r['omit']==l and 'pred' in r and 0<=r['time']<(30 if mode=='early' else 340)]
    for key,c in zip(('doca','pred') if mode=='pred' else ('normal_res','residual'),(navy,orange)):
     ax.scatter([r['time'] for r in q],[r[key] for r in q],color=c,s=6,alpha=.5)
     bins=co.defaultdict(list)
     for r in q:bins[int(r['time']//10)].append(r[key])
     for j,v in bins.items():ax.plot([10*j,10*j+10],[np.median(v)]*2,lw=2,color=c)
    ax.set_title('SL%d/L%d    n=%d'%(l//10,l%10,len(q)),fontsize=10);ax.tick_params(labelsize=8)
    ax.set_xlim(0,30 if mode=='early' else 340);ax.set_yscale('symlog',linthresh=1)
    if i%4==0:ax.set_ylabel('mm')
    if i>=4:ax.set_xlabel('Drift time (ns)')
   end(f,'Bars are 10 ns medians. Vertical axes use a symmetric log scale outside ±1 mm. No curve was fitted.')
 for (a,status,typ,l),(v,r,x,y) in sorted(examples.items()):
  if typ=='236' and a not in 'BGN':continue
  f=start('%s   /   Event %s   /   Omit SL%d/L%d'%(a,r['event'],r['omit']//10,r['omit']%10),'Parent %s   •   %s   •   %d retained hits   •   %s'%(r['parent'],status,r['hits'],'Largest observed separation for this group' if typ=='largest' else 'Event 236 control'))
  for i,k in enumerate([0,2]):
   ax=f.add_axes([.08+.475*i,.27,.39,.42])
   for b,c,ls in [(x,navy,'-'),(y,orange,'--')]:
    ax.plot(b[:,k],b[:,1],ls,color=c,lw=2);ax.scatter(b[0,k],b[0,1],color=c,s=32)
   if i==0:ax.set_aspect('equal',adjustable='datalim')
   ax.set(title=['Front view','Side view'][i],xlabel=['x (mm)','z (mm)'][i],ylabel='y (mm)');ax.grid(alpha=.2)
  f.text(.06,.153,'Original pz %+.2f MeV/c     •     Rerun pz %+.2f MeV/c     •     Largest shared-wire gap %.2f mm'%(r['normal_pz'],r['pz'],v),size=13,color=navy)
  end(f,'Blue is the original post-KF path. Dashed orange is the rerun. Dots mark starts. Side axes scale independently. Partial tracks are diagnostic only.')
 pdf.close()
 (out/'Summary.txt').write_text('\n'.join(log)+'\n')
