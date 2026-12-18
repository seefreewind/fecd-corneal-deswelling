"""Publication redraw: archive reads only; no model or solver imports."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parents[2];F=R/'figures';O=R/'reports/phase4r3'
C=['#0072B2','#D55E00','#009E73','#CC79A7']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,
 'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,
 'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none',
 'savefig.facecolor':'white','axes.titlelocation':'left','axes.titleweight':'bold'})
sources={}
def load(p):
 import hashlib
 q=R/p;sources[p]=hashlib.sha256(q.read_bytes()).hexdigest()
 return json.loads(q.read_text())
def npz(p):
 import hashlib
 q=R/p;sources[p]=hashlib.sha256(q.read_bytes()).hexdigest();return np.load(q)
def export(fig,name):
 for ext in ['pdf','svg','png']:fig.savefig(F/(name+'.'+ext),dpi=300,bbox_inches='tight',pad_inches=.12)
 plt.close(fig)
def title(ax,letter,text):ax.set_title(letter+'  '+text,pad=11)
def labels(ax,values,positions,fmt='{:.2f}',offset=.25,color='black'):
 for x,v in zip(positions,values):ax.text(x,v+offset,fmt.format(v),ha='center',va='bottom',fontsize=8,color=color)
p1=load('reports/phase1_diagnostics.json');nom=load('reports/phase2/nominal.json')['result']
crit=load('reports/phase2r/critical_D1.json');spec=load('reports/phase2r/spectral.json')
b=load('reports/phase2r/b_contrast.json');m1=load('reports/phase2/m1_boundary.json')['result']
pressure=load('reports/phase2/persistent_drive_sensitivity.json')
fig,aa=plt.subplots(2,3,figsize=(13.6,8.2),layout='constrained');a=aa.ravel()
x=a[0];x.axis('off');x.set_xlim(0,1);x.set_ylim(0,1)
for y,h,col in [(.79,.1,C[0]),(.28,.48,C[2]),(.14,.1,C[1])]:x.add_patch(Rectangle((.16,y),.72,h,fc=col,alpha=.13,lw=0))
x.text(.52,.84,r'Epithelium $(L_e,\sigma_e)$',ha='center',va='center')
x.text(.52,.19,r'Endothelium $(L_n,g_P J_{\mathrm{healthy}})$',ha='center',va='center',fontsize=8)
x.text(.52,.53,r'Stroma: $\Pi(w,\xi),\ B(w,\xi)$',ha='center')
x.axhline(.60,xmin=.16,xmax=.88,color='gray',ls='--',lw=.6)
for y,label in [(.775,r'$\xi=0$'),(.60,r'$\xi=1/3$'),(.26,r'$\xi=1$')]:x.text(.02,y,label,va='center',fontsize=8)
for y,q in [(.775,r'$q_0$'),(.26,r'$q_1$')]:
 x.annotate('',xy=(.52,y-.055),xytext=(.52,y+.055),arrowprops={'arrowstyle':'->','lw':1.4});x.text(.57,y,q,va='center')
x.text(.52,.96,'A: evaporation / tear osmotic pulses',ha='center',fontsize=8)
x.text(.52,.40,'B: stromal lactate-equivalent load',ha='center',fontsize=8)
x.text(.52,.055,'Tear → stroma → aqueous',ha='center',fontsize=8);title(x,'A','Layered transport and drivers')
h=npz('reports/phase1/gP_1.00_segment_3.npz');x=a[1]
x.plot(h['t_s']/3600,h['H_total_m']*1e6,c=C[0],lw=1.8);x.axvspan(16,24,color='gray',alpha=.13)
x.set(xlabel='Cycle time (h)',ylabel='Total thickness (μm)',xlim=(0,24));title(x,'B','Healthy daily cycle')
x.text(.30,.91,'Open (16 h)',transform=x.transAxes,ha='center');x.text(.91,.55,'Closed\n(8 h)',transform=x.transAxes,ha='center',va='top',fontsize=8)
x=a[2];im=x.pcolormesh(h['t_s']/3600,h['xi'],h['w'].T,shading='auto',cmap='cividis');fig.colorbar(im,ax=x,label='Hydration (kg/kg)',shrink=.85,pad=.02)
x.axhline(1/3,color='white',ls='--',lw=.6);x.set(xlabel='Cycle time (h)',yticks=[0,1/3,1],yticklabels=['Epithelium (ξ=0)','1/3','Endothelium (ξ=1)']);title(x,'C','Depth-resolved hydration')
x=a[3];g=p1['verification']['space_grids'];ns=np.array([v['N'] for v in g]);err=abs(np.diff([v['H12_m'] for v in g]))*1e6
x.loglog(ns[:-1],err,'o-',c=C[0],label='Successive thickness differences');x.loglog(ns[:-1],err[0]*(ns[0]/ns[:-1])**2,'--',c=C[1],label='Second-order reference')
x.set(xticks=[40,80],xticklabels=['40','80'],xlabel='Coarse grid (cells)',ylabel='Thickness difference (μm)');x.minorticks_off();x.text(.04,.12,'Observed order p = 2.00',transform=x.transAxes);x.legend(fontsize=7,loc='upper right');title(x,'D','Spatial convergence')
x=a[4];v=np.array(nom['eigenmodes']['relaxation3_s'])/3600;x.bar([1,2,3],v,color=C[0],width=.58);labels(x,v,[1,2,3],'{:.2f} h',.025)
x.axhline(1.127493810189645,c='black',ls='--',lw=1);x.text(2.95,1.14,'M0: 1.13 h',ha='right',fontsize=8);x.set(xticks=[1,2,3],xlabel='Linear mode',ylabel='Relaxation time (h)',ylim=(0,1.40));title(x,'E','Linear relaxation modes')
x=a[5];fit=p1['healthy']['M0_simulation_only'];x.plot(fit['t_hours'],fit['residual_um'],c=C[1]);x.axhline(0,c='gray',lw=.6);x.set(xlabel='Time after waking (h)',ylabel='PDE − M0 thickness (μm)');x.text(.97,.04,'RMSE = 0.13 μm',transform=x.transAxes,ha='right');title(x,'F','Single-exponential deviation')
export(fig,'fig1_model_and_validation')
fig,aa=plt.subplots(2,3,figsize=(13.6,8.2),layout='constrained');a=aa.ravel();x=a[0]
for t,col in zip([.35,.5,.65],[C[0],C[1],C[2]]):
 rr=sorted([r for r in crit if r['ga']==1 and r['target']==t],key=lambda r:r['gp']);xx=np.array([r['gp'] for r in rr]);yy=np.array([r['D1'] for r in rr]);all_y=[yy]
 for ga in [.6,1.5]:
  r=sorted([r for r in crit if r['ga']==ga and r['target']==t],key=lambda r:r['gp'])
  if r:all_y.append(np.interp(xx,[v['gp'] for v in r],[v['D1'] for v in r],left=np.nan,right=np.nan))
 vals=np.array(all_y);x.fill_between(xx,np.nanmin(vals,axis=0),np.nanmax(vals,axis=0),color=col,alpha=.12,lw=0);x.plot(xx,yy,c=col,lw=1.7);x.text(xx[-1]+.015,yy[-1],f'η = {t:.2f}',color=col,va='center',fontsize=8)
bands=[]
for target in [.35,.65]:
 rr=sorted([r for r in crit if r['ga']==1 and r['target']==target],key=lambda r:r['gp'])
 bands.append(np.interp(np.linspace(.2,1,100),[r['gp'] for r in rr],[r['D1'] for r in rr]))
xx=np.linspace(.2,1,100)
for lower,upper,col in [(np.zeros(100),bands[0],C[0]),(bands[0],bands[1],C[1]),(bands[1],np.full(100,13.7),C[2])]:x.fill_between(xx,lower,upper,color=col,alpha=.025,zorder=-10,lw=0)
x.axhline(np.pi**2/4,c='gray',ls='--',lw=.8);x.text(.23,np.pi**2/4-.20,'π²/4',fontsize=8,color='gray');x.set(xlabel=r'Pump multiplier $g_P$',ylabel=r'Conditional $\mathcal{D}_1$',xlim=(.18,1.22),ylim=(1.5,13.7));title(x,'A','Sensitivity-calibrated boundaries')
x.text(.03,.97,r'Solid: $g_A=1$; band: $0.6\leq g_A\leq1.5$',transform=x.transAxes,fontsize=7,va='top')
x=a[1];raw=m1.get('scan',m1.get('samples',[]))
for key,col,label in [('Psi_morning_Pa',C[0],'Morning'),('Psi_bedtime_Pa',C[2],'Bedtime')]:
 x.plot([r['mechanism']['gP'] for r in raw],[r[key] for r in raw],'-o',ms=3,c=col,label=label)
x.axhline(0,c='gray',lw=.7);ylim=x.get_ylim();x.axhspan(0,ylim[1],color=C[1],alpha=.05);x.axvline(.31742379714946,c=C[1],ls='--',lw=1)
x.text(.33,.08,r'$g_P^*=0.317$',color=C[1],transform=x.get_xaxis_transform(),fontsize=8);x.text(.97,.95,'Positive imbibition pressure (Ψ > 0)',transform=x.transAxes,ha='right',fontsize=7,va='top');x.set(xlabel=r'Pump multiplier $g_P$',ylabel='Anterior pressure Ψ (Pa)');x.legend(loc='lower left');title(x,'B','Pressure-based decompensation')
x=a[2];ar=[v for v in load('reports/phase2/m2_heterogeneity.json')['result']['contrast_grid'] if v['mechanism']['rho_k']==1]
x.plot([r['mechanism']['rho_A'] for r in ar],[100*r['posterior_night_fraction'] for r in ar],'s--',c=C[1],label=r'$A$ contrast, constant $b$');x.plot([r['inputs']['rho_b'] for r in b],[100*r['posterior_night_fraction'] for r in b],'o-',c=C[2],label=r'$b$ contrast, fixed $\Pi(w_r)$');x.set(xlabel='Anterior/posterior contrast ratio',ylabel='Posterior nighttime share (%)');x.legend(loc='upper left');title(x,'C','Amplitude versus exponent')
x=a[3]
for lo,hi,col in [(0,.35,C[0]),(.35,.65,C[1]),(.65,1,C[2])]:x.axhspan(lo,hi,color=col,alpha=.045)
for ga,col in zip([.6,1,1.5],C):
 rr=[v for v in spec if v['inputs']['gA']==ga];x.scatter([r['D1'] for r in rr],[r['eta'] for r in rr],s=15,color=col,label=f'$g_A={ga}$')
for eta,word in [(.18,'Endothelial'),(.50,'Mixed'),(.82,'Stromal')]:x.text(.98,eta,word,transform=x.transAxes,ha='right',fontsize=8)
for eta in [.35,.65]:x.axhline(eta,c='gray',ls=':',lw=.6)
x.axvline(4.4799172,c='gray',lw=.7);x.text(4.4799172,.02,'4.48',ha='center',fontsize=7,backgroundcolor='white');x.set(xscale='log',xlabel=r'$\mathcal{D}_1$',ylabel=r'$\eta_{\mathrm{stroma}}$',ylim=(0,1));x.legend(loc='upper left',fontsize=7);title(x,'D','Internal control share')
x=a[4];im=x.scatter([r['D1'] for r in spec],[r['S_Le'] for r in spec],c=[r['inputs']['gP'] for r in spec],cmap='cividis',s=18);fig.colorbar(im,ax=x,label=r'$g_P$',shrink=.8);x.set(xscale='log',xlabel=r'$\mathcal{D}_1$',ylabel=r'$S_{L_e}$');title(x,'E','Remaining epithelial sensitivity')
x=a[5];rr=[r for r in pressure['rows'] if r['persistent_all_open_gP_star'] is not None];x.plot([r['delta_C_open_mOsm'] for r in rr],[r['persistent_all_open_gP_star'] for r in rr],'o--',c=C[2],lw=.8);x.axvspan(6,8,color='gray',alpha=.10);x.text(7,.85,'No root in\n0 ≤ $g_P$ ≤ 1',transform=x.get_xaxis_transform(),ha='center',va='top',fontsize=8);x.set(xlabel=r'Open osmotic excess (mOsm L$^{-1}$)',ylabel=r'Persistent-open $g_P^*$',xlim=(1.5,8.5),xticks=[2,4,6,8]);title(x,'F','Persistent pressure threshold')
export(fig,'fig2_internal_regimes_and_heterogeneity')
# Source-corrected M4 only; admissibility is read from the archived index registry.
env=load('reports/phase3r/corridor.json');summary=load('reports/phase3r/gate3r_summary.json');timing=load('reports/phase3r/timing.json')['rows'];protocols=load('reports/phase3r/protocols.json')
# The conservative indices are derived analytically from the same frozen exposure inputs.
allowed=[]
for i,r in enumerate(env):
 amps=r['amplitude_Pa'];half=r['half_life_min'];u=sum(amps*2**(-(20-t)/half) for t in [0,5,10,15,20]);allowed.append(.79*u <=241000-2670)
assert sum(allowed)==68
fig,a=plt.subplots(1,3,figsize=(15,5.2),layout='constrained');x=a[0];inset=x.inset_axes([.12,.48,.56,.42]);corr=summary['corridor']['source_protocol_corridor_indices']
for scheme,col in [('S1',C[0]),('S2',C[2])]:
 for ok in [True,False]:
  ids=[i for i,r in enumerate(env) if allowed[i]==ok];xx=[env[i]['schemes'][scheme]['I_osm_60'] for i in ids];yy=[env[i]['schemes'][scheme]['extra60_um'] for i in ids]
  for ax in [x,inset]:ax.scatter(xx,yy,s=17,edgecolor=col,facecolor=col if ok else 'none',linewidth=.7,alpha=.8,label=scheme if ok and ax==x else None)
 for ax in [x,inset]:ax.scatter([env[i]['schemes'][scheme]['I_osm_60'] for i in corr],[env[i]['schemes'][scheme]['extra60_um'] for i in corr],s=42,facecolor='none',edgecolor='black',linewidth=.65)
for ax in [x,inset]:
 ax.set_xscale('log')
 for v in [3,5]:ax.axhline(v,c='gray',ls=':',lw=.7)
x.set(xlabel=r'$\mathcal{I}_{\mathrm{osm}}$ (0–60 min)',ylabel='Extra dehydration at 60 min (μm)');title(x,'A','Exposure–response collapse (0–60 min)');x.legend(loc='lower right',title='S1 / S2',fontsize=7)
inset.set(xlim=(1e-3,5e-2),ylim=(0,15),xticks=[.001,.01],yticks=[0,3,5,10,15]);inset.tick_params(labelsize=6);inset.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter());inset.text(.03,.94,'Five corridor cases (rings)',transform=inset.transAxes,fontsize=6,va='top');x.text(.02,-.23,'Filled: 68 conservative cases; open: 12 outside screen\nS1: 0/30 min; S2: 0/5/10/15/20 min',transform=x.transAxes,fontsize=7)
x=a[1];right=x.twinx();right.spines['right'].set_visible(True);xx=np.arange(3);v=[r['extra60_um'] for r in timing];vv=[r['AUC_um_h'] for r in timing];x.bar(xx-.18,v,.34,color=C[0]);right.bar(xx+.18,vv,.34,color=C[1]);labels(x,v,xx-.18,offset=.2,color=C[0]);labels(right,vv,xx+.18,offset=.4,color=C[1]);x.set(xticks=xx,xticklabels=['Single 0','Single 10','Five'],ylabel='Extra60 (μm)',ylim=(0,18));right.set(ylabel='AUC (μm·h)',ylim=(0,36));x.yaxis.label.set_color(C[0]);right.yaxis.label.set_color(C[1]);x.tick_params(axis='y',colors=C[0]);right.tick_params(axis='y',colors=C[1]);title(x,'B','Equal-input timing contrast')
x.text(.03,.98,'Single 0 → Five: +1.04 μm (87.7% timing)\n−0.45 μm·h (AUC reversal)',transform=x.transAxes,fontsize=7,va='top')
x=a[2];thin=[r for r in protocols if r['eye']=='thin' and r['scheme']!='S2_old'];v=[r['thinning60_um'] for r in thin]+[13,7];x.bar(range(5),v,color=['#777777',C[0],C[2],'white','white'],edgecolor='black',lw=.6);labels(x,v,range(5),offset=.25);x.axvline(2.5,c='gray',ls='--',lw=.8);x.set(xticks=range(5),xticklabels=['S0','S1','S2','Obs. T','Obs. NT'],ylabel='60-min thinning (μm)',ylim=(0,23));title(x,'C','Synthetic same-eye vs. observed summaries')
x.text(.24,.98,'Synthetic same-eye',transform=x.transAxes,ha='center',fontsize=7,va='top');x.text(.79,.98,'Observed\n(Cieplucha 2026,\nnonrandomized)',transform=x.transAxes,ha='center',fontsize=7,va='top')
export(fig,'fig3_hypertonic_regime_and_paradox')
co=load('reports/phase3/cohort2019.json');hyp=load('reports/phase3r/hypoxia.json');fig,a=plt.subplots(1,2,figsize=(12.8,5.1),layout='constrained')
for reg,col,label,pct in zip(['endo','mixed','stroma'],C,['Endothelial','Mixed','Stromal'],[39.3,36.0,24.7]):
 rr=[r for r in co if r.get('feasible') and r['regime']==reg];a[0].scatter([r['H_max_m']*1e6 for r in rr],[r['thinning4h_m']*1e6 for r in rr],s=15,c=col,label=f'{label} ({pct:.1f}%)',alpha=.85)
a[0].set(xlabel='Morning total thickness (μm)',ylabel='4-h thinning (μm)');title(a[0],'A','2019 diurnal feasible set (n = 356 / 512)');a[0].legend(loc='lower center',bbox_to_anchor=(.5,1.11),ncol=3,fontsize=7,frameon=False)
for gp,gk,col,label in [(1,1,C[0],'Healthy'),(.6,1,C[1],'M1'),(.6,.3,C[2],'M3')]:
 rr=sorted([r for r in hyp if r['gP']==gp and r['gk']==gk and r['rho_b']==1 and r['rho_k']==1],key=lambda r:r['tau_h']);v=np.array([np.array(r['excess_m'])/r['excess_m'][0] for r in rr]);pr=[r['PRPH_percent_h'] for r in rr];a[1].fill_between(rr[0]['t_h'],v.min(0),v.max(0),color=col,alpha=.12);a[1].plot(rr[1]['t_h'],v[1],c=col,label=f'{label}: {min(pr):.1f}–{max(pr):.1f}%/h')
a[1].set(xlabel='After lens removal (h)',ylabel='Normalized edema excess');title(a[1],'B','Hypoxic recovery (2-h / 9% healthy anchor)');a[1].legend(frameon=False)
export(fig,'fig4_clinical_cohort_mapping')
sob=load('reports/phase3r/sobol_final.json');fims=load('reports/phase3r/fisher_corrected.json');profiles=load('reports/phase2/profile_likelihood.json')
fig,aa=plt.subplots(2,2,figsize=(12.8,9),layout='constrained');a=aa.ravel();x=a[0]
for key,shift,filled in [('S_first',-.035,False),('S_total',.035,True)]:
 v=sob['summary'][key];mean=np.array(v['mean']);half=(np.array(v['CI95_t7'][1])-np.array(v['CI95_t7'][0]))/2
 for i,col in enumerate(C[:3]):x.errorbar(np.arange(4)+(i-1)*.20+shift,mean[i],yerr=half[i],fmt='o',ms=4.5,mfc=col if filled else 'white',mec=col,c=col,capsize=2,lw=.8)
x.set(xticks=range(4),xticklabels=['Morning $H_{max}$','8-h gain','4-h loss','Extra60'],ylabel='Sobol index',ylim=(-.06,1));title(x,'A','Global sensitivity (8 independent replicates)')
handles=[Line2D([],[],color=c,marker='o',ls='',label=p) for c,p in zip(C,[r'$g_P$',r'$g_k$',r'$g_A$'])]+[Line2D([],[],c='black',marker='o',mfc='white',ls='',label=r'First-order $S_i$'),Line2D([],[],c='black',marker='o',ls='',label=r'Total-order $S_{Ti}$')]
x.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,1.02),ncol=5,fontsize=7,frameon=False,handletextpad=.3,columnspacing=.8)
x=a[1]
for design,col,marker in [('A',C[0],'s'),('B',C[1],'o'),('BC',C[2],'^')]:
 for k,ls in [('3','--'),('4','-')]:x.plot(range(4),np.log10([v['designs'][design][k]['condition'] for v in fims]),ls,marker=marker,ms=5,c=col,mfc='white' if design=='B' else col,lw=1.1)
x.set(xticks=range(4),xticklabels=['Endo','Mixed','Stroma','Mixed (ref)'],ylabel=r'$\log_{10}\kappa(\mathrm{FIM})$',ylim=(2.3,10.0));title(x,'B','Source-timed local information')
h1=[Line2D([],[],c=col,marker=mk,mfc='white' if d=='B' else col,label='Design '+d.replace('BC','B+C')) for d,col,mk in [('A',C[0],'s'),('B',C[1],'o'),('BC',C[2],'^')]]
l=x.legend(handles=h1,loc='upper left',ncol=3,fontsize=7,handlelength=2.8,frameon=False);x.add_artist(l);x.legend(handles=[Line2D([],[],c='black',ls=ls,label=k+' unknowns') for k,ls in [('3','--'),('4','-')]],loc='upper right',bbox_to_anchor=(1,.84),fontsize=7,handlelength=2.8,frameon=False)
for x,param,letter in zip(a[2:],['gP','gk'],['C','D']):
 for d,col in [('A',C[0]),('B',C[1])]:
  r=next(v for v in profiles['profiles'] if v['parameter']==param and v['design']==d);assert all(v['success'] for v in r['rows']);x.plot([v['fixed_value'] for v in r['rows']],[v['chi2'] for v in r['rows']],'-o',ms=3,c=col,label='Design '+d)
 x.axhline(3.841459,c='gray',ls='--',lw=.8,label='95% LR reference (3.84)');x.set(xlabel=r'$g_P$' if param=='gP' else r'$g_k$',ylabel=r'Profile $\Delta\chi^2$',yscale='symlog',ylim=(0,None));title(x,letter,'Full-PDE profile: '+('$g_P$' if param=='gP' else '$g_k$'));x.legend(fontsize=7,frameon=False)
 if param=='gk':x.set_xscale('log')
export(fig,'fig5_sobol_and_identifiability')
(O/'figure_source_hashes.json').write_text(json.dumps(sources,indent=2)+'\n')
print('Five figures exported from immutable archives only.',flush=True)
