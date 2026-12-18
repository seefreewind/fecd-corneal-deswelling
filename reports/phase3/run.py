"""Gate3 real forward/history-matching batches; no clinical point curves."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['VECLIB_MAXIMUM_THREADS']='1'
import sys,json,hashlib
from pathlib import Path
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import qmc,t
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'reports/phase3'
from cornea_model.refinement import RefinedModel,spectral_control
from cornea_model.mechanisms import Mechanism,periodic,equilibrium,treatment,treatment_metrics
from cornea_model.phase2_scans import BASE_M3
from cornea_model.transient import integrate
from cornea_model.identifiability import sobol_indices
# Import using an explicit module name to avoid this script's __main__ identity.
import importlib.util
spec=importlib.util.spec_from_file_location('gate2r_batch',ROOT/'reports/phase2r/run.py')
priorrun=importlib.util.module_from_spec(spec);spec.loader.exec_module(priorrun)
DOC=json.loads((ROOT/'data/parameters_prior.json').read_text())

def save(p,x):
 def default(v):
  if isinstance(v,np.ndarray):return v.tolist()
  if isinstance(v,np.generic):return v.item()
  raise TypeError(type(v).__name__)
 p.write_text(json.dumps(x,default=default,indent=2,allow_nan=False)+'\n')

def sobjob(theta):
 priorrun.OUT=OUT
 return priorrun.job(('sobol',{'theta':theta}))

def cohortjob(pars):
 path=OUT/'cases'/('cohort_'+hashlib.sha256(json.dumps(pars).encode()).hexdigest()+'.json')
 if path.exists():return json.loads(path.read_text())
 gp,gk,drive,rhob=pars
 m=RefinedModel(DOC,replace(BASE_M3,gP=gp,gk=gk,rho_A=1.,rho_k=1.,delta_C_open=drive),160,rho_b=rhob)
 c=periodic(m,fit=False,tolerance_m=1e-9,rtol=5e-8,atol=5e-10)
 r={'parameters':pars,'status':c['status']}
 if c['status']=='PERIODIC':
  for k in ['H_max_m','overnight8h_m','thinning1h_m','thinning4h_m','posterior_night_fraction']:r[k]=c[k]
  r['feasible']=560e-6<=c['H_max_m']<=700e-6 and 31e-6<=c['thinning4h_m']<=58e-6
  edges=np.linspace(0,1,161);aw=np.maximum(0,np.minimum(edges[1:],1/3)-edges[:-1]);dw=c['morning_state']-c['wake']['w'][-1]
  r['posterior_four_hour_fraction']=float(1-(dw@aw)/np.mean(dw))
  if r['feasible']:
   r['control']=spectral_control(m)
   eta=r['control']['eta'];r['regime']='endo' if eta<.35 else 'stroma' if eta>.65 else 'mixed'
 save(path,r);return r

def dosejob(pars):
 gp,gk,drive,rhob=pars
 m=RefinedModel(DOC,replace(BASE_M3,gP=gp,gk=gk,rho_A=1.,rho_k=1.,delta_C_open=drive),160,rho_b=rhob)
 c=periodic(m,fit=False,tolerance_m=1e-9,rtol=5e-8,atol=5e-10);control=treatment(m,c['morning_state'],'S0')
 results={'parameters':pars,'Hmax_m':c['H_max_m'],'night_m':c['overnight8h_m'],'S0_60_m':c['H_max_m']-control['H_total_m'][20],'treatments':{}}
 for s in ['S1','S2']:
  tr=treatment(m,c['morning_state'],s,5e4,1.)
  results['treatments'][s]=treatment_metrics(control,tr)
 return results

class HypoxicModel(RefinedModel):
 def load(self,x,time):
  # Spatially uniform effective load; source active during exposure and then off.
  return np.full_like(np.asarray(x),self.load_amplitude*np.exp(-time/self.clearance_s))

def hyp_run(amplitude,tau,gp=1.,gk=1.,rho_b=1.,rho_k=1.):
 m=HypoxicModel(DOC,Mechanism(gP=gp,gk=gk,rho_k=rho_k,delta=.01),160,rho_b=rho_b)
 m.load_amplitude=0.;m.clearance_s=tau
 w,_=equilibrium(m);hbase=m.thickness(w)+m.p['nonstromal_thickness']
 # One-hour synthetic induction; do not claim measured contact-lens protocol.
 # dL/dt=S-L/tau, constant source from initially zero L.
 original=m.load
 m.load=lambda x,time:np.full_like(np.asarray(x),amplitude*(1-np.exp(-time/tau)))
 pre=integrate(m,w,3600,[(0,'H0-Closed')],output_times=np.linspace(0,3600,25),rtol=5e-8,atol=5e-10)
 if pre['status']!='PASS':raise ValueError(pre['status'])
 m.load=original;m.load_amplitude=amplitude*(1-np.exp(-3600/tau))
 post=integrate(m,pre['w'][-1],14400,[(0,'H0-Open')],output_times=np.linspace(0,14400,81),rtol=5e-8,atol=5e-10)
 if post['status']!='PASS':raise ValueError(post['status'])
 excess=post['H_total_m']-hbase
 fit=excess>excess[0]*.01
 k=-np.polyfit(post['t_s'][fit]/3600,np.log(excess[fit]/excess[0]),1)[0]
 return {'amplitude_Pa':amplitude,'tau_h':tau/3600,'gP':gp,'gk':gk,'rho_b':rho_b,'rho_k':rho_k,'induced_fraction':float(excess[0]/hbase),'PRPH_percent_h':float(100*(1-np.exp(-k))),'mass_max_m':float(max(np.max(abs(pre['mass_residual_m'])),np.max(abs(post['mass_residual_m'])))),'t_h':post['t_s']/3600,'H_m':post['H_total_m'],'excess_m':excess,'Hbaseline_m':hbase}

def main():
 assert hashlib.sha256((ROOT/'data/parameters_prior.json').read_bytes()).hexdigest()=='a3f1e01690414c25a305c31468c01870c6b3ab037b303dcef307229f31a2b511'
 (OUT/'cases').mkdir(exist_ok=True)
 all_s=[]
 for seed in range(20261217,20261225):
  old=ROOT/f'reports/phase2r/sobol_{seed}.json';path=OUT/f'sobol_{seed}.json'
  if old.exists():rows=json.loads(old.read_text())
  elif path.exists():rows=json.loads(path.read_text())
  else:
   x=qmc.Sobol(6,scramble=True,seed=seed).random_base2(8);a,b=x[:,:3],x[:,3:];mats=[a,b]
   for i in range(3):
    ab=a.copy();ab[:,i]=b[:,i];mats.append(ab)
   x=np.array(mats);theta=np.empty_like(x);theta[:,:,0]=.2+.8*x[:,:,0];theta[:,:,1]=np.exp(np.log(.05)+np.log(40)*x[:,:,1]);theta[:,:,2]=.6+.9*x[:,:,2]
   with ProcessPoolExecutor(max_workers=4) as pool:rows=list(pool.map(sobjob,theta.reshape(-1,3).tolist()))
   save(path,rows)
  y=np.array([r['outputs_um'] for r in rows]).reshape(5,256,4);all_s.append((sobol_indices(y,bootstrap=0),sobol_indices(y[:,:128],bootstrap=0)))
  print('SOBOL',seed,'COMPLETE',flush=True)
 summary={}
 for key in ['S_first','S_total']:
  a=np.array([v[0][key] for v in all_s]);b=np.array([v[1][key] for v in all_s]);mean=a.mean(0);se=a.std(0,ddof=1)/np.sqrt(8)
  summary[key]={'mean':mean,'SE':se,'CI95_t7':np.array([mean-t.ppf(.975,7)*se,mean+t.ppf(.975,7)*se]),'nested_mean_max_change':float(np.max(abs(mean-b.mean(0)))),'replicate_max_change':float(np.max(abs(a-b)))}
 save(OUT/'sobol_summary.json',summary)
 x=qmc.LatinHypercube(4,seed=20261225).random(512);points=np.column_stack([.25+.65*x[:,0],np.exp(np.log(.1)+np.log(20)*x[:,1]),3+5*x[:,2],np.array([1.,2.,3.])[np.minimum((x[:,3]*3).astype(int),2)]])
 with ProcessPoolExecutor(max_workers=4) as pool:cohort=list(pool.map(cohortjob,points.tolist()))
 save(OUT/'cohort2019.json',cohort);print('COHORT_COMPLETE',flush=True)
 feasible=[r for r in cohort if r.get('feasible')]
 # Pick multiple near-21um synthetic eyes, not a fitted clinical individual.
 near=sorted([r for r in cohort if r['status']=='PERIODIC'],key=lambda r:abs(r['overnight8h_m']-21e-6))[:12]
 with ProcessPoolExecutor(max_workers=4) as pool:doses=list(pool.map(dosejob,[r['parameters'] for r in near]))
 save(OUT/'counterfactual_drug.json',doses)
 pairs=[]
 for a in doses:
  for b in doses:
   diff=(b['Hmax_m']-a['Hmax_m'])*1e6
   if 11<=diff<=16:pairs.append({'thin':a['parameters'],'thick':b['parameters'],'baseline_offset_um':diff,'natural60_difference_um':(b['S0_60_m']-a['S0_60_m'])*1e6})
 save(OUT/'baseline_counterfactual.json',pairs)
 # Pure gP contrast can always be evaluated even when coarse cohort pairs miss the requested offset.
 base=min(doses,key=lambda r:abs(r['Hmax_m']-615e-6));p=base['parameters']
 def h(gp):return dosejob([gp,*p[1:]])['Hmax_m']-(base['Hmax_m']+11e-6)
 try:
  gp=brentq(h,.25,.9,xtol=1e-5);thick=dosejob([gp,*p[1:]]);save(OUT/'matched_baseline_counterfactual.json',{'thin':base,'thick':thick,'baseline_offset_um':(thick['Hmax_m']-base['Hmax_m'])*1e6,'natural60_difference_um':(thick['S0_60_m']-base['S0_60_m'])*1e6,'interpretation':'Synthetic nonrandom baseline scenario, not causal decomposition of observed 13 vs7'})
 except ValueError as exc:save(OUT/'matched_baseline_counterfactual.json',{'status':'NO_BRACKET','reason':str(exc)})
 h=[]
 for tau in [.5,1.,1.5]:
  seconds=tau*3600
  def anchor(amp):return hyp_run(amp,seconds)['induced_fraction']-.07
  low=anchor(0.);high=anchor(15000.)
  if low*high>0:h.append({'status':'ANCHOR_NOT_BRACKETED','tau_h':tau,'low':low,'high':high});continue
  amp=brentq(anchor,0,15000,xtol=.01)
  for gp,gk,rhob,rhok in [(1.,1.,1.,1.),(.6,1.,1.,1.),(.6,.3,1.,1.),(.6,.3,2.,1.),(.6,.3,1.,.5)]:h.append(hyp_run(amp,seconds,gp,gk,rhob,rhok))
 save(OUT/'hypoxia.json',h);print('ALL_FORWARD_COMPLETE',flush=True)
if __name__=='__main__':main()
