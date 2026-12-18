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
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'reports/phase3r'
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
 pre=integrate(m,w,7200,[(0,'H0-Closed')],output_times=np.linspace(0,7200,49),rtol=5e-8,atol=5e-10)
 if pre['status']!='PASS':raise ValueError(pre['status'])
 m.load=original;m.load_amplitude=amplitude*(1-np.exp(-7200/tau))
 post=integrate(m,pre['w'][-1],14400,[(0,'H0-Open')],output_times=np.linspace(0,14400,81),rtol=5e-8,atol=5e-10)
 if post['status']!='PASS':raise ValueError(post['status'])
 excess=post['H_total_m']-hbase
 fit=excess>excess[0]*.01
 k=-np.polyfit(post['t_s'][fit]/3600,np.log(excess[fit]/excess[0]),1)[0]
 return {'amplitude_Pa':amplitude,'tau_h':tau/3600,'gP':gp,'gk':gk,'rho_b':rho_b,'rho_k':rho_k,'induced_fraction':float(excess[0]/hbase),'PRPH_percent_h':float(100*(1-np.exp(-k))),'mass_max_m':float(max(np.max(abs(pre['mass_residual_m'])),np.max(abs(post['mass_residual_m'])))),'t_h':post['t_s']/3600,'H_m':post['H_total_m'],'excess_m':excess,'Hbaseline_m':hbase}


# Preserve exact periodic morning states during newly executed historical cases.
# This cache changes no solver tolerances or physics; source-protocol dosing can
# reuse the converged state rather than recomputing identical tissue cycles.
_original_periodic_for_cache=priorrun.periodic
def _save_morning_state(model,*args,**kwargs):
 result=_original_periodic_for_cache(model,*args,**kwargs)
 if result.get('status')=='PERIODIC' and model.n==160 and model.mechanism.delta_C_open==8. and model.mechanism.rho_A==BASE_M3.rho_A and model.mechanism.rho_k==BASE_M3.rho_k:
  theta=[model.mechanism.gP,model.mechanism.gk,model.mechanism.gA]
  key=hashlib.sha256(json.dumps(theta).encode()).hexdigest()
  directory=ROOT/'reports/phase3r/morning_states';directory.mkdir(exist_ok=True)
  save(directory/(key+'.json'),{'theta':theta,'w':result['morning_state'],'outputs_um':[result['H_max_m']*1e6,result['overnight8h_m']*1e6,result['thinning4h_m']*1e6],'periodic_tolerance_m':kwargs.get('tolerance_m')})
 return result
priorrun.periodic=_save_morning_state
