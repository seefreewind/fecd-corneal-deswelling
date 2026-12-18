"""Final clinical protocol Sobol; historical computations remain unaltered."""
from core import *
import time
CORRECTED=OUT/'corrected_sobol_cases';CORRECTED.mkdir(exist_ok=True)
def source_treatment(model,morning,scheme='S0',amplitude_Pa=2e5,half_life_min=1.,rtol=2e-7,atol=2e-9):
 minutes={'S0':[],'S1':[0,30],'S2':[0,5,10,15,20],'S3':[0]}[scheme]
 factor=7.5 if scheme=='S3' else 1.
 requested=np.linspace(0,14400,81)
 result=integrate(model,morning,14400,[(0,'H0-Open')],pulses=[(v*60,amplitude_Pa) for v in minutes],lambda_clear=np.log(2)/(half_life_min*60*factor),output_times=requested,rtol=rtol,atol=atol)
 if result['status']=='PASS':
  # The event solver adds exact event timestamps. Compare observation arrays
  # on identical requested times without discarding the event audit records.
  original_times=result['t_s'];idx=np.array([np.argmin(abs(original_times-v)) for v in requested])
  assert np.max(abs(original_times[idx]-requested))<1e-8
  result['mass_max_all_event_times']=float(max(abs(result['mass_residual_m'])))
  for key,value in list(result.items()):
   if isinstance(value,np.ndarray) and value.ndim>0 and len(value)==len(original_times):result[key]=value[idx]
 return result
def job(theta):
 arg=('sobol',{'theta':theta});key=hashlib.sha256(json.dumps(arg).encode()).hexdigest()+'.json';p=CORRECTED/key
 if p.exists():return json.loads(p.read_text())
 # The batch job's cache is redirected to its own source-protocol directory.
 priorrun.OUT=OUT/'corrected_sobol';(priorrun.OUT/'cases').mkdir(exist_ok=True,parents=True)
 priorrun.treatment=source_treatment
 state_file=OUT/'morning_states'/(hashlib.sha256(json.dumps(theta).encode()).hexdigest()+'.json')
 if state_file.exists():
  state=json.loads(state_file.read_text());model=RefinedModel(DOC,replace(BASE_M3,gP=theta[0],gk=theta[1],gA=theta[2]),160)
  control=source_treatment(model,np.asarray(state['w']),'S0',1e5,1.,rtol=5e-8,atol=5e-10)
  treated=source_treatment(model,np.asarray(state['w']),'S2',1e5,1.,rtol=5e-8,atol=5e-10)
  metric=treatment_metrics(control,treated);assert metric['status']=='PASS'
  result={'outputs_um':state['outputs_um']+[metric['extra60_m']*1e6],'H_max_m':state['outputs_um'][0]*1e-6,'treatments':{'S2':metric},'exact_morning_state_reused':True}
 else:result=priorrun.job(arg)
 result['protocol_minutes']=[0,5,10,15,20]
 # Fix exposure metadata calculated by the historical batch wrapper.
 lam=np.log(2)/60
 model=RefinedModel(DOC,replace(BASE_M3,gP=theta[0],gk=theta[1],gA=theta[2]),160)
 result['treatments']['S2']['I_osm_60']=float(model.p['lp_epi']*model.sigma*sum(1e5*(1-np.exp(-lam*(3600-v*60)))/lam for v in [0,5,10,15,20])/(result['H_max_m']-model.p['nonstromal_thickness']))
 nested=OUT/'corrected_sobol/cases'/key
 if nested.exists():save(nested,result)
 save(p,result);return result

def main():
 # Independent source-protocol forward work may use otherwise idle CPU cores.
 # The historical eight repeats continue uninterrupted.
 save(OUT/'corrected_sobol_predeclaration.json',{'seeds':list(range(20261217,20261225)),'N':[512,1024],'stop':'both nested mean max changes<.015; CI halfwidth separately reported, no unspecified precision cutoff invented','protocol_minutes':[0,5,10,15,20],'historical_N256_and_concept_results_retained':True})
 for power in [9,10]:
  n=2**power;all_s=[]
  for seed in range(20261217,20261225):
   path=OUT/f'corrected_sobol_N{n}_{seed}.json'
   if path.exists():rows=json.loads(path.read_text())
   else:
    x=qmc.Sobol(6,scramble=True,seed=seed).random_base2(power);a,b=x[:,:3],x[:,3:];mats=[a,b]
    for i in range(3):
     ab=a.copy();ab[:,i]=b[:,i];mats.append(ab)
    x=np.array(mats);theta=np.empty_like(x);theta[:,:,0]=.2+.8*x[:,:,0];theta[:,:,1]=np.exp(np.log(.05)+np.log(40)*x[:,:,1]);theta[:,:,2]=.6+.9*x[:,:,2]
    with ProcessPoolExecutor(max_workers=8) as pool:rows=list(pool.map(job,theta.reshape(-1,3).tolist()))
    save(path,rows)
   y=np.array([r['outputs_um'] for r in rows]).reshape(5,n,4);all_s.append((sobol_indices(y,bootstrap=0),sobol_indices(y[:,:n//2],bootstrap=0)))
   print('SOURCE_PROTOCOL_SOBOL',n,seed,'COMPLETE',flush=True)
  summary={}
  for key in ['S_first','S_total']:
   full=np.array([v[0][key] for v in all_s]);half=np.array([v[1][key] for v in all_s]);mean=full.mean(0);se=full.std(0,ddof=1)/np.sqrt(8);hw=t.ppf(.975,7)*se
   summary[key]={'mean':mean,'SE':se,'CI95_t7':np.array([mean-hw,mean+hw]),'CI_halfwidth_max':float(hw.max()),'nested_mean_max_change':float(np.max(abs(mean-half.mean(0)))),'replicate_max_change':float(np.max(abs(full-half)))}
  result={'N':n,'PDE_count':8*5*n,'repeats':8,'protocol_minutes':[0,5,10,15,20],'summary':summary,'pass':all(v['nested_mean_max_change']<.015 for v in summary.values())}
  save(OUT/f'corrected_sobol_summary_N{n}.json',result)
  # Serialize final promotion after every historical repeat has finished.
  while True:
   try:os.kill(1946,0);time.sleep(20)
   except ProcessLookupError:break
  historical_n=json.loads((OUT/'sobol_final.json').read_text())['N']
  save(OUT/'sobol_final.json',result)
  if result['pass'] and not (n==512 and historical_n==1024):break
 print('SOURCE_PROTOCOL_FINAL_COMPLETE',flush=True)
if __name__=='__main__':main()
