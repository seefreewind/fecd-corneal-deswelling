"""Predeclared nested N512 then N1024 extension, unchanged original inputs/seeds/estimator."""
from core import *
import shutil

def cached_sob(theta):
 arg=('sobol',{'theta':theta});key=hashlib.sha256(json.dumps(arg).encode()).hexdigest()+'.json'
 for folder in ['phase3','phase2r']:
  p=ROOT/'reports'/folder/'cases'/key
  if p.exists():return json.loads(p.read_text())
 return sobjob(theta)

def protocols():
 old=json.loads((ROOT/'reports/phase3/constructed_baselines.json').read_text())
 rows=[]
 for label in ['thin','thick']:
  pars=old[label]['parameters'];gp,gk,drive,rb=pars
  m=RefinedModel(DOC,replace(BASE_M3,gP=gp,gk=gk,rho_A=1.,rho_k=1.,delta_C_open=drive),160,rho_b=rb)
  c=periodic(m,fit=False,tolerance_m=1e-9,rtol=5e-8,atol=5e-10)
  ts=np.arange(0,14401,15);control=integrate(m,c['morning_state'],14400,[(0,'H0-Open')],output_times=ts,rtol=1e-8,atol=1e-10)
  for scheme,times in [('S0',[]),('S1',[0,30]),('S2',[0,5,10,15,20]),('S2_old',[0,12,24,36,48])]:
   r=integrate(m,c['morning_state'],14400,[(0,'H0-Open')],pulses=[(v*60,5e4) for v in times],lambda_clear=np.log(2)/60,output_times=ts,rtol=1e-8,atol=1e-10)
   assert r['status']=='PASS'
   gain=control['H_total_m']-r['H_total_m'];rows.append({'eye':label,'scheme':scheme,'minutes':times,'baseline_um':c['H_max_m']*1e6,'night_um':c['overnight8h_m']*1e6,'thinning60_um':(c['H_max_m']-r['H_total_m'][240])*1e6,'extra60_um':gain[240]*1e6,'AUC_um_h':np.trapezoid(gain,ts)*1e6/3600,'mass_max_m':max(abs(r['mass_residual_m']))})
 save(OUT/'protocols.json',rows)
 h=[]
 for tau in [.5,1.,1.5]:
  amp=brentq(lambda a:hyp_run(a,tau*3600)['induced_fraction']-.09,0,20000,xtol=.01)
  for gp,gk,rb,rk in [(1.,1.,1.,1.),(.6,1.,1.,1.),(.6,.3,1.,1.),(.6,.3,2.,1.),(.6,.3,1.,.5)]:h.append(hyp_run(amp,tau*3600,gp,gk,rb,rk))
 save(OUT/'hypoxia.json',h);print('CLINICAL_PROTOCOL_FORWARDS_COMPLETE',flush=True)

def sobol_extension():
 for power in [9,10]:
  n=2**power;all_s=[]
  for seed in range(20261217,20261225):
   path=OUT/f'sobol_N{n}_{seed}.json'
   if path.exists():rows=json.loads(path.read_text())
   else:
    x=qmc.Sobol(6,scramble=True,seed=seed).random_base2(power);a,b=x[:,:3],x[:,3:];mats=[a,b]
    for i in range(3):
     ab=a.copy();ab[:,i]=b[:,i];mats.append(ab)
    x=np.array(mats);theta=np.empty_like(x);theta[:,:,0]=.2+.8*x[:,:,0];theta[:,:,1]=np.exp(np.log(.05)+np.log(40)*x[:,:,1]);theta[:,:,2]=.6+.9*x[:,:,2]
    with ProcessPoolExecutor(max_workers=4) as pool:rows=list(pool.map(cached_sob,theta.reshape(-1,3).tolist()))
    save(path,rows)
   y=np.array([r['outputs_um'] for r in rows]).reshape(5,n,4)
   all_s.append((sobol_indices(y,bootstrap=0),sobol_indices(y[:,:n//2],bootstrap=0)))
   print('SOBOL',n,seed,'COMPLETE',flush=True)
  summary={}
  for key in ['S_first','S_total']:
   a=np.array([v[0][key] for v in all_s]);b=np.array([v[1][key] for v in all_s]);mean=a.mean(0);se=a.std(0,ddof=1)/np.sqrt(8)
   summary[key]={'mean':mean,'SE':se,'CI95_t7':np.array([mean-t.ppf(.975,7)*se,mean+t.ppf(.975,7)*se]),'nested_mean_max_change':float(np.max(abs(mean-b.mean(0))))}
  result={'N':n,'summary':summary,'pass':all(v['nested_mean_max_change']<.015 for v in summary.values()),'protocol':'Unchanged Gate2R concept S2; numerical convergence exercise separate from corrected clinical timing'}
  save(OUT/f'sobol_summary_N{n}.json',result);save(OUT/'sobol_final.json',result)
  if result['pass']:break
if __name__=='__main__':
 save(OUT/'predeclared_extension.json',{'N_sequence':[512,1024],'stop_rule':'first nested comparison with both indices <.015; preserve original N256 failure','seeds':list(range(20261217,20261225)),'distribution_and_estimator':'unchanged Gate3','Phase4':False})
 protocols();sobol_extension();print('REVISION_FORWARD_COMPLETE',flush=True)
