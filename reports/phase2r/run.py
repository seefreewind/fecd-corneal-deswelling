"""Reproducible Gate2R real-PDE batches with per-case checkpoints."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['VECLIB_MAXIMUM_THREADS']='1'
import json
import hashlib
from pathlib import Path
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import qmc, t
from cornea_model.refinement import RefinedModel, spectral_control
from cornea_model.mechanisms import Mechanism, periodic, treatment, treatment_metrics
from cornea_model.phase2_scans import BASE_M3
from cornea_model.identifiability import sobol_indices
from cornea_model.transient import integrate
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'reports/phase2r'
DOC=json.loads((ROOT/'data/parameters_prior.json').read_text())
PRIOR='a3f1e01690414c25a305c31468c01870c6b3ab037b303dcef307229f31a2b511'

def save(path,data):
    def convert(v):
        if isinstance(v,np.ndarray):return v.tolist()
        if isinstance(v,np.generic):return v.item()
        raise TypeError(type(v).__name__)
    path.write_text(json.dumps(data,default=convert,indent=2,allow_nan=False)+'\n')

def job(arg):
    kind,pars=arg
    key=hashlib.sha256(json.dumps(arg).encode()).hexdigest()
    path=OUT/'cases'/f'{key}.json'
    if path.exists():return json.loads(path.read_text())
    if kind=='spectral':
        model=RefinedModel(DOC,Mechanism(**pars),160);result=spectral_control(model)
    else:
        theta=pars.get('theta',[.6,1.,1.]);mech=replace(BASE_M3,gP=theta[0],gk=theta[1],gA=theta[2],delta_C_open=pars.get('drive',8.))
        if kind=='b':mech=replace(mech,rho_A=1.,rho_k=1.)
        model=RefinedModel(DOC,mech,160,alpha=pars.get('alpha',1.),rho_b=pars.get('rho_b',1.))
        cycle=periodic(model,fit=False,rtol=5e-8,atol=5e-10,tolerance_m=1e-9)
        if cycle['status']!='PERIODIC':raise ValueError(cycle['status'])
        result={k:cycle[k] for k in ['H_max_m','overnight8h_m','thinning4h_m','delta_w_morning','posterior_night_fraction']}
        if kind=='b':pass
        else:
            control=treatment(model,cycle['morning_state'],'S0',rtol=5e-8,atol=5e-10)
            amplitude=pars.get('amp',1e5);half=pars.get('half',1.)
            schemes=pars.get('schemes',['S2'])
            result['treatments']={}
            for scheme in schemes:
                if scheme=='single':times=[0]
                elif scheme=='two':times=[0,30]
                elif scheme=='five':times=[0,12,24,36,48]
                else:times=None
                amp=amplitude if times is None else pars['total']/len(times)
                if times is None:
                    treated=treatment(model,cycle['morning_state'],scheme,amp,half,rtol=5e-8,atol=5e-10)
                    times=[0,30] if scheme=='S1' else [0,12,24,36,48]
                else:
                    treated=integrate(model,cycle['morning_state'],14400,[(0,'H0-Open')],pulses=[(v*60,amp) for v in times],lambda_clear=np.log(2)/(half*60),rtol=5e-8,atol=5e-10,output_times=np.unique(np.r_[np.linspace(0,14400,241),np.array(times)*60]))
                metric=treatment_metrics(control,treated) if scheme not in ['single','two','five'] else None
                if times is not None and scheme in ['single','two','five']:
                    if treated['status']=='PASS':
                        # interpolate separately sampled thickness at exactly 60 min.
                        tt=treated.get('t_s',treated.get('t'))
                        metric={'status':'PASS','extra60_m':float(np.interp(3600,control.get('t_s',control.get('t')),control['H_total_m'])-np.interp(3600,tt,treated['H_total_m']))}
                    else:metric={'status':treated['status']}
                if metric is None:metric=treatment_metrics(control,treated)
                if treated['status']=='PASS':
                    ws=np.asarray(treated['w_surface'])[np.asarray(treated['t_s'])<=3600,0];wi=float(model.surface_w(cycle['morning_state'],0,'H0-Open')[0])
                    metric['wmin_surface']=float(min(ws));metric['B_ratio']=float((min(ws)/wi)**4)
                lam=np.log(2)/(half*60)
                metric['I_osm_60']=float(model.p['lp_epi']*model.sigma*sum(amp*(1-np.exp(-lam*(3600-v*60)))/lam for v in times)/model.thickness(cycle['morning_state']))
                result['treatments'][scheme]=metric
            if kind in ['sobol','obs']:
                extra=result['treatments']['S2']
                if extra['status']!='PASS':raise ValueError('Safe dose failed')
                result['outputs_um']=[result['H_max_m']*1e6,result['overnight8h_m']*1e6,result['thinning4h_m']*1e6,extra['extra60_m']*1e6]
                if kind=='obs':
                    wake=cycle['wake'];idx=np.arange(0,41,8)
                    edges=np.linspace(0,1,161);aw=np.maximum(0,np.minimum(edges[1:],1/3)-edges[:-1])
                    j=model.p['dry_mass_area']*(1/model.p['rho_s']+wake['w'][idx]/model.p['rho_w'])
                    asym=(wake['H_stroma_m'][idx]-3*(j@aw))*1e6
                    result['obs']=np.r_[wake['H_total_m'][idx]*1e6,asym,extra['extra60_m']*1e6].tolist()
    result['inputs']=pars;save(path,result);return result

def batch(name,jobs):
    with ProcessPoolExecutor(max_workers=4) as pool:rows=list(pool.map(job,jobs))
    save(OUT/(name+'.json'),rows);print(name,'COMPLETE',len(rows),flush=True);return rows

def main():
    assert hashlib.sha256((ROOT/'data/parameters_prior.json').read_bytes()).hexdigest()==PRIOR
    contract=json.loads((OUT/'checkpoint_contract.json').read_text())
    for filename,digest in contract.items():
        assert hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()==digest, f'Checkpoint code mismatch: {filename}; rerun with a fresh case directory'
    (OUT/'cases').mkdir(exist_ok=True)
    grid=json.loads((ROOT/'reports/phase2/m3_grid.json').read_text())['result']['grid']
    batch('spectral',[('spectral',r['mechanism']) for r in grid])
    batch('b_contrast',[('b',{'rho_b':b}) for b in [1.,1.5,2.,3.]])
    batch('equal_impulse',[('dose',{'total':total,'amp':total,'half':1.,'schemes':['single','two','five']}) for total in [2e5,4e5]])
    batch('envelope',[('dose',{'alpha':a,'amp':amp,'half':half,'schemes':['S1','S2']}) for a in [1.,.5,.25,.1] for amp in [5e4,1e5,1.5e5,2e5] for half in [.5,1.,2.,5.,10.]])
    truths=[[.6,2.,1.5],[.6,.9563524997900372,.6],[.6,.10456395525912732,1.],[.6,.9563524997900372,1.]]
    fims=[]
    for theta in truths:
        base=np.r_[theta,8.];jobs=[]
        for i in range(4):
            for sign in [-1,1]:
                v=base.copy();v[i]*=np.exp(sign*.005);jobs.append(('obs',{'theta':v[:3].tolist(),'drive':v[3]}))
        vals=batch('fim_stencils_'+str(len(fims)),jobs);jac=np.stack([(np.array(vals[2*i+1]['obs'])-vals[2*i]['obs'])/.01 for i in range(4)],axis=1)
        designs={}
        for name,idx in [('A',np.arange(6)),('B',np.arange(12)),('BC',np.arange(13))]:
            sig=np.r_[np.full(6,2.),np.full(6,2*np.sqrt(5)),2*np.sqrt(2)][idx]
            designs[name]={}
            for k in [3,4]:
                j=jac[idx,:k]/sig[:,None];f=j.T@j;e=np.linalg.eigvalsh(f);cov=np.linalg.inv(f)
                designs[name][str(k)]={'FIM':f,'eigenvalues':e,'condition':float(e[-1]/e[0]),'CRLB_sd':np.sqrt(np.diag(cov))*base[:k]}
        fims.append({'truth':base,'designs':designs})
    save(OUT/'fisher.json',fims)
    all_s=[]
    for seed in [20261217,20261218,20261219,20261220]:
        x=qmc.Sobol(6,scramble=True,seed=seed).random_base2(8);a,b=x[:,:3],x[:,3:];mats=[a,b]
        for i in range(3):
            ab=a.copy();ab[:,i]=b[:,i];mats.append(ab)
        x=np.array(mats);theta=np.empty_like(x);theta[:,:,0]=.2+.8*x[:,:,0];theta[:,:,1]=np.exp(np.log(.05)+np.log(40)*x[:,:,1]);theta[:,:,2]=.6+.9*x[:,:,2]
        rows=batch('sobol_'+str(seed),[('sobol',{'theta':v.tolist()}) for v in theta.reshape(-1,3)])
        y=np.array([r['outputs_um'] for r in rows]).reshape(5,256,4)
        all_s.append({'full':sobol_indices(y,bootstrap=0),'half':sobol_indices(y[:,:128],bootstrap=0)})
    summary={}
    for key in ['S_first','S_total']:
        full=np.array([s['full'][key] for s in all_s]);half=np.array([s['half'][key] for s in all_s]);mean=full.mean(0);se=full.std(0,ddof=1)/2
        summary[key]={'mean':mean,'SE_across_4_scrambles':se,'CI95_t3':np.array([mean-t.ppf(.975,3)*se,mean+t.ppf(.975,3)*se]),'max_nested_mean_change':float(np.max(abs(mean-half.mean(0)))),'max_individual_change':float(np.max(abs(full-half)))}
    save(OUT/'sobol_summary.json',summary);print('ALL_BATCHES_COMPLETE',flush=True)
if __name__=='__main__':main()
