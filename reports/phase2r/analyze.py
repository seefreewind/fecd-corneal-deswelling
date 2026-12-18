"""Gate2R conditional diagnostics: never manufacture requested conclusions."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from run import OUT, ROOT, job, save

def main():
    spec=json.loads((OUT/'spectral.json').read_text());crit=[]
    for gp in [.2,.4,.6,.8,1.]:
        for ga in [.6,1.,1.5]:
            rows=sorted([r for r in spec if r['inputs']['gP']==gp and r['inputs']['gA']==ga],key=lambda r:r['inputs']['gk'])
            for target in [.35,.5,.65]:
                for a,b in zip(rows,rows[1:]):
                    if (a['eta']-target)*(b['eta']-target)>0:continue
                    def fun(logk):
                        p=dict(a['inputs']);p['gk']=float(np.exp(logk));return job(('spectral',p))['eta']-target
                    root=brentq(fun,np.log(a['inputs']['gk']),np.log(b['inputs']['gk']),xtol=1e-5)
                    p=dict(a['inputs']);p['gk']=float(np.exp(root));result=job(('spectral',p));crit.append({'gp':gp,'ga':ga,'target':target,**result})
    save(OUT/'critical_D1.json',crit)
    thresholds={str(t):float(np.median([r['D1'] for r in crit if r['target']==t])) for t in [.35,.5,.65]}
    def label(value,low,high):return 0 if value<low else 2 if value>high else 1
    agreement=sum(label(r['D1'],thresholds['0.35'],thresholds['0.65'])==label(r['eta'],.35,.65) for r in spec)
    old=sum(label(r['D1'],.5,2.)==label(r['eta'],.35,.65) for r in spec)
    save(OUT/'calibration.json',{'conditional_roots':len(crit),'median_D1_thresholds':thresholds,'global_median_agreement':agreement,'old_geometric_agreement':old,'N':len(spec),'half_control_ratio_to_pi2_over4':[r['D1']/(np.pi**2/4) for r in crit if r['target']==.5]})
    env=json.loads((OUT/'envelope.json').read_text());corridor=[];fail=[]
    for r in env:
        a,b=r['treatments']['S1'],r['treatments']['S2']
        if a['status']!='PASS' or b['status']!='PASS':fail.append(r);continue
        if a['extra60_m']<3e-6 and b['extra60_m']>=5e-6:corridor.append(r)
    save(OUT/'corridor.json',{'matching_cases':corridor,'failed_cases':fail,'total':len(env)})
    old=json.loads((ROOT/'reports/phase2/regime_map_data.json').read_text())['result']['rows'];limits=[]
    for r in old:
        amp=r['amplitude_Pa'];half=r['base_half_life_min']*(7.5 if r['scheme']=='S3' else 1.)
        times={'S1':[0,30],'S2':[0,12,24,36,48],'S3':[0]}[r['scheme']]
        peak=max(sum(amp*2**(-(tj-ti)/half) for ti in times if ti<=tj) for tj in times)
        limits.append({'status':r['status'],'peak_u_Pa':peak,'approx_bound_exceeded':.79*(peak+8*8.31446261815324*308.15)>241000-2670,'gk':r['gk']})
    save(OUT/'domain_audit.json',{'cases':limits,'caution':'Boundary dry condition is q-dependent; no equivalence between approximate zero-flux bound and discrete interface failure is assumed. Surface inverse failure does not prove interior B=0.'})
    print('ANALYSIS_COMPLETE',flush=True)
if __name__=='__main__':main()
