"""Source-verified S2 timing over the original 80-point uncertainty envelope."""
from core import *
def main():
 rows=[]
 for alpha in [1.,.5,.25,.1]:
  m=RefinedModel(DOC,BASE_M3,160,alpha=alpha)
  c=periodic(m,fit=False,tolerance_m=1e-9,rtol=5e-8,atol=5e-10)
  ts=np.linspace(0,14400,241);control=integrate(m,c['morning_state'],14400,[(0,'H0-Open')],output_times=ts,rtol=5e-8,atol=5e-10)
  for amp in [5e4,1e5,1.5e5,2e5]:
   for half in [.5,1.,2.,5.,10.]:
    row={'alpha':alpha,'amplitude_Pa':amp,'half_life_min':half,'schemes':{}}
    for name,minutes in [('S1',[0,30]),('S2',[0,5,10,15,20]),('historical_S2',[0,12,24,36,48])]:
     times=np.unique(np.r_[ts,np.array(minutes)*60]);lam=np.log(2)/(half*60)
     r=integrate(m,c['morning_state'],14400,[(0,'H0-Open')],pulses=[(t*60,amp) for t in minutes],lambda_clear=lam,output_times=times,rtol=5e-8,atol=5e-10)
     v={'status':r['status']}
     if r['status']=='PASS':v.update(extra60_um=float((np.interp(3600,ts,control['H_total_m'])-np.interp(3600,times,r['H_total_m']))*1e6),mass_max_m=float(max(abs(r['mass_residual_m']))),I_osm_60=float(m.p['lp_epi']*m.sigma*sum(amp*(1-np.exp(-lam*(3600-t*60)))/lam for t in minutes)/m.thickness(c['morning_state'])))
     row['schemes'][name]=v
    rows.append(row);save(OUT/'corridor.json',rows)
 print('CORRIDOR_COMPLETE',flush=True)
if __name__=='__main__':main()
