"""Construct virtual-eye baseline scenarios; not patient parameter estimation."""
from run import *
if __name__=='__main__':
 rows=[]
 previous=json.loads((OUT/'constructed_baselines.json').read_text())['candidates'] if (OUT/'constructed_baselines.json').exists() else []
 # Boundary-drive extensions are explicit synthetic counterfactuals, not F2019 samples.
 for drive in [1.5,2.0,2.3,2.5]:
  cached=next((r for r in previous if r['parameters'][2]==drive),None)
  if cached is not None:
   rows.append(cached);continue
  def h(gp):return dosejob([gp,1.,drive,2.])['Hmax_m']-615e-6
  gp=brentq(h,.25,.9,xtol=1e-5);thin=dosejob([gp,1.,drive,2.])
  rows.append(thin)
 thin=min(rows,key=lambda r:abs(r['night_m']-21e-6));p=thin['parameters']
 def h(gp):return dosejob([gp,*p[1:]])['Hmax_m']-626e-6
 gp=brentq(h,.25,.9,xtol=1e-5);thick=dosejob([gp,*p[1:]])
 save(OUT/'constructed_baselines.json',{'candidates':rows,'thin':thin,'thick':thick,'baseline_offset_um':(thick['Hmax_m']-thin['Hmax_m'])*1e6,'natural60_difference_um':(thick['S0_60_m']-thin['S0_60_m'])*1e6,'tag':'CONSTRUCTED_BASELINE_SCENARIO_NOT_COHORT_FIT','drive_extension':'1.5/2/2.3/2.5mOsm counterfactual; not within F2019 scan range; tissue priors unchanged','target':'Virtual baseline615/626um only; no clinical curve or cohort objective function'})
 print('CONSTRUCTED_BASELINES_COMPLETE',flush=True)
