"""Equal infinite-time input exposure: dose size versus pulse placement contrasts."""
import json
from pathlib import Path
import numpy as np
from cornea_model.refinement import RefinedModel
from cornea_model.phase2_scans import BASE_M3
from cornea_model.mechanisms import periodic,treatment
from cornea_model.transient import integrate
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'reports/phase3'
def main():
 d=json.loads((ROOT/'data/parameters_prior.json').read_text());m=RefinedModel(d,BASE_M3,160);c=periodic(m,fit=False,tolerance_m=1e-9,rtol=5e-8,atol=5e-10)
 times=np.unique(np.r_[np.linspace(0,14400,961),[0,720,1440,2160,2880]])
 control=integrate(m,c['morning_state'],14400,[(0,'H0-Open')],output_times=times,rtol=1e-8,atol=1e-10)
 rows=[]
 for label,pulses in [('single0',[(0,4e5)]),('single24',[(1440,4e5)]),('five',[(v*60,8e4) for v in [0,12,24,36,48]])]:
  r=integrate(m,c['morning_state'],14400,[(0,'H0-Open')],pulses=pulses,lambda_clear=np.log(2)/60,output_times=times,rtol=1e-8,atol=1e-10)
  row={'label':label,'status':r['status']}
  if r['status']=='PASS':
   gain=control['H_total_m']-r['H_total_m'];mask=times<=3600;row.update(extra60_um=float(np.interp(3600,times,gain)*1e6),AUC_um_h=float(np.trapezoid(gain,times)*1e6/3600),wmin=float(np.min(r['w_surface'][mask,0])),mass_max_m=float(np.max(abs(r['mass_residual_m']))))
   np.savez_compressed(OUT/(label+'.npz'),t_s=times,gain_m=gain,w_surface=r['w_surface'])
  rows.append(row)
 contrasts={}
 if all(r['status']=='PASS' for r in rows):
  for key in ['extra60_um','AUC_um_h']:
   total=rows[2][key]-rows[0][key];shift=rows[1][key]-rows[0][key];residual=rows[2][key]-rows[1][key]
   contrasts[key]={'five_minus_single0':total,'timing_shift_single24_minus_single0':shift,'fractionation_vs_centered_single':residual,'timing_fraction':shift/total if abs(total)>1e-12 else None,'fractionation_fraction':residual/total if abs(total)>1e-12 else None}
 (OUT/'timing.json').write_text(json.dumps({'rows':rows,'contrasts':contrasts,'caution':'Algebraic timing/fractionation contrasts, not a unique causal attribution to conductivity self-choking; nonlinear state trajectories differ.'},indent=2)+'\n')
if __name__=='__main__':main()
