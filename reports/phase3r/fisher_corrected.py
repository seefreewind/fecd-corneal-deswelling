"""Same synthetic observation/noise designs, corrected source S2 protocol."""
from corrected_sobol import *
def main():
 folder=OUT/'fisher_source';(folder/'cases').mkdir(exist_ok=True,parents=True);priorrun.OUT=folder;priorrun.treatment=source_treatment
 old=json.loads((ROOT/'reports/phase2r/fisher.json').read_text());fims=[]
 for row in old:
  base=np.array(row['truth']);vals=[]
  for i in range(4):
   for sign in [-1,1]:
    v=base.copy();v[i]*=np.exp(sign*.005);vals.append(priorrun.job(('obs',{'theta':v[:3].tolist(),'drive':v[3]})))
  jac=np.stack([(np.array(vals[2*i+1]['obs'])-vals[2*i]['obs'])/.01 for i in range(4)],axis=1);designs={}
  for name,idx in [('A',np.arange(6)),('B',np.arange(12)),('BC',np.arange(13))]:
   sig=np.r_[np.full(6,2.),np.full(6,2*np.sqrt(5)),2*np.sqrt(2)][idx];designs[name]={}
   for k in [3,4]:
    j=jac[idx,:k]/sig[:,None];f=j.T@j;e=np.linalg.eigvalsh(f);cov=np.linalg.inv(f)
    designs[name][str(k)]={'FIM':f,'eigenvalues':e,'condition':float(e[-1]/e[0]),'CRLB_sd':np.sqrt(np.diag(cov))*base[:k]}
  fims.append({'truth':base,'designs':designs,'protocol_minutes':[0,5,10,15,20]})
 save(OUT/'fisher_corrected.json',fims);print('FISHER_SOURCE_COMPLETE',flush=True)
if __name__=='__main__':main()
