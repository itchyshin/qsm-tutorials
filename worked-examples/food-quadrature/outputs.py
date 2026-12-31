import numpy as np,csv
from scipy.special import ndtr
from scipy.stats import multivariate_normal
def metrics(u):
 W=u[22:].reshape(11,3);S=W@W.T
 v=np.sqrt(1+S.diagonal());C=S/np.outer(v,v)
 vals={'h2_'+str(i+1):C[i,i] for i in range(11)}
 vals.update({f'rho_{i+1}_{j+1}':C[i,j] for j in range(11) for i in range(j)})
 for year in (2015,2018,2020):
  z=(u[:11]+(year-2018)/10*u[11:22])/v
  r=C[0,2];J=multivariate_normal.cdf(z[[0,2]],cov=[[1,r],[r,1]])
  vals['with_'+str(year)]=100*J/ndtr(z[0]);vals['without_'+str(year)]=100*(ndtr(z[2])-J)/ndtr(-z[0]);vals['gap_'+str(year)]=vals['with_'+str(year)]-vals['without_'+str(year)]
 return vals
if __name__=='__main__':
 import glob
 d={}
 for sd in [.5,.75,1.]:
  for k in [1,5,9,13,17]:
   path=f'f-{sd}-0-{k}.txt'
   if not glob.glob(path):continue
   v=metrics(np.loadtxt(path))
   d[f'SD{sd}_k{k}']=v
   print(sd,k,*[round(v[key],4) for key in ['rho_1_3','rho_3_7','rho_3_11','h2_1','h2_3','h2_11','gap_2018']])
 with open('estimates.csv','w') as f:
  w=csv.writer(f);w.writerow(['term',*d])
  for key in v:w.writerow([key]+[z[key] for z in d.values()])
