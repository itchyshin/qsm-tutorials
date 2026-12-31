from fixed import *
from outputs import metrics
import multiprocessing as mp
def col(job):
 k,j=job
 x=pack(np.loadtxt(f'f-0.75-0-{k}.txt'));e=np.zeros_like(x);e[j]=1e-4
 return (fun(x+e,k,.75)[1]-fun(x-e,k,.75)[1])/2e-4
if __name__=='__main__':
 with mp.Pool(1) as p:
  for k in (1,13):
   H=np.stack(p.map(col,[(k,i) for i in range(52)]))
   print('k, asymmetry, Hessian range',k,np.max(abs(H-H.T)),np.linalg.eigvalsh((H+H.T)/2)[[0,-1]],flush=True)
   assert np.linalg.eigvalsh((H+H.T)/2)[0]>0
 u=np.loadtxt('f-0.75-0-13.txt')
 for k,v,f,g,n in opt(u,[17],.75):
  print(k,f,g,n,flush=True);np.savetxt('f-0.75-0-17.txt',v)
  print('max diff 13/17',max(abs(np.array(list(metrics(v).values()))[:66]-np.array(list(metrics(u).values()))[:66])))
