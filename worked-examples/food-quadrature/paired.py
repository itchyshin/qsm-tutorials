from fixed import *
from outputs import metrics
import fit, multiprocessing as mp, csv
dat=np.fromfile("audit.bin").reshape(1000,-1)
ids=np.random.default_rng(844117).choice(1000,64,replace=False)
def run(i):
 a=dat[i];fit.s[:]=2*a[144:].reshape(11,227).T-1
 val,E=np.linalg.eigh(a[23:144].reshape(11,11))
 base=np.r_[a[1:23],(E[:,-3:]*np.sqrt(val[-3:])).ravel()]
 rng=np.random.default_rng(916200+i)
 alt=np.loadtxt("f-0.75-0-9.txt")+rng.normal(size=55)*.18
 fits=[]
 for j,u in enumerate([base,alt]):
  for ks in ([1],[5,9]):
   for k,v,f,g,nit in opt(u,ks,.75):
    fits.append(dict(id=i+1,start=j,k=k,obj=f,grad=g,nit=nit,**metrics(v)))
 with open(f'pilot/{i}.csv','w') as o:
  w=csv.DictWriter(o,fieldnames=list(fits[0]));w.writeheader();w.writerows(fits)
if __name__=='__main__':
 with mp.Pool(1) as p:p.map(run,list(ids))
