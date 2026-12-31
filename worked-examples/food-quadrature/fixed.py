from fit import *
mask=np.ones(55,dtype=bool);mask[[23,24,27]]=False
def pack(u):
 W=u[22:].reshape(11,3)
 Q,_=np.linalg.qr(W[:3].T);return np.r_[u[:22],(W@Q).ravel()][mask]
def unpack(x):
 u=np.zeros(55);u[mask]=x;return u
def fun(x,k,sd):
 val,g=calc(unpack(x),k,sd);return val,g[mask]
def opt(u,ks,sd):
 x=pack(u)
 for k in ks:
  r=minimize(fun,x,jac=True,args=(k,sd),method="BFGS",options={'gtol':3e-5,'maxiter':250})
  x=r.x
  yield k,unpack(x),r.fun,abs(r.jac).max(),r.nit
if __name__=='__main__':
 sd=float(sys.argv[1]);i=int(sys.argv[2]);u=np.r_[b0.ravel(),W0.ravel()]
 if i:u=u*.6+np.random.default_rng(i).normal(0,.35,55)
 for ks in [[1],[5,9,13]]:
  for k,v,f,g,n in opt(u,ks,sd):
   print(sd,i,k,f,g,n,flush=True);np.savetxt(f'f-{sd}-{i}-{k}.txt',v)
