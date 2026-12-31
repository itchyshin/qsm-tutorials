import numpy as np,sys
from scipy.special import log_ndtr,roots_hermitenorm, logsumexp
from scipy.optimize import minimize
from functools import lru_cache
a=np.loadtxt('food.csv',delimiter=',',skiprows=1)
X=np.c_[np.ones(len(a)),a[:,0]]; s=2*a[:,1:]-1
W0=np.loadtxt('model3.csv',delimiter=',',skiprows=1)[:,:3]
M=np.loadtxt('eta.csv',delimiter=',',skiprows=1)[:,1:]
b0=np.linalg.lstsq(X,M,rcond=None)[0]
@lru_cache(None)
def grid(k):
 x,w=roots_hermitenorm(k)
 return np.stack(np.meshgrid(x,x,x),axis=-1).reshape(-1,3),np.log(np.stack(np.meshgrid(w,w,w),axis=-1).reshape(-1,3)).sum(1)-1.5*np.log(2*np.pi)
def calc(u,k,sd=.75):
 b=u[:22].reshape(2,11);W=u[22:].reshape(11,3);m=X@b
 z=np.zeros((len(X),3))
 for _ in range(40):
  t=s*(m+z@W.T);r=np.exp(-.5*t*t-.5*np.log(2*np.pi)-log_ndtr(t))
  D=r*(r+t)
  H=np.eye(3)+np.einsum('pi,np,pj->nij',W,D,W)
  g=z-(s*r)@W
  if abs(g).max()<1e-10:break
  z-=np.linalg.solve(H,g[...,None])[...,0]
 assert abs(g).max()<1e-7
 P=np.linalg.inv(H);R=np.linalg.cholesky(P);det=np.linalg.slogdet(R)[1]
 v,lw=grid(k)
 val=0; gw=np.zeros_like(W);gm=np.zeros_like(m);gz=np.zeros_like(z);gR=np.zeros_like(R)
 for j in range(0,len(v),len(v)):
  for h in range(0,len(X),max(1,50000//len(v))):
   i=slice(h,h+max(1,50000//len(v)))
   Z=z[i,None,:]+v@R[i].transpose(0,2,1)
   T=s[i,None,:]*(m[i,None,:]+Z@W.T)
   l=log_ndtr(T)
   w=l.sum(-1)+.5*((v*v).sum(-1)-(Z*Z).sum(-1))+det[i,None]+lw
   f=logsumexp(w,axis=1)
   val+=f.sum()
   A=np.exp(w-f[:,None])[...,None]
   U=A*s[i,None,:]*np.exp(-.5*T*T-.5*np.log(2*np.pi)-l)
   gw+=U.reshape(-1,11).T@Z.reshape(-1,3)
   gm[i]=U.sum(1)
   G=U@W-A*Z
   gz[i]=G.sum(1)
   gR[i]=G.transpose(0,2,1)@v
 B=np.tril(R.transpose(0,2,1)@gR+np.eye(3))
 B[:,np.arange(3),np.arange(3)]*=.5
 J=-R@((B+B.transpose(0,2,1))/2)@R.transpose(0,2,1)
 wj=W@J
 gw+=2*(D[:,:,None]*wj).sum(0)
 V=(wj*W).sum(2)*(r-D*(2*r+t))*s
 gz+=V@W
 U=(P@gz[...,None])[...,0]
 V-=D*(U@W.T)
 gm+=V
 gw+=V.T@z+(s*r).T@U
 return -val+.5*np.sum(W**2)/sd**2,np.r_[-(X.T@gm).ravel(),(-gw+W/sd**2).ravel()]
