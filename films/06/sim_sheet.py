"""Excitable heart muscle on a flat sheet (Aliev-Panfilov model, finite differences). Writes waves.npz: u (lit) and v (resting debt) for each picture. python3 sim_sheet.py"""
import numpy as np
NX,NY=150,190; dt=.02; D0=.20; a,k,eps0,m1,m2=.12,8.,.006,.2,.3
X,Y=np.meshgrid(np.arange(NX),np.arange(NY),indexing='ij'); C=(75,98); R=26
def lap(u,D):
    s=np.zeros_like(u)
    for ax in (0,1):
        d=np.diff(u,axis=ax); Dm=np.minimum(D.take(range(1,D.shape[ax]),axis=ax),D.take(range(0,D.shape[ax]-1),axis=ax)); fl=d*Dm
        if ax==0: s[:-1]+=fl; s[1:]-=fl
        else: s[:,:-1]+=fl; s[:,1:]-=fl
    return s
def run(mode,nfr,tpf):
    D=np.full((NX,NY),D0); u=np.zeros((NX,NY)); v=np.zeros((NX,NY)); U=np.zeros((nfr,NX,NY),np.uint8); V=U.copy(); r=np.hypot(X-C[0],Y-C[1])
    if mode!='ok': D[r<R]=0; sl=(X>C[0])&(np.abs(Y-C[1])<34)&(r>=R); D[sl]=D0*.45
    n=int(tpf/dt/ .5)
    for f in range(nfr):
        U[f]=np.clip(u*255,0,255); V[f]=np.clip(v/2.2*255,0,255); t=f
        if mode=='ok' and f in (4,84): u[:, :5]=1.
        if mode in('ring','abl') and f==4: u[:,:5]=1.
        if mode in('ring','abl') and f==48: u[(np.abs(X-22)<16)&(np.abs(Y-20)<9)&(v<9)]=1.; v[(X>C[0]-2)&(Y<C[1]+12)]=np.maximum(v[(X>C[0]-2)&(Y<C[1]+12)],1.9)     # early beat: the right side has not recovered yet
        if mode=='abl': q=np.clip((f-296)/34.,0,1); D[(X<C[0]-R+4)&(X>C[0]-R+4-q*(C[0]-R+5))&(np.abs(Y-C[1])<5)]=0
        for _ in range(n):
            h=dt*.5*2; I=k*u*(u-a)*(u-1)+u*v; e=eps0+m1*v/(u+m2); du=lap(u,D)*1.-I; dv=e*(-v-k*u*(u-a-1)); u=u+dt*du; v=v+dt*dv; u[D==0]=0
    return U,V,(D==0)
if __name__=='__main__':
    import time; t=time.time(); out={}
    for m,n in (("ok",160),("abl",440)): out[m+'_u'],out[m+'_v'],out[m+'_s']=run(m,n,2.1); print(m,round(time.time()-t))
    np.savez_compressed(__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/waves.npz',**out)
    import cv2
    L=[np.hstack([np.pad(out['abl_u'][f].T,2) for f in q]) for q in (range(20,120,10),range(120,280,16),range(280,440,16))]; cv2.imwrite('/tmp/n.jpg',np.vstack(L))
