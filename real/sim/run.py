import sys,numpy as np,math,subprocess; sys.path.insert(0,'/home/claude/s3d')
import bpy,kit,sicklib as S
def mesh(sub=3):
    v,f=kit.icosphere_pts(sub); f=np.array(f)
    n=np.einsum('ij,ij->i',v[f[:,0]],np.cross(v[f[:,1]],v[f[:,2]])); f[n<0]=f[n<0][:,::-1]
    r=np.clip(np.hypot(v[:,0],v[:,1]),1e-9,1); a=np.arctan2(r,np.abs(v[:,2])); rho=np.sin(a)**.9
    h=.5*np.sqrt(np.clip(1-rho**2,0,1))*(.21+2*rho**2-1.12*rho**4)*1.15
    X=np.column_stack([v[:,0]/r*rho,v[:,1]/r*rho,np.sign(v[:,2])*h]); return X,f
def shape(X,i):
    k=i%5
    if k==4: # holly-leaf / granular: several fibre domains push out points
        r=np.hypot(X[:,0],X[:,1]); a=np.arctan2(X[:,1],X[:,0]); q=np.clip(r,0,1)
        sp=sum(np.exp(-((np.angle(np.exp(1j*(a-c))))/.26)**2)*h for c,h in [(.1,.62),(1.5,.40),(2.7,.70),(4.1,.45),(5.2,.55)])
        g=.78+sp*q**2; return np.column_stack([X[:,0]*g,X[:,1]*g,X[:,2]*.9+.18*(q**2)*np.cos(2*a)])
    p=[(1.62,.29,.62,.21),(1.75,.24,.34,.19),(1.5,.33,.88,.22),(1.68,.26,.72,.18)][k]
    return S.sickled(X,1.0,L=p[0],W=p[1],bend=p[2],tz=p[3])
def go(tag,N,ts,frames,seed=3,x0=-4.6,dx=2.1,sub=16,sp=2.2):
    X,f=mesh(); Rc=1.55; r0=X*Rc; R1=[shape(X,i)*Rc for i in range(N)]
    e=np.unique(np.sort(np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),1),axis=0)
    from collections import defaultdict; D=defaultdict(list)
    for t in f:
        for i in range(3): D[tuple(sorted((t[i],t[(i+1)%3])))].append(t[(i+2)%3])
    b=np.array([w for w in D.values() if len(w)==2])
    with open('mesh.bin','wb') as o: np.array([len(X),len(f),len(e),len(b)],np.int32).tofile(o); r0.astype(np.float32).tofile(o); f.astype(np.int32).tofile(o); e.astype(np.int32).tofile(o); b.astype(np.int32).tofile(o)
    rng=np.random.default_rng(seed); P=[]
    for i in range(N):
        M=S.rotm('z',rng.uniform(-.6,.6))@S.rotm('y',math.pi/2+rng.uniform(-.7,.7)); P.append(r0@M.T+[x0-dx*i,.55*math.cos(i*2.4),.75*math.sin(i*2.4)])
    with open('init.bin','wb') as o: np.array([N],np.int32).tofile(o); np.array(P,np.float32).tofile(o); np.array(ts,np.float32).tofile(o); np.array(R1,np.float32).tofile(o)
    r=subprocess.run(['./rbc','mesh.bin','init.bin',tag+'.bin',str(frames),str(sub),str(1/24/sub),str(sp)],capture_output=True,text=True); print(r.stderr[-300:])
    A=np.fromfile(tag+'.bin',np.float32).reshape(frames,N,len(X),3); np.savez_compressed(tag+'.npz',A=A.astype(np.float16),F=f); print(tag,A.shape,np.isnan(A).any(),A.mean((2,))[::48,:3,0].round(1)); return A,f
if __name__=='__main__':
    if 'n' in sys.argv: go('normal',14,[1e6]*14,200,x0=2.6,dx=1.95,sp=3.4)
    if 's' in sys.argv: go('sickle',15,[1.2,1.0,1.9,2.4,1.6,2.9,3.2,2.6,3.6,3.9,3.3,4.3,4.6,5,5.2],312,x0=-1.0,dx=1.75,sp=2.8)
