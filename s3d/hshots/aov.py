c0=np.array([0.,0,0]); nn=np.array([0.,0,1]); R=11.5; field0=field; field=lambda P:(np.zeros_like(P),np.zeros_like(P))
t=np.linspace(0,2*np.pi,181)[:-1]; z=np.linspace(-13,13,70); Tt,Zz=np.meshgrid(t,z,indexing='ij'); sn=np.abs(np.sin(1.5*Tt)); a_=np.cross(nn,[0,1,.2]); a_/=np.linalg.norm(a_); b_=np.cross(nn,a_)
def tubeg(th): r=R*(1+.30*sn**1.2*np.exp(-((Zz-2)/6.5)**2)+.0*Zz)+th; return ((r*np.cos(Tt))[...,None]*a_+(r*np.sin(Tt))[...,None]*b_+Zz[...,None]*nn).reshape(-1,3)
def gridf(nu,nv,flip=False): i,j=np.meshgrid(np.arange(nu),np.arange(nv-1),indexing='ij'); k=(i+1)%nu; q=np.stack([i*nv+j,k*nv+j,k*nv+j+1,i*nv+j+1],-1).reshape(-1,4); return np.vstack([q[:,[0,1,2]],q[:,[0,2,3]]])
nu,nv=180,70; n_=nu*nv; F1=gridf(nu,nv); rim=[]
for i in range(nu):
    k=(i+1)%nu
    for j in (0,nv-1): rim+=[(i*nv+j,k*nv+j,n_+k*nv+j),(i*nv+j,n_+k*nv+j,n_+i*nv+j)]
V=np.vstack([tubeg(0),tubeg(2.0)]); keep=np.ones(len(V),bool)
o=mesh('root',V,np.vstack([F1[:,::-1],F1+n_,rim]),art)
ost=mat('ost',(.10,.01,.01)); 
for q in (np.pi/3,np.pi): # coronary openings in two of the three sinuses
    v,f=kit.icosphere_pts(3); d=np.cos(q)*a_+np.sin(q)*b_; p=d*R*1.13+nn*8.5; v=v*np.array([1.9,1.9,1.9]); kit.mesh_obj('os',(v*[1,1,1]*np.where(True,1,1)+p)*S,f,ost)
semilunar(c0,nn,R*1.0,'aov'); flow('lo',[tuple(c0-nn*40),tuple(c0-nn*14),tuple(c0+nn*4),tuple(c0+nn*24),tuple(c0+nn*60)],[R*.72]*5,brt(),ejp,46,1.05,seed=4,step=62)
lights(np.array([.3,-.8,.75]),k=.8); v=np.array([.12,-.36,1.]); v/=np.linalg.norm(v); kit.look(cam,tuple(v*7.4),(0,0,.25),(0,1,.4))
