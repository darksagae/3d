# lung tissue cut across: many small air sacs held open by elastic springs. 0..59 breathing loop, young; 60..130 age: springs go slack, sacs widen; 130..200 smoke: walls break, sacs melt together; 200..259 loop at the end
exec(open(HERE+'/lib.py').read()); r=R3(21); P=[]
while len(P)<62:
    p=A_([r.uniform(-4.6,4.6),r.uniform(-7.6,7.0)])
    if all(np.hypot(*(p-q))>.98 for q in P): P.append(p)
    elif r.uniform()<.0002: break
for _ in range(9000):
    p=A_([r.uniform(-4.6,4.6),r.uniform(-7.6,7.0)])
    if len(P)<150 and all(np.hypot(*(p-q))>.98 for q in P): P.append(p)
P=A_(P); N=len(P); nx,nz_=330,500; X=np.linspace(-4.3,4.3,nx); Z=np.linspace(-7.3,6.6,nz_); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); q0=q+.06*np.column_stack([nz(q,1.5,3),nz(q,1.5,4)]); dd,ii=cKDTree(P).query(q0,k=4)
def edge(a,b): pa,pb=P[ii[:,a]],P[ii[:,b]]; m=(pa+pb)/2; e=pb-pa; L=np.linalg.norm(e,axis=1); return np.abs(((q0-m)*e).sum(1)/L)   # distance to the wall between two sacs
# groups of sacs that will melt into one another
G=np.arange(N); seeds=[int(np.argmin(np.hypot(*(P-A_(s)).T))) for s in ((-1.3,1.9),(1.5,.3),(-1.4,-1.9),(1.7,3.6),(3.6,-2.6),(-3.6,.2),(.6,-4.2),(-2.9,4.8))]; own={}
for i in range(N):
    d=[np.hypot(*(P[i]-P[s])) for s in seeds]; j=int(np.argmin(d)); 
    if d[j]<1.72: G[i]=-1-j
E12,E13=edge(0,1),edge(0,2); T0_={}; 
def tb(a,b): k=(min(a,b),max(a,b)); T0_.setdefault(k,R3(k[0]*1000+k[1]).uniform(0,1)); return T0_[k]
g0,g1,g2=G[ii[:,0]],G[ii[:,1]],G[ii[:,2]]; br1=(g0==g1)&(g0<0); br2=(g0==g2)&(g0<0); t1=np.array([tb(a,b) if k else 9 for a,b,k in zip(ii[:,0],ii[:,1],br1)]); t2=np.array([tb(a,b) if k else 9 for a,b,k in zip(ii[:,0],ii[:,2],br2)])
def along(b): pa,pb=P[ii[:,0]],P[ii[:,b]]; m=(pa+pb)/2; e=pb-pa; e/=np.linalg.norm(e,axis=1)[:,None]; w=q0-m; return np.abs(w[:,0]*-e[:,1]+w[:,1]*e[:,0])
S1,S2=along(1),along(2); n1,n2=nz(q,2.2,5,24),nz(q,9,6,40)
c=np.tile(A_([.90,.50,.46]),(len(q),1))*(1+.06*n1+.04*n2)[:,None]; cp=(np.sin(q[:,0]*17+3*n1)*np.sin(q[:,1]*16+2*n1)>.55); c=paint(c,cp*.45,(.72,.12,.11)); SH_=cmesh('lung',np.zeros((nx*nz_,3)),grid(nx,nz_)[:,::-1],np.clip(c,0,1),vmat('lung',rough=.45,bump=.22,ns=6,coat=.4))
# springs: golden elastic coils that sit on the walls
el=F_('ela',(.96,.74,.24),bump=.1,rough=.3,coat=.5); from_=[]; ds,jj=cKDTree(P).query(P,k=9); PR=set()
for i in range(N):
    for d,j in zip(ds[i][1:],jj[i][1:]):
        m=(P[i]+P[j])/2; dn,_n2=cKDTree(P).query(m,k=1)
        if abs(dn-d/2)<1e-6 and d<1.75 and abs(m[0])<3.9 and -5<m[1]<6: PR.add((min(i,int(j)),max(i,int(j))))
SPR=[]; tt=np.linspace(-1,1,54)
for a,b in sorted(PR):
    m=(P[a]+P[b])/2; e=P[b]-P[a]; L=np.linalg.norm(e); e/=L; sm_=G[a]==G[b] and G[a]<0; SPR.append((obj(np.zeros((54*6,3)),grid(54,6),el),m,A_([-e[1],e[0]]),min(.36,.30*L),sm_,tb(a,b),R3(a+b*7).uniform(0,6)))
b6=np.linspace(0,2*np.pi,6); 
sk=ball(F_('soot',(.035,.032,.035),rough=.7,bump=.5,nscale=9,coat=0),2,b=.25); SM=[(inst(sk),r.uniform(-3.6,3.6),r.uniform(-5.6,5.2),r.uniform(118,176),r.uniform(.035,.075),r.normal(0,1,3)) for _ in range(120)]
o2=O2(.05); AI=[(inst(o2),*P[i],r.normal(0,1,3)) for i in range(N) if abs(P[i][0])<4 and abs(P[i][1])<6]; view=std((.3,-12.6,1.6),(0,0,.15),fs=30); wA=.105
def warp(p,a,b,f): 
    br=.5-.5*math.cos(2*np.pi*f/60.); s=1+.020*br*(1-.45*b)+.03*a+.03*b; return p*s
def frame(f):
    a=ss(f,60,126); b=(f-132)/62.; w=wA*(1-.30*a); D=np.minimum
    def hole(t,S): k=np.clip((b-t*.62)/.38,0,1); k=k*k*(3-2*k); return k,sm((k*1.25-S)/.16)*(k>0)
    k1,h1=hole(t1,S1); k2,h2=hole(t2,S2); d1=E12+h1*.6; d2=E13+h2*.6; d=np.minimum(d1,d2); wall=1-sm((d-w)/.075); depth=1.05*np.clip(1-np.exp(-((d-w).clip(0))/.26),0,1); y=-.02*n2*wall+depth*(1.-0*wall)+.10*sm((d-w)/.075); p=warp(q,a,max(0,min(b,1)),f); setv(SH_,np.column_stack([p[:,0],y,p[:,1]]))
    for o,m,e,L,mel,t,ph in SPR:
        kb=float(np.clip((b-t*.62)/.38,0,1)) if mel else 0; am=.050+.012*math.sin(ph); fr=9.5; gap=kb*1.05; x=tt*L; pull=np.sign(tt)*np.minimum(np.abs(tt),1); keep=np.abs(tt)*(1-gap)+gap if gap>0 else np.abs(tt); X_=np.sign(tt)*np.minimum(keep,1.)*L; slack=a*(.055*np.sin(tt*2.6+ph)+.05*np.cos(tt*5+ph)); cx=X_; cz=am*np.sin(tt*fr*np.pi)*(1-.55*a)*(1-min(1,gap))+slack*(1-min(1,gap)); cy=-.075+am*np.cos(tt*fr*np.pi)*(1-.55*a)*(1-min(1,gap)); C=np.column_stack([m[0]+e[0]*cx-e[1]*cz,cy,m[1]+e[1]*cx+e[0]*cz]); C[:,[0,2]]=warp(C[:,[0,2]],a,max(0,min(b,1)),f)
        rr=.020*(1-sm((kb-.5)/.5)); T=np.gradient(C,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; Nn=np.cross(T,[.13,.97,.21]); Nn/=np.linalg.norm(Nn,axis=1)[:,None]+1e-9; B=np.cross(T,Nn); setv(o,(C[:,None]+rr*(np.cos(b6)[None,:,None]*Nn[:,None]+np.sin(b6)[None,:,None]*B[:,None])).reshape(-1,3)); o.hide_render=kb>=.99
    for o,x,z,t,s,v in SM:
        k=float(np.clip((f-t)/40.,0,1)); e=1-(1-k)**2; p=warp(A_([[x,z]]),a,max(0,min(b,1)),f)[0]; put(o,(p[0]+(1-e)*1.2*v[0],-4.5*(1-e)+(.0 if s<.05 else .55)*e,p[1]+(1-e)*5.5),v+3*(1-e),s=s,hide=f<t)
    for i,(o,x,z,v) in enumerate(AI): p=warp(A_([[x,z]]),a,max(0,min(b,1)),f)[0]; c_=2*np.pi*f/60.; put(o,(p[0]+.10*math.sin(c_+v[0]*3),.32,p[1]+.10*math.cos(c_+v[1]*3)),v+.4*math.sin(c_))
