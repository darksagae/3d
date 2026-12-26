# ear of the left atrium, opened at the front, in atrial fibrillation. 0-40 blood barely moves, 30-150 fibrin and cells grow to a clot, 165-230 the clot lets go and leaves to the right (into the atrium)
r=R3(7); xs=np.linspace(-3.0,3.6,170); a=np.linspace(-.05,np.pi+.05,90); Xg,Ag=np.meshgrid(xs,a,indexing='ij')
def Rx(x): return np.where(x<-2.2,np.sqrt(np.clip(1-((x+2.2)/.8)**2,0,1)),1.)*(1.42+.16*np.sin(x*1.5+.6)+.16*np.clip(x-.6,0,9)**1.2)
def zc(x): return -.18*(np.asarray(x)*.5)**2+.10*np.asarray(x)+.35
rid=.13*np.clip(np.sin(Xg*4.4+1.6*np.sin(Ag*2)+.8*np.cos(Ag*3)),0,1)**.7*(1-sm((Xg-1.6)/1.2))      # comb-like muscle ridges
def shell(d): q=Rx(Xg)-(rid if d==0 else 0)+d; return np.stack([Xg-(d*1.0*(1-sm((Xg+3.0)/.5))),q*np.sin(Ag),zc(Xg)+q*np.cos(Ag)],-1).reshape(-1,3)
P=shell(0); m=vmat('ear',rough=.36,bump=.22,ns=4,coat=.45,mott=.12); c=np.tile(A_([.60,.16,.13]),(len(P),1))*(1+.10*nz(P,1.4,3))[:,None]; c=paint(c,np.clip(rid.ravel()/.13,0,1)*.45,(.78,.34,.26)); cmesh('in',P,grid(170,90),c,m); PO=shell(.24); cmesh('out',PO,grid(170,90)[:,::-1],np.tile(A_([.66,.24,.18]),(len(PO),1))*(1+.08*nz(PO,1.4,5))[:,None],m)
for k in (0,1): i=np.arange(170)*90+(89 if k else 0); cmesh(f'rim{k}',np.vstack([P[i],PO[i]]),grid(2,170) if k else grid(2,170)[:,::-1],np.tile(A_([.70,.34,.26]),(340,1)),m)
i=np.arange(90); cmesh('tip',np.vstack([P[i],PO[i]]),grid(2,90),np.tile(A_([.70,.34,.26]),(180,1)),m)
me=rbcd(.15); CE=[(inst(me),r.uniform(-2.7,3.4),r.uniform(0,np.pi*2),math.sqrt(r.uniform()),r.uniform(0,6,3),r.normal(0,1,3)) for _ in range(330)]
CL=empty(); C0_=A_([-1.25,.42,float(zc(-1.25))-.10]); v,f_=ico(5); sh=1+.20*nz(v,2.3,3)+.09*nz(v,6,4); vv=v*sh[:,None]*A_([1.12,.62,.80]); cc=np.tile(A_([.20,.012,.016]),(len(v),1))*(1+.25*nz(v,3,6))[:,None]; cc=paint(cc,np.clip(nz(v,4,8)-.5,0,1),(.46,.12,.10)); cm=vmat('clt',rough=.42,bump=.7,ns=6,coat=.5,mott=.25); o=cmesh('clot',vv,f_,cc,cm); o.parent=CL
fb=F_('fib',(.90,.82,.62),bump=.2,coat=.3); FB=[]
for n_ in range(54): d=r.normal(0,1,3); d/=np.linalg.norm(d); w=np.cross(d,r.normal(0,1,3)); w/=np.linalg.norm(w); t=np.linspace(-.9,.9,26); q=np.cos(t)[:,None]*d+np.sin(t)[:,None]*w; q=q*A_([1.12,.62,.80])*(1.13+.10*nz(q,3,n_))[:,None]; FB.append((tube(q,.014,fb,6,par=CL),r.uniform()))
RB=[]
for n_ in range(120): d=r.normal(0,1,3); d/=np.linalg.norm(d); d[1]=-abs(d[1]); q=d*A_([1.12,.62,.80])*1.08; RB.append((inst(me,par=CL),q,r.uniform(0,6,3),r.uniform()))
view=std((.5,-12.2,2.2),(-.25,0,-.55),lens=34,fs=6)
def frame(f):
    f=float(f); g=ss(f,28,150); go=ss(f,165,236); 
    p=C0_*(1-go)+A_([5.2,-.25,.75])*go+A_([0,-.35,.28])*math.sin(np.pi*go); s=.22+.78*g; put(CL,p+A_([.03*math.sin(f*.5),0,.03*math.cos(f*.37)])*g,(.10*math.sin(f*.11)+.5*go,.9*go,.12*math.sin(f*.09)),s=s); hide(o,g<.12)
    o.scale=(max(.01,sm((g-.1)/.5)),)*3
    for t,u in FB: hide(t,u*.75>ss(f,14,110))
    for q,d,rt,u in RB: a_=ss(f,24+u*80,44+u*80); q.location=tuple(d*(1+1.1*(1-a_))); q.rotation_euler=tuple(rt); q.scale=(max(1e-3,a_)/s,)*3
    cx=p[0]
    for q,x0,an,k,rt,n in CE:       # shivering walls: the blood swings to and fro, and hardly moves near the tip
        sp=.02+.30*sm((x0+1.)/3.6); th=an+f*.012*(1+sp*3)*(1 if n[0]>0 else -1); x=x0+sp*1.6*math.sin(f*.05+n[1]*3)+.03*math.sin(f*.9+n[2]*5); R_=float(Rx(np.array(x)))-.34; y=.10+abs(R_*k*math.sin(th))*.92; z=float(zc(x))+R_*k*math.cos(th)*.92; w=A_([x,y,z]); d=w-p; e=np.linalg.norm(d/A_([1.15,.75,.85]))/(s*1.12); 
        if e<1: w=p+d/max(e,.05); w[1]=min(max(w[1],-.1),1.3)
        put(q,w,rt+f*.01*n,s=1.)
