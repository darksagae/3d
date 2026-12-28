# the DNA of a young B cell, top to bottom: V pieces (blue), D pieces (yellow), J pieces (green), the constant part (violet). RAG joins one D to one J (30-95), then one V to them (115-190); the loops between are cut out and float away; extra letters shine at the joints. 0..230
exec(open(HERE+'/lib.py').read()); r=R3(5); Y0=-.9; collagen(14,(-6,6),(2.2,4),(-6,6),3,r=(.015,.04),col=(.42,.26,.28))
R1,R2=(10.55,13.15),(4.95,9.85); S0,S1=-2.,25.; CUT=[(S0,R2[0]),R2,(R2[1],R1[0]),R1,(R1[1],S1)]
def pos(s,f):
    t1=ss(f,34,92); t2=ss(f,118,186); g1=max(0,f-96)/45.; g2=max(0,f-190)/42.; u=s.copy(); x=0*s; dz=0*s; off=np.zeros((len(s),2))
    for (a,b),t,g in ((R1,t1,g1),(R2,t2,g2)):
        m=(a+b)/2; h=(b-a)/2*t; lo,hi=m-h,m+h; ins=(s>lo)&(s<hi)&(t>1e-3)
        if ins.any() and h>0: rad=h/np.pi; ph=(s[ins]-lo)/(2*h)*2*np.pi; x[ins]+=rad*(1-np.cos(ph)); dz[ins]+=-rad*np.sin(ph); u[ins]=lo; off[ins]=[1.1*g+2.6*g*g,.5*g]
    for (a,b),t in ((R1,t1),(R2,t2)): m=(a+b)/2; h=(b-a)/2*t; u=u-np.where(s>=m+h,2*h,0)-0*u
    uc=10.6-ss(f,60,190)*(10.6-5.05)
    return np.stack([x+off[:,0]-.35,0*s,-(u-uc)+dz+off[:,1]],-1)
def frames(s,f):
    e=1e-3; P=pos(s,f); T=pos(s+e,f)-pos(s-e,f); T/=np.linalg.norm(T,axis=1)[:,None]+1e-12
    bad=~np.isfinite(T).all(1); T[bad]=[0,0,-1]; N=np.stack([-T[:,2],0*s,T[:,0]],-1); return P,T,N
def ring(P,T,N,rad,n): B=A_([0,1.,0])[None]*np.ones((len(P),1)); t=np.arange(n+1)/n*2*np.pi; return (P[:,None]+np.asarray(rad).reshape(-1,1,1)*(np.cos(t)[None,:,None]*N[:,None]+np.sin(t)[None,:,None]*B[:,None])).reshape(-1,3)
HR=.17; m1,m2=F_('d1',(.16,.34,.66)),F_('d2',(.80,.52,.16)); m3=F_('d3',(.78,.74,.70)); ST=[]; RG=[]
for a,b in CUT:
    s=np.linspace(a+.012,b-.012,max(30,int((b-a)*26))); [ST.append((obj(np.zeros((len(s)*8,3)),grid(len(s),8),m),s,ph)) for ph,m in ((0,m1),(2.4,m2))]
    for q in np.arange(a+.10,b-.04,.155): RG.append((obj(np.zeros((3*6,3)),grid(3,6),m3),q))
CV,CD,CJ,CC=(.26,.52,.92),(.98,.82,.24),(.36,.78,.42),(.62,.44,.82); SG=[(1.5+1.5*i,.40,CV) for i in range(5)]+[(-.2,.40,CV)]+[(d,.26,CD) for d in (9.0,10.2,11.3)]+[(j,.28,CJ) for j in (12.45,13.5,14.4)]+[(17.0,1.1,CC),(20.,1.1,CC)]
SL_=[]
for c0,h,c in SG:
    s=np.linspace(c0-h,c0+h,34); w=np.sqrt(np.clip(1-np.abs(np.linspace(-1,1,34))**10,.0,1)); SL_.append((obj(np.zeros((34*21,3)),grid(34,21),see(f'sg{c}',c,.62,rough=.22,coat=.7)),s,.30*w+.002))
rg=[blob(F_('rg%d'%i,cc,bump=.35,coat=.35),11,.42,7+i,.62) for i,cc in enumerate(((.86,.42,.40),(.95,.62,.48)))]; RA=[inst(rg[i]) for i in (0,1)]
lt=[ball(glow('n%d'%i,c,.45),2) for i,c in enumerate(((.95,.45,.30),(.40,.85,.95),(.65,.95,.45)))]; XT=[(inst(lt[i%3]),i%2,i//2,r.normal(0,1,3)) for i in range(12)]
view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    Yv=A_([0,Y0,0])
    for o,s,ph in ST: P,T,N=frames(s,f); a=s*2*np.pi/1.5+ph; C=P+HR*(np.cos(a)[:,None]*N+np.sin(a)[:,None]*A_([0,1.,0])[None]); setv(o,ring(C,T,N,.052*np.ones(len(s)),7)+Yv)
    for o,q in RG:
        s=A_([q]); P,T,N=frames(s,f); E_=[P[0]+HR*(math.cos(q*2*np.pi/1.5+ph)*N[0]+math.sin(q*2*np.pi/1.5+ph)*A_([0,1.,0])) for ph in (0,2.4)]; L_=A_([E_[0],(E_[0]+E_[1])/2,E_[1]]); d=E_[1]-E_[0]; d/=np.linalg.norm(d); n=np.cross(d,T[0]); n/=np.linalg.norm(n); b=np.cross(d,n); t=np.arange(6)/5*2*np.pi; setv(o,(L_[:,None]+.026*(np.cos(t)[None,:,None]*n+np.sin(t)[None,:,None]*b)).reshape(-1,3)+Yv)
    for o,s,w in SL_: P,T,N=frames(s,f); setv(o,ring(P,T,N,w,20)+Yv)
    J1=pos(A_([R1[0]-.02]),f)[0]+Yv; J2=pos(A_([R2[0]-.02]),f)[0]+Yv; k1=ss(f,8,32)*(1-ss(f,98,116)); k2=ss(f,98,118)*(1-ss(f,192,214)); m=ss(f,96,118); JB=[J1*(1-m)+J2*m,(pos(A_([R1[1]+.02]),f)[0]+Yv)*(1-m)+(pos(A_([R2[1]+.02]),f)[0]+Yv)*m]; out=A_([-3.6,-.5,1.5]); w=ss(f,6,32)*(1-ss(f,194,222)); wob=.03*math.sin(f*.2)
    for i,o in enumerate(RA): sd=(-1,1)[i]; put(o,JB[i]+out*(1-w)+A_([-.30+wob,-.12,sd*.36]),(0,.5*sd+.1*math.sin(f*.13),0),1.0); hide(o,w<=0)
    for o,jn,i,v in XT: t0=(80,176)[jn]+3*i; k=ss(f,t0,t0+22); jp=(J1,J2)[jn]; put(o,jp+A_([-.1,-.24,.02])+A_([-2.4,-.3,1.2*v[2]])*(1-k)+A_([.10*math.cos(i*2.1),0,.17*(i-2.5)/2.5])*k,s=.062*k+1e-4,hide=k<=0)
