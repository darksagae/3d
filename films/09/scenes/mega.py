# the giant of the marrow (0-200): grows, its nucleus folds (0-70), arms go through the wall into the stream (60-130), the ends break off as platelets (110-200)
exec(open(HERE+'/lib.py').read()); r=R3(4); ZV=-1.55; RS=1.0; WX=(-1.50,-.55,.40,1.25)
TV=Tube(x=(-6.4,6.4),y=-.1,z=ZV,wall=.10,m=F_('si',(.74,.30,.30),bump=.3,nscale=4),m2=F_('so',(.80,.52,.46),bump=.3,nscale=4),n=6,Rc=.34,seed=3,sp=1.6,q=.85); closeloop(TV)
PR=[proto(blast(1,1)),proto(eryth(0)),proto(eryth(1)),proto(eryth(2)),proto(myelo())]
P,ks=pack(210,r.uniform(.42,.52,210),(-4.6,4.6),(-.5,7.5),6,lambda P,R:np.column_stack([0*R,np.clip(ZV+RS+.12+R-P[:,1],0,None)])*.7); [clone(PR[r.integers(5)],(P[i,0]*1.15,3.2,P[i,1]),(0,r.uniform(0,6),0),.46) for i in ks]
P2,k2=pack(60,r.uniform(.42,.52,60),(-4.6,4.6),(-8.,-2.7),7,lambda P,R:np.column_stack([0*R,-np.clip(P[:,1]+R-(ZV-RS-.12),0,None)])*.7); [clone(PR[r.integers(5)],(P2[i,0],.5,P2[i,1]),(0,r.uniform(0,6),0),.46) for i in k2]
MK=megak(1,6,l=5); mm=F_('gm'); pc=F_('plt',(.86,.62,.72),bump=.35,nscale=8,coat=.2); v3,f3=ico(3)
def pmesh(sd): return data(v3*(1+.10*nz(v3,2.5,sd))[:,None]*A_([1,.95,.46]),f3,pc)
PL=[pmesh(i) for i in range(4)]
AN=46; AR=[obj(np.zeros((AN*13,3)),grid(AN,13),pc) for _ in WX]; TT=np.arange(13)/12*2*np.pi
BD=[[inst(PL[(i+k)%4],s=1e-3) for k in range(9)] for i in range(4)]   # 9 beads on each arm, they are the later platelets
c1=A_([0,.1,1.62]); fog(2.2,.45); view=std((.7,-11.8,1.5),(.05,0,.15),fs=1.3)
LV=(-2.18,-1.80,-1.42,-1.04)
def path(i,g):   # centre line of arm i at growth g: out of the cell, through the wall, then bending with the stream
    x0=WX[i]; u=np.linspace(0,1,AN); z0=.45-.10*abs(i-1.5); down=z0-LV[i]; L_=g*(down+2.9); s_=u*L_; h=np.clip(s_,0,down); w=.34; q=np.logaddexp(0,(s_-down)/w)*w; zz=z0-(s_-q); return np.column_stack([x0*.92+q*.95+.10*np.sin(h*2.6+i*2)+.10*h,.10-.42*sm(h/.9),zz+.05*np.sin(q*4+i)]),s_
def frame(f):
    k=ss(f,0,70); R=1.15+.95*k; TV.set(lambda x:RS+0*x,f,T=20,v=1.); fo=ss(f,8,80)
    # nucleus lobes start as one round nucleus and spread apart
    cN=np.mean([q.mean(0) for _,q in MK.nuc],0)
    def fn(V): return V*R*A_([1.06,1,.92])
    sh=ss(f,120,200)
    MK.deform(fn)
    for o,q in MK.nuc: m=q.mean(0); setv(o,fn((q-m)*(1.25-.25*fo)+cN*(1-fo)+m*fo))
    put(MK.e,c1+A_([0,0,.02*math.sin(f*.1)]),s=1-.10*sh)
    for i,o in enumerate(AR):
        g=ss(f,58+i*7,128+i*7); C,s_=path(i,max(g,.02)); u=np.linspace(0,1,AN); T=np.gradient(C,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[0,1,0]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N)
        thin=ss(f,112+i*7,150+i*7); rad=(.36*np.exp(-(s_/.62)**2)+.095*(1+.35*np.sin(s_*7.5)**2*ss(f,84,120)))*np.sqrt(np.clip(1-u**14,0,1))*min(1,g*6); cut=1-.42*ss(f,128+i*6,172+i*6); C2,_=path(i,max(g,.02)*cut); 
        if cut<1: C=C2; T=np.gradient(C,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[0,1,0]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N)
        setv(o,(C[:,None]+rad[:,None,None]*(np.cos(TT)[None,:,None]*N[:,None]+np.sin(TT)[None,:,None]*B[:,None])).reshape(-1,3)); o.hide_render=g<.01
        Cf,sf=path(i,max(g,.02)); 
        for j,b in enumerate(BD[i]):
            uu=1-j*.052; p=A_([np.interp(uu,np.linspace(0,1,AN),Cf[:,q]) for q in range(3)]); t0=126+i*6+j*4.6; d=max(0,f-t0); mv=.055*np.interp(d,[0,22,400],[0,11,389]); sw=ss(f,96+i*7+j*2,122+i*7+j*3); p=p+A_([mv,-.10*min(1,d/20),.20*math.sin(j*2.1+i)*min(1,d/30)]); put(b,p,(.5*math.sin(j+d*.05),d*.045+j*.8*min(1,d/20),.4*math.sin(j*1.7)),max(1e-3,.20*sw),hide=sw<.01 or p[0]>6)
