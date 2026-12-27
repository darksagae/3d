# painful (subacute) thyroiditis. 0-40 whole; 40-110 the wall breaks on the right, the store with ready hormone runs out into the vessel; macrophages come, 150-239 the pool is nearly empty, the cells are still
exec(open(HERE+'/lib.py').read());  r=R3(8); CZ=.75; R0=2.36; F=Fol((0,0,CZ),R0,20,seed=3); 
for i,(x,z,R) in enumerate(((-3.55,4.7,1.7),(3.7,4.9,1.8),(.1,5.75,1.6),(-3.6,-3.5,1.8),(3.65,-3.35,1.7),(.1,-4.35,1.55))): g=Fol((x,.6,z),R,14,seed=20+i,l=4,ph=.2*i); g.set(.46)
cw=see('fcw',(.84,.20,.16),.25,rough=.3,coat=.4); PA=[]
def arc(a0,a1,R=2.86): a=np.linspace(a0,a1,120); return np.column_stack([R*np.cos(a),0*a-.05,CZ+R*np.sin(a)])
WA=[(np.radians(125),np.radians(236)),(np.radians(55),np.radians(-56))]
for a,b in WA: P=arc(a,b); d0,d1=P[0]-P[4],P[-1]-P[-5]; P=np.vstack([P[0]+d0*np.linspace(26,1,24)[:,None],P,P[-1]+d1*np.linspace(1,26,24)[:,None]]); PA.append(P); tube(P,.27,cw,20)
rb=rbcd(.215); RB=[(inst(rb),w,u,r.uniform(0,6,3)) for w in (0,1) for u in np.arange(9)/9]
def on(P,u): x=np.clip(u,0,1)*(len(P)-1); i=min(int(x),len(P)-2); return P[i]+(P[i+1]-P[i])*(x-i)
q_=R3(6); h4=hormd(4,.05); br=[i for i in range(20) if abs((F.th[i]+np.pi)%(2*np.pi)-np.pi)<.75]; HO=[]
for i in range(74): a=q_.uniform(0,6.28); rr=1.5*q_.uniform()**.5; HO.append((horm(h4),rr*math.cos(a),rr*math.sin(a),q_.normal(0,1,3),0)); 
HO=[(e,x,z,v,42+118*np.clip((1.6-x)/3.2,0,1)+12*q_.uniform()) for e,x,z,v,_ in HO]
dr=ball(F_('drp',(.99,.74,.30),rough=.2,coat=.6),3,(.14,.10,.14),b=.12); DR=[(inst(dr),q_.uniform(),q_.normal(0,1,3)) for _ in range(26)]
MC=[macrophage(.40,i+3,l=4,feet=(((.8,-.1,.6),.30,.06),((-.7,0,.7),.25,.05)),mem=F_('mm2',(.52,.40,.72),bump=.35),cyt=F_('mc2',(.70,.60,.88),rough=.55),nuc=((.1,.1,.40,.32,.3),)) for i in range(6)]
MP=[((4.6,-1.05,4.2),(2.05,-1.05,1.75)),((4.8,-1.05,-2.2),(2.0,-1.05,-.10)),((4.7,-1.05,2.0),(1.35,-1.1,1.15)),((4.8,-1.05,-.6),(1.45,-1.1,.15)),((2.6,-1.05,-4.8),(.75,-1.1,-.75)),((2.4,-1.05,6.4),(.80,-1.1,2.35))]
view=std((.5,-13.0,1.9),(.0,0,.55),fs=2.6)
def frame(f):
    k=np.ones(20)
    for j,m in enumerate(br): k[m]=1-ss(f,40+j*7,62+j*7)
    lo=ss(f,60,185); F.set(.62-.10*lo,0,k=k); Vx=A_([v.co[:] for v in F.P.data.vertices]); d=Vx-F.c; setv(F.P,F.c+d*A_([1-.30*lo,1,1-.30*lo])+A_([-.30*lo,0,0]))
    for o,w,u,rt in RB: x=(u+f/170.)%1; put(o,on(PA[w],x),rt+x*9)
    P=PA[1]
    for i,(e,x,z,v,t) in enumerate(HO):
        x_=(f-t)/74.; s=1.
        if x_<=0: p=A_([x*(1-.25*lo)-.2*lo+.03*math.sin(f*.06+v[0]*3),-.66,CZ+z*(1-.25*lo)+.03*math.cos(f*.05+v[1]*3)])
        else:
            a=ss(x_,0,.42); g=A_([2.75,-.62,CZ+.75*np.clip(v[2],-1.2,1.2)]); s0=A_([x*(1-.25*lo)-.2*lo,-.66,CZ+z*(1-.25*lo)]); j=float(np.argmin(np.linalg.norm(P-A_([g[0],-.05,g[2]]),axis=1))/(len(P)-1)); y=max(0,(x_-.42)/.9); uu=min(j+.62*y,1); p=s0*(1-a)+g*a if x_<.42 else on(P,uu)+A_([.07*v[0],-.30,.07*v[1]]); s=1 if uu<.985 else 1e-3
        put(e,p,(0,v[0]*3+f*.02,0),s=s); hide(e,s<.01)
    for o,u,v in DR: x=(f/60.+u)%1; b=f-60*x; ok=52<b<150; put(o,(1.0+2.0*x,-.62,CZ+(.5+.35*x)*np.clip(v[2],-1.3,1.3)),v,s=ss(x,0,.15)*(1-ss(x,.65,1))+1e-3,hide=not ok)
    for i,(c,(a,b)) in enumerate(zip(MC,MP)): u=ss(f,70+i*9,140+i*9); p=A_(a)*(1-u)+A_(b)*u; c.at(p+.03*np.sin(f*.1+i+A_([0,1,2])),(0,.5*math.sin(f*.05+i)+i,0)); hide(c.e,u<=0)
