# heart muscle cells, fibroblasts and collagen. MODE scar: angiotensin and aldosterone wake the fibroblasts, two muscle cells die and collagen takes their place (0-219); mra: the drug sits on the fibroblasts, they go quiet and no new thread is laid (0-199)
MD=os.environ.get('MODE','scar'); r=R3(6); AC=MD=='mra'; m_=vmat('myoc',rough=.42,bump=.28,ns=6,coat=.3,mott=.12); G_=grid(150,40); T_=np.linspace(0,2*np.pi,40)
CL=[(0,.1,2.15,.50,1),(.4,.5,.98,.52,0),(-.3,.0,-.22,.50,2),(.3,.5,-1.40,.54,0),(-.1,.1,-2.55,.50,0),(.2,1.6,1.6,.5,0),(-.4,1.6,.35,.5,0),(.3,1.6,-.85,.5,0),(0,1.6,-2.0,.5,0)]; MC=[]
for i,(x0,y,z,R,di) in enumerate(CL):
    X=np.linspace(-5.6,5.6,150); c0=np.repeat(X,40); rr=np.repeat(R*(1+.07*np.sin(X*1.3+i)+.04*np.sin(X*3.1+2*i)),40); V=np.stack([c0,rr*np.cos(np.tile(T_,150)),rr*np.sin(np.tile(T_,150))],1); st=np.exp(-((((c0*3.2+i*.3)%1)-.5)/.13)**2); disc=np.exp(-(((c0+1.1+i*1.7)%4.4-2.2+.06*np.sin(np.tile(T_,150)*5))/.07)**2)
    C=paint(paint(np.tile(A_([.60,.13,.11]),(len(V),1))*(1+.10*nz(V,1.6,i))[:,None],.55*st,(.33,.05,.06)),.7*disc,(.86,.52,.42)); MC.append((cmesh(f'm{i}',V,G_[:,::-1],C,m_),V,C,x0,y,z,di))
cm_=[F_(f'col{k}',c,bump=.2,nscale=9,coat=.25,rough=.45) for k,c in enumerate(((.90,.80,.66),(.84,.70,.56),(.94,.86,.74)))]; CO=[]
FB=[(-1.35,-.62,1.55),(1.45,-.62,-.80),(-1.0,-.62,-1.98)]       # fibroblasts between the muscle cells
for k in range(150):
    b=k%3; fx,fy,fz=FB[b]; big=k%2==0; zc=(2.15,-.22,-.22)[b] if big and b<2 else (1.55,-.80,-1.98)[b]; sp_=.42 if big and b<2 else .17; z=zc+r.normal(0,sp_); y=r.uniform(-.55,.55) if big and b<2 else r.uniform(-.55,.15); L=r.uniform(2.4,6.0); x=np.linspace(0,1,60); a,p=r.uniform(.03,.10),r.uniform(0,6); d=1 if r.uniform()<.5 else -1; sx=np.clip(fx+r.uniform(-1.5,1.5)-d*L/2,-6,6)
    P=np.stack([sx+d*L*x,y+a*np.cos(x*7+p),z+a*1.3*np.sin(x*9+p)+.10*(x-.5)*r.normal()],1); CO.append((tube(P-P[0],r.uniform(.016,.040),cm_[k%3],7),P[0],r.uniform(),big and b<2))
fm=F_('fib',(.62,.52,.74),bump=.3,nscale=5,coat=.3); fn=F_('fibn',(.30,.20,.46),bump=.2); FO=[]
for x,y,z in FB: t=np.linspace(-1,1,50); e=empty((x,y,z)); inst(tubedr(np.column_stack([1.25*t,0*t,.07*np.sin(3*t)]),.27*np.clip(1-t**2,0,1)**1.3+.018,fm,20),par=e); inst(ball(fn,3,(.30,.13,.15)),(0,-.17,.02),par=e); FO.append(e)
rm=F_('rec',(.28,.50,.62),bump=.2,coat=.4); RC=[]
for i,(x,y,z) in enumerate(FB):
    for j,dx in enumerate((-.55,.0,.55)): pz=z+.27*(1-(dx/1.25)**2)**1.3; h=inst(beads([[-.09,0,.05],[.09,0,.05],[0,.06,0]],[.075,.075,.08],rm,l=2),(x+dx,y-.05,pz)); RC.append((h,A_([x+dx,y-.08,pz+.13]),i,j))
hm=glow('ald',(1.,.48,.12),.6); HB=ball(hm,2,(.085,)*3); H=[(inst(HB),c,i,j,r.normal(0,1,3),r.uniform()) for h,c,i,j in RC for _ in range(3)]
dg=blob(glow('mra',(.98,.86,.20),.35),5,.15,4,l=2); DG=[(inst(dg),c,i,j,r.normal(0,1,3)) for h,c,i,j in RC] if AC else []
view=std((.5,-11.6,.8),(0,0,-.25),lens=41)
def frame(f):
    ph=(f%40)/40.; pu=float(sm((ph-.05)/.28)*(1-sm((ph-.42)/.36))); w=ss(f,50,205) if not AC else .42+.10*ss(f,0,110); wake=ss(f,18,60) if not AC else 1-.75*ss(f,60,130)
    for o,V,C,x0,y,z,di in MC:
        dd=0. if di==0 else (ss(f,56+36*(di-1),130+36*(di-1)) if not AC else (1. if di==1 else 0.)); g=1-.045*pu*(1-dd); W=V*A_([g,(1+.045*pu*(1-dd))*(1-.72*dd),(1+.045*pu*(1-dd))*(1-.72*dd)]); setv(o,W+A_([x0,y+.35*dd,z])); setc(o,paint(C,.75*dd,(.70,.56,.48)))
    for o,p,u,big in CO:
        lim=(.25+.75*u) if AC else u; q=float(sm((w*1.12-u*.98)/.12)) if not AC else float(sm((w-u)/.10)); o.location=tuple(p); o.scale=(max(q,1e-3),)*3; hide(o,q<.004)
    for e in FO: k=.72+.28*wake; e.scale=(.85+.15*wake+.03*pu,k,k)
    for n,(o,c,i,j,v,u) in enumerate(H):
        k=n%3; st=c+A_([1.1*v[0],-.8-.4*abs(v[1]),1.5+.5*abs(v[2])]); t0=8+i*8+j*5+k*3
        if AC:
            if k==0: q=1-ss(f,24+i*8+j*4,54+i*8+j*4); p=st*(1-q)+c*q            # it leaves
            else: q=.5-.5*math.cos(2*np.pi*((f/80.+u)%1)); p=st*(1-.80*q)+c*.80*q  # it comes near and turns away
        else: q=ss(f,t0,t0+30)*(1. if k==0 else .62); p=st*(1-q)+c*q+A_([.06*math.sin(f*.12+n),0,.05*math.cos(f*.1+n)])*(k>0)
        put(o,p,s=1. if AC else max(1e-3,float(ss(f,0,10))))
    for o,c,i,j,v in DG: q=ss(f,34+i*8+j*4,70+i*8+j*4); a=ss(f,4,30); st=c+A_([.8*v[0],-1.0,1.7+.3*v[1]+2.5*(1-a)]); put(o,st*(1-q)+(c+A_([0,-.03,.03]))*q,(v[0]*(1-q),f*.05*(1-q),0),s=.95)
