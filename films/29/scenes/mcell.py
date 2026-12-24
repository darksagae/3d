# an M cell swallows typhoid germs and lets them out below; dendritic cell and macrophage take them. 0..220
exec(open(HERE+'/lib.py').read()); W=.66; H=1.75; Z0=.05; r=R3(4)
for j in range(3):
    for i in range(-6,7):
        if j==0 and -2<=i<=2: continue
        e=epcell(W,H*(1+.02*math.sin(i*2+j))+(.25 if abs(i)>2 else 0),'ent',i+20*j); e.location=(i*W+(j%2)*.33+(.24 if i>0 else -.24)*(j==0),-1.05+j*.97,Z0)
# the M cell: broad, few folds, a deep pocket under it. painted face, deforming outline
mm=F_('mcm',(.70,.52,.74),bump=.25,nscale=4,coat=.25); mf=F_('mcf',(.88,.76,.88),rough=.6,bump=.25,coat=.05); HW=1.50; NX,NZ=130,26; XX=np.linspace(-1,1,NX); UU=np.linspace(0,1,NZ); YY=np.linspace(0,1,24)
FC=obj(np.zeros((NX*NZ,3)),grid(NX,NZ)[:,::-1],mf); TP=obj(np.zeros((NX*24,3)),grid(NX,24)[:,::-1],mm); BT=obj(np.zeros((NX*24,3)),grid(NX,24),mm); ED=[obj(np.zeros((NX*9,3)),grid(NX,9),mm) for _ in (0,1)]
def outline(x,f,ev):
    top=Z0+1.50+.07*np.sin(x*9)*(1-x**6); bot=Z0+1.02*np.clip(1-(np.abs(x)/.80)**3,0,1)**.6
    for xc,dn,wd in ev[0]: top=top-dn*np.exp(-((x*HW-xc)/wd)**4)
    for xc,up,wd in ev[1]: bot=bot+up*np.exp(-((x*HW-xc)/wd)**4)
    return top,np.minimum(bot,top-.07)
nu=inst(ball(F_('nu'),3,(.155,.12,.25),b=.05),(1.29,-1.07,Z0+.52)); tj=F_('tj',(.36,.20,.52),coat=.4); [inst(ball(tj,2,(.06,.05,.12)),(s*1.55,-1.12,Z0+1.36)) for s in (-1,1)]
vs_=ball(see('ves',(.97,.88,.94),.17,rough=.2,coat=.6),4)
G=[]   # start, x at the door, time, who takes it
for i,(x0,xd,t0,who) in enumerate(((-1.4,-.62,0,'d'),(1.6,.40,34,'m'),(-2.6,-.55,62,'d'))): G.append((germ(vi=True,L=.26,R=.10,fl=5,seed=i),x0,xd,t0,who,inst(vs_)))
DC=dendritic(.78,5,arms=9,La=1.25); D0=A_([-1.15,-.75,-2.45]); MC=macrophage(1.02,3); M0=A_([1.62,-.7,-2.75]); LY=[(lymphocyte(.36,9+i),A_(p)) for i,p in enumerate(((-2.75,.2,-1.1),(2.9,.3,-1.15),(-2.9,.1,-3.9),(.15,.2,-4.45),(3.0,.4,-4.7),(-1.6,.5,-4.9),(1.3,.7,-5.3)))]
collagen(36,(-7,7),(.9,3.5),(-6.6,-.4),3); [tube(np.column_stack([np.linspace(a,b,30),0*np.linspace(0,1,30)+y,Z0-.05+0*np.linspace(0,1,30)]),.05,F_('bmm',(.90,.80,.62)),7) for y in np.arange(-1.1,1.6,.09) for a,b in ((-6,-1.5),(1.5,6))]
FG=[(germ(ECOL() if i%3 else SALM(),L=.22,R=.09,fl=5,seed=i+9,vi=i%3==0),A_([r.uniform(-3.2,3.2),r.uniform(-1.2,1.2),r.uniform(3.0,5.6)]),r.uniform(0,6,3)) for i in range(11)]
view=std((.7,-12.6,1.6),(0,0,-.75))
def frame(f):
    ev=([],[]); a=2*np.pi*f/120
    for i,(e,x0,xd,t0,who,v) in enumerate(G):
        g=f-t0; p1=A_([x0,-1.25,4.4]); p2=A_([xd,-1.22,Z0+1.72]); u1=ss(g,0,34); sw=ss(g,34,60); tr=ss(g,60,86); out=ss(g,84,104); go=ss(g,98,130)
        ztop=Z0+1.72-.50*sw; zin=ztop+(Z0+1.12-ztop)*tr; z_=zin-.62*out; p=p1*(1-u1)+p2*u1+A_([.16*math.sin(g*.12)*(1-u1),0,0]); p=A_([p[0],p[1],z_]) if u1>=1 else p
        tg=(D0+A_([.62,-.35,1.02]) if who=='d' else M0+A_([-.42,-.35,.98])); p=p*(1-go)+tg*go; inn=ss(g,130,152); c_=(D0+A_([.30-.5*(i==2),-.36,-.34])) if who=='d' else (M0+A_([.32,-.46,-.42])); p=p*(1-inn)+c_*inn; dig=ss(g,154,186)
        put(e,p,(.2*math.sin(g*.08),(.9 if i%2 else 2.2)*(1-u1)+.12*math.sin(g*.1),0),s=1-.45*dig); inv=(sw>.75 and out<.35) or inn>.35; vr=ss(g,54,62)*(1-ss(g,86,94)); vr=max(vr,inn); put(v,p+A_([0,.03,0]),s=A_([.47,.20,.25])*max(vr,.01),hide=vr<.03)
        if 0<sw and tr<=0: ev[0].append((xd,.40*math.sin(np.pi*min(sw,.98))**.8,.34))
        if out>0 and out<1: ev[1].append((xd,.30*math.sin(np.pi*out),.36))
        if 0<u1<1 and u1>.85: ev[0].append((xd,-.10*math.sin(np.pi*(u1-.85)/.15),.5))
    top,bot=outline(XX,f,ev); xs_=XX*HW; setv(FC,np.stack([np.repeat(xs_[:,None],NZ,1),np.full((NX,NZ),-1.05),bot[:,None]+(top-bot)[:,None]*UU[None]],-1).reshape(-1,3)); Yg=-1.05+1.0*YY
    setv(TP,np.stack([np.repeat(xs_[:,None],24,1),np.repeat(Yg[None],NX,0),np.repeat(top[:,None],24,1)],-1).reshape(-1,3)); setv(BT,np.stack([np.repeat(xs_[:,None],24,1),np.repeat(Yg[None],NX,0),np.repeat(bot[:,None],24,1)],-1).reshape(-1,3))
    ph=np.linspace(0,2*np.pi,9)
    for o,zz in zip(ED,(top,bot)): setv(o,np.stack([np.repeat(xs_[:,None],9,1),-1.06+.045*np.cos(ph)[None]*np.ones((NX,1)),zz[:,None]+.045*np.sin(ph)[None]],-1).reshape(-1,3))
    q=ss(f,60,110); DC.at(D0+A_([0,0,.05*math.sin(a)]),(0,.10*math.sin(a)+.12*q,0)); MC.at(M0+A_([0,0,.05*math.cos(a)]),(0,.06*math.sin(a+1),0))
    for c,p in LY: c.at(p+.07*A_([math.sin(a+p[0]),0,math.cos(a+p[2])]))
    for e,p,rt in FG: put(e,p+A_([.25*math.sin(f*.03+rt[0]),0,.15*math.sin(f*.04+rt[1])]),(.3*math.sin(rt[0]),rt[1]+.25*math.sin(f*.04+rt[2]),0))
