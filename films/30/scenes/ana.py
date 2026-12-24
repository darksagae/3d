# above: an airway cut across. below: a small blood vessel cut open. MODE=ana: airway closes, vessel widens and leaks. MODE=adr: adrenaline comes, both recover. 0..180
exec(open(HERE+'/lib.py').read()); ADR=os.environ.get('MODE','ana')=='adr'; r=R3(5); CX,CZ,Y0=0.,2.55,-1.2; NA=300; an=np.linspace(0,2*np.pi,NA+1)
# rings from the inside: lining, soft layer under it, muscle, outer tissue with cartilage. NL points per ring
NL=[8,16,22,30]; U=np.concatenate([np.linspace(0,1,n,endpoint=(k==3))+k for k,n in enumerate(NL)]); NU_=len(U); Ug,Ag=np.meshgrid(U,an,indexing='ij'); u,a=Ug.ravel(),Ag.ravel(); n=nz(np.column_stack([np.cos(a)*2,np.sin(a)*2,u]),3,3); n2=nz(np.column_stack([np.cos(a)*3,np.sin(a)*3,u*2]),6,5); c=np.tile(A_([.96,.72,.66]),(len(u),1))
c=paint(c,(u<1),(.92,.52,.46)); c=paint(c,(u<1)*(np.abs(u-.62)<.2)*(np.sin(a*110)>-.1),(.40,.14,.32)); c=paint(c,(u<.2),(.99,.86,.78)); c=paint(c,(u>=1)*(u<2)*(n2>.9),(.98,.86,.80)); m=(u>=2)*(u<3); c=paint(c,m,(.74,.26,.22)); c=paint(c,m*(np.sin(u*40+n*2+a*3)>.35)*.55,(.90,.46,.38)); o=(u>=3); c=paint(c,o,(.95,.80,.70))
cart=o*(np.abs(u-3.48)<.24+.03*n)*(np.sin(a*3+.6)>-.62); c=paint(c,cart,(.72,.82,.90)); c=paint(c,cart*(n2>.8),(.54,.66,.80)); c=paint(c,o*(u>3.94),(.80,.52,.44))
AW=cmesh('aw',np.zeros((len(u),3)),grid(NU_,NA+1),np.clip(c,0,1),vmat('awm',rough=.5,bump=.22,ns=5,coat=.15)); YB=np.linspace(0,3.6,26); IN=obj(np.zeros((26*(NA+1),3)),grid(26,NA+1),F_('awi',(.86,.44,.40),bump=.35,nscale=4,coat=.55)); OU=obj(np.zeros((26*(NA+1),3)),grid(26,NA+1)[:,::-1],F_('awo',(.80,.52,.44),bump=.3,coat=.2))
def rings(k):   # k=0 open, 1 closed
    fold=(.035+.10*k)*np.sin(an*9)+(.02+.05*k)*np.sin(an*5+1); b0=(1.12*(1-k)+.34*k)*(1+fold); sw=.16+.40*k; mu=.17+.13*k; b1=b0+.15; b2=(1.12+.31)*(1-k)+k*(1.02)+.02*np.sin(an*4); b2=np.maximum(b2,b1+.05); b3=b2+mu; b4=2.02-.05*k+.02*np.sin(an*3); return [b0,b1,b2,b3,b4]
def ring_xy(B): U0=np.minimum(U.astype(int),3); w=U-U0; B=A_(B); return B[U0]*(1-w)[:,None]+B[U0+1]*w[:,None]
me=O2(.085); AIR=[(inst(me),r.uniform(),r.uniform(0,2*np.pi),r.uniform(0,1)**.5,r.uniform(0,6,3),i/130.) for i in range(130)]
mu_=ball(F_('mucs',(.78,.86,.62),rough=.2,coat=.7),3,b=.1); MU=[(inst(mu_),r.uniform(0,2*np.pi),r.uniform(.10,.19)) for _ in range(9)]
ZV=-2.05; T=Tube(x=(-6.2,6.2),z=ZV,y=.0,wall=.15,n=26,Rc=.36,sp=2.7,q=.95,seed=3); collagen(50,(-8,8),(1.2,4.6),(-6.6,-.2),4); collagen(14,(-8,8),(3.0,4.6),(.2,6.6),5)
pr=[blob(F_('alb',(.94,.80,.36),coat=.3),6,.13,1),blob(F_('fib',(.62,.76,.58),coat=.3),7,.15,2)]; LK=[(inst(pr[i%2]),r.uniform(),r.uniform(-3.8,3.8),r.choice([-1,1]),r.normal(0,1,2),r.uniform(0,6,3),r.uniform(.6,1.7)) for i in range(90)]; IP=[(inst(pr[i%2]),r.uniform(),r.uniform(-.75,.75),r.uniform(-.7,.1),r.uniform(0,6,3)) for i in range(36)]
gd=F_('gap',(.12,.02,.02),rough=.9,coat=0,mottled=0); GP=[(inst(ball(gd,2)),x,s_) for x in np.arange(-5.6,5.7,.8) for s_ in (-1,1)]
hs=ball(glow('hs',(.98,.30,.56),.35),2); HS=[(inst(hs),A_([r.uniform(-3.4,3.4),r.uniform(-1.6,-.9),r.uniform(-3.9,5.)]),r.uniform(0,6,3),r.uniform()) for _ in range(46)]
ad=blob(glow('adrn',(.30,.95,.62),.45),5,.085,3); AD=[(inst(ad),r.uniform(),(r.uniform(-5,5),r.uniform(-.75,.75),r.uniform(-.8,.0)),r.uniform(0,2*np.pi),r.uniform(0,6,3),i%2) for i in range(70)] if ADR else []
view=std((.5,-13.0,1.2),(0,0,.15))
def frame(f):
    k=1-ss(f,56,150) if ADR else ss(f,14,120); q=.02*math.sin(2*np.pi*f/60); B=rings(k); R=ring_xy(B); ca,sa=np.cos(an)[None],np.sin(an)[None]; setv(AW,np.stack([CX+R*ca,np.full_like(R,Y0)+.02*n.reshape(R.shape),CZ+R*sa],-1).reshape(-1,3))
    for o,b in ((IN,B[0]),(OU,B[4])): setv(o,np.stack([CX+np.repeat((b*np.cos(an))[None],26,0),Y0+np.repeat(YB[:,None],NA+1,1),CZ+np.repeat((b*np.sin(an))[None],26,0)],-1).reshape(-1,3))
    rm=.92*(1.12*(1-k)+.34*k)*.86; show=1-.82*k
    for o,u_,an_,q_,rt,i in AIR: g=(f*(1-.55*k)/70+u_)%1 if not ADR else (f/85.+u_)%1; put(o,(CX+rm*q_*math.cos(an_),Y0+2.6-3.3*g,CZ+rm*q_*math.sin(an_)),rt+f*.03,s=min(1,8*g,6*(1-g))*float(np.clip((show-i)*12,0,1))+1e-4,hide=i>show)
    for o,an_,s in MU: b=float(np.interp(an_,an,B[0])); put(o,(CX+(b-.05)*math.cos(an_),Y0-.02,CZ+(b-.05)*math.sin(an_)),s=A_([1,.6,1])*s*max(k,.01),hide=k<.05)
    RV=.62+.56*k; T.set(lambda x:RV+.02*np.sin(x*1.4),0,stop=None); ph=PH[f] if f<len(PH) else PH[-1]; T.set(lambda x:RV+.02*np.sin(x*1.4),ph,T=34)
    gk=ss(k,.25,.8)
    for o,x,s_ in GP: put(o,(x,-.0,ZV+s_*(RV+.075)),s=A_([.085*gk+1e-4,.10,.10]),hide=gk<.03)
    for o,u_,x,s_,v,rt,d in LK:
        g=(f/80.+u_)%1; X_=round((x+5.6)/.8)*.8-5.6; z=s_*(RV-.25+(d+.35)*g); put(o,(X_+v[0]*.42*max(0,g-.15),-.22-.25*g+.08*v[1],ZV+z),rt+f*.02,s=min(1,8*g,4*(1-g))*gk+1e-4,hide=gk<.03)
    for o,u_,y_,yy,rt in IP: x=((f/150.+u_)%1)*11-5.5; put(o,(x,-.05+yy*.3,ZV+y_*RV*.85),rt+f*.02)
    for o,p,rt,w in HS: hk=(1-ss(f,40+60*w,80+60*w)) if ADR else ss(f,2+20*w,22+20*w); put(o,p+.18*A_([math.sin(f*.04+rt[0]),0,math.cos(f*.035+rt[1])]),s=.060*hk+1e-4,hide=hk<.02)
    for o,u_,(x,y_,yy),an_,rt,w in AD:
        g=ss(f,4+34*u_,40+34*u_); e_=1-ss(f,120+40*u_,175)
        if w: t=A_([x*.8,-.25,ZV+np.sign(y_)*(RV+.02)]); st=A_([x-6.5,-.3,ZV+y_*.6])
        else: b=float(np.interp(an_,an,(B[2]+B[3])/2)); t=A_([CX+b*math.cos(an_),Y0-.08,CZ+b*math.sin(an_)]); st=A_([CX+5.2*math.cos(an_),Y0-.5,CZ+5.2*math.sin(an_)])
        put(o,st*(1-g)+t*g,rt+f*.01,s=min(1,g*8)*e_+1e-4,hide=g<=0 or e_<.02)
PH=np.concatenate([[0],np.cumsum([1-.62*((1-ss(f,56,150)) if ADR else ss(f,14,120)) for f in range(400)])])
