# the long thread virus and the guards. Threads come (0-50), a macrophage swallows them (34-80), they multiply inside (70-130) and it pours out signals (84-150); lymphocytes nearby die without a virus in them (96-160); antibodies from the laboratory sit on the spikes, and the threads stay outside (160-239)
exec(open(HERE+'/lib.py').read()); r=R3(8); MR=1.95; MP=A_([-1.0,.2,-2.0]); MC=macrophage(MR,3,l=6,feet=(((.9,-.1,.55),.55,.05),((-.2,0,1),.45,.06),((-.95,0,.3),.4,.05),((.85,0,-.6),.45,.05)))
TM=[thread_me(3.0,.075,k+1,bend=.30,hook=k!=1) for k in range(4)]; SMT=[thread_me(1.0,.030,k+3,bend=.4,hook=k%2==0) for k in range(4)]
# outside threads: mesh, start, resting place, angle ; the first two are swallowed
OT=[(0,(-3.8,-.9,4.6),(-1.2,-1.0,1.7),.35,1),(1,(3.9,-1.0,3.0),(.95,-1.0,-.35),1.25,1),(2,(4.6,-.6,5.4),(.95,-.9,3.35),-.35,0),(3,(5.0,-.8,1.0),(1.55,-.9,1.55),.42,0),(1,(-5.,-.7,1.0),(-1.55,-.9,3.0),-.55,0)]
TO=[(inst(TM[a]),A_(s),A_(e),g,k) for a,s,e,g,k in OT]; bub=ball(see('phg',(.98,.86,.78),.20,rough=.05,coat=1.),3)
IN=[]
for k in range(64):
    a,q=r.uniform(0,6.283),r.uniform(.12,1)**.5*.80; p=A_([q*math.cos(a)*MR,-.33*MR-.10-.05*r.uniform(),q*math.sin(a)*MR]); IN.append((inst(SMT[k%4],par=MC.e),p,r.uniform(0,6.28),r.uniform()))
LY=[(lymphocyte(.62,k+2,l=5),A_(p),t) for k,(p,t) in enumerate((((2.05,.3,-1.9),96),((1.75,.4,-3.7),108),((.35,.5,-4.75),118),((-2.3,.6,-4.75),126)))]; fr_=ball(F_('apo',(.44,.34,.58),bump=.4,coat=.4),3,b=.10); FG=[(inst(fr_),k%4,r.normal(0,1,3),r.uniform(.09,.21)) for k in range(44)]
sg=ball(glow('sig',(.98,.35,.62),1.5),2,b=.1); SG=[(inst(sg),r.uniform(),r.uniform(0,6.283),r.normal(0,1,3)) for _ in range(150)]
ABM=ab_me((.34,.60,.95),.95); AB=[]
for j in (2,3,4):
    P=A_(TM[OT[j][0]]['P']).reshape(-1,3); T,S,N=frames(P,(0,1,0))
    for k in range(17):
        i=int(4+k*3.75); b=r.choice([0,math.pi])+r.uniform(-.75,.75) if k%4 else -1.2; n=math.cos(b)*S[i]+math.sin(b)*N[i]; n=n if n[1]<.6 else -n; tg=P[i]+n*(.075*1.5+.13); o=inst(ABM,par=TO[j][0]); Zx=-n; X_=T[i]-Zx*(T[i]@Zx); X_/=np.linalg.norm(X_); M=Matrix(A_([X_,np.cross(Zx,X_),Zx]).T.tolist()); AB.append((o,tg,M.to_euler(),n,r.uniform(),r.normal(0,1,3)))
view=std((1.2,-13.8,1.2),(0,0,-.55),fs=5,lens=44,bg=(.050,.016,.024)); rb=rbcd(.42); BK=[(inst(rb),A_([r.uniform(-7,7),r.uniform(5,10),r.uniform(-7,7)]),r.uniform(0,6,3)) for _ in range(46)]
def frame(f):
    z=ss(f,150,205); wob=.02*math.sin(f*.09)
    MC.at(MP,(0,wob,0)); MC.deform(lambda V:V*(1+.018*np.sin(V[:,[0]]*2.2+f*.10)+.018*np.sin(V[:,[2]]*2.7-f*.08)))
    for j,(o,s,e,g,eat) in enumerate(TO):
        u=ss(f,-18+6*j,34+8*j) if eat else ss(f,60+14*(j-2),130+10*(j-2)); p=lerp(s,e,u)+A_([.05*math.sin(f*.05+j),0,.05*math.cos(f*.06+j)])
        if eat: w=ss(f,40+10*j,76+10*j); c=MP+A_([-.25+.75*j,-.33*MR-.12,.55-.65*j]); p=lerp(p,c,w); sc=1-.62*w; h=ss(f,96+6*j,112+6*j); put(o,p,(0,g+.5*w+.03*math.sin(f*.06),0),max(sc*(1-h),1e-3),hide=h>.97)
        else: put(o,p,(.0,g+.05*math.sin(f*.04+j)+(1-u)*.8,0),1.)
    for o,p,a,q in IN: u=ss(f,72+56*q,90+56*q); put(o,p+A_([.03*math.sin(f*.06+a),0,.03*math.cos(f*.07+a)]),(0,a+.08*math.sin(f*.05+a),0),max(u,1e-3),hide=u<=0)
    for k,(C,p,t0) in enumerate(LY):
        u=ss(f,t0,t0+34); C.deform(lambda V:V*(1+u*.17*nz(V/.62,4.5,k+3)[:,None])); C.at(p+A_([.04*math.sin(f*.05+k),0,.04*math.cos(f*.06+k)]),(0,.2*math.sin(f*.03+k),0),max(1-.55*u-.45*ss(f,t0+30,t0+40),1e-3)); hide(C.e,f>t0+40)
    for o,k,v,s in FG: t0=LY[k][2]; u=ss(f,t0+22,t0+60); put(o,LY[k][1]+A_([.42*np.clip(v[0],-1.6,1.6),-.3+.1*v[1],.42*np.clip(v[2],-1.6,1.6)])*u,v*2+f*.01,s*min(1,u*4)*(1-.35*ss(f,190,239))+1e-4,hide=u<=0)
    for o,q,a,v in SG: b=(f-84-52*q)/34.; d=A_([math.cos(a),0,math.sin(a)]); put(o,MP+A_([0,-.95,0])+d*(MR*.85+3.2*max(0,b))+.10*v,s=.052*min(1,max(b,0)*5+.01)*(1-max(0,min(1,b))**3)+1e-4,hide=not 0<b<1)
    for o,tg,R_,n,q,v in AB: u=ss(f,156+38*q,186+38*q); put(o,tg+(n*3.2+v*.9+A_([.6,0,0]))*(1-u),None,1.,hide=u<=0); o.rotation_euler=(R_[0]+(1-u)*v[0]*1.5,R_[1]+(1-u)*v[1]*1.5,R_[2])
    for o,p,rt in BK: put(o,p+A_([.02*f,0,0]),rt+f*.006)
    view((1.2,-13.8+2.6*z,1.2+1.2*z),(.05*z,0,-.55+2.0*z))
