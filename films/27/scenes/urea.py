# inside a liver cell. MODE ok (0-240: ammonia comes from the blood, CPS1 in the mitochondrion takes it, urea leaves), off (0-240: the enzyme is misshapen, ammonia piles up and spills back into the blood)
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','ok'); r=R3(5); view=std((.7,-14.2,2.0),(0,0,.1),fs=2.2)
TV=Tube(x=(-8,8),z=3.75,y=.2,n=14,Rc=.24,sp=1.9,q=.7,wall=.12,seed=3); TO=Tube(x=(-8,8),z=-4.35,y=.2,n=14,Rc=.24,sp=1.9,q=.7,wall=.12,seed=5) if False else None
HW,HH=2.75,2.15; ZC=.05; om=F_('om',(.74,.30,.14),bump=.3,nscale=5,coat=.35); im=F_('im',(.88,.52,.26),bump=.25,nscale=6,coat=.4); mx=F_('mx',(.36,.15,.10),bump=.35,rough=.7,coat=.05)
def rr(n,hx,hz,p=3.): a=np.linspace(0,2*np.pi,n); c,s=np.cos(a),np.sin(a); return np.column_stack([hx*np.sign(c)*np.abs(c)**(2/p),hz*np.sign(s)*np.abs(s)**(2/p)+ZC])
Yd=np.linspace(-.7,1.6,12); O=rr(301,HW,HH); sh=lambda P:np.stack([np.repeat(P[:,0][:,None],12,1),np.repeat(Yd[None],len(P),0),np.repeat(P[:,1][:,None],12,1)],-1).reshape(-1,3); obj(sh(O),grid(301,12),om); tube(np.column_stack([O[:,0],0*O[:,0]-.7,O[:,1]]),.095,om,10); I=rr(301,HW-.24,HH-.24)
th=np.linspace(0,2*np.pi,301); fold=sum(d*np.exp(-(((th-c0+np.pi)%(2*np.pi)-np.pi)/.045)**4) for c0,d in ((.42,.9),(2.55,.95),(3.75,.8),(5.60,.85),(0.0,.6),(3.14,.65))); cn=A_([0,ZC]); d_=(I-cn)/np.linalg.norm(I-cn,axis=1)[:,None]; I2=I-d_*fold[:,None]; obj(sh(I2),grid(301,12),im); tube(np.column_stack([I2[:,0],0*I2[:,0]-.7,I2[:,1]]),.055,im,8); hv=np.linspace(0,1,16); obj(np.concatenate([np.column_stack([O[:,0]*h,np.full(301,1.6),(O[:,1]-ZC)*h+ZC]) for h in hv]),grid(16,301),mx)
EP=[(-.95,-.25,.95),(.95,-.25,.95),(0,-.35,-.75)]; EN=[Enz(p,.68) for p in EP]
if MD=='off':
    G1,G2=F_('ga',(.44,.42,.40),bump=.45,nscale=5,coat=.1),F_('gb',(.36,.34,.33),bump=.45,nscale=5,coat=.1); JL2,JR2=jaw_(-1,G1,13),jaw_(1,G2,14)
    for E in EN: E.l.data=JL2; E.r.data=JR2
nh=beads([[0,0,0],[.09,0,.06],[-.09,0,.06],[0,0,-.105]],[.085,.048,.048,.048],F_('nh',(.52,.24,.92),bump=.05,coat=.5),l=2); cp=beads([[0,0,0],[.13,0,.05],[-.12,0,.05],[.05,0,-.13],[-.20,0,-.08]],[.085,.08,.075,.075,.07],F_('cp_',(.94,.56,.18),coat=.5),l=2); ur=beads([[0,0,0],[.12,0,-.07],[-.12,0,-.07],[0,0,.13]],[.075,.085,.085,.075],F_('ure',(.42,.80,.62),coat=.5),l=2)
CB=[blob(F_('cy%d'%(i%3),((.40,.28,.32),(.32,.28,.38),(.42,.34,.28))[i%3],bump=.2),6,.22,i,l=2) for i in range(9)]; [inst(CB[i%9],(r.uniform(-5,5),r.uniform(2.0,4.6),r.uniform(-6,2.9)),r.uniform(0,6,3)) for i in range(100)]
KD=beads([[0,0,0]],[.085],F_('nh'),l=2)
if MD=='ok': JB=[(k,t0,inst(nh),inst(cp),inst(ur),None) for k in range(3) for t0 in range(-60+14*k,236,40)]
else: PL=[(inst(nh),r.uniform(),r.uniform(0,2*np.pi),r.uniform()**.5,r.uniform(0,6,3),i%3) for i in range(250)]
FB=[(inst(nh),r.uniform(),r.uniform(-.40,.40),r.uniform(0,6,3)) for _ in range(20 if MD=='ok' else 70)]
def mv(W,u): n=len(W)-1; j=min(int(u*n),n-1); v=u*n-j; return W[j]+(W[j+1]-W[j])*(v*v*(3-2*v)*.6+.4*v)
def frame(f):
    TV.set(lambda x:.62+.02*np.sin(x*1.3),f,T=26)
    if MD=='ok':
        cl=[0,0,0]
        for k,t0,a,b,c,q in JB:
            q=R3(7*k+t0+1000); s=q.uniform(-1,1,6); p=A_(EP[k])+PK*.68; u=(f-t0)/132.
            for o in (a,b,c): o.hide_render=True
            if not 0<u<1: continue
            W=[A_([p[0]*1.1+s[0]*1.2,-.45,3.65]),A_([p[0]*.8+s[1]*.5,-.95,2.45]),A_([p[0]+.15*s[2],-1.0,p[2]+.75]),p]; g=min(1,ss(u,0,.03))
            if u<.42: put(a,mv(W,u/.42)+.03*np.sin(f*.1+s[:3]*5),(s[3],f*.03,0),s=1.05*g,hide=False)
            elif u<.52: cl[k]=max(cl[k],ss(u,.40,.44)*(1-ss(u,.49,.52))); m=ss(u,.455,.475); put(a,p,(0,0,0),s=1.05*(1-m)+1e-3,hide=m>=1); put(b,p,(0,0,0),s=1.1*m+1e-3,hide=m<=0)
            else: v=(u-.52)/.48; W=[p,p+A_([.35*s[4],-.5,-.55]),A_([(1 if s[5]>0 else -1)*(.5+.6*abs(s[4])),-1.05,-1.75]),A_([1.1*s[5],-1.0,-2.9]),A_([1.6*s[5]+.4,-.9,-4.1])]; w=mv(W,v); m=ss(v,.55,.65); e=1-ss(v,.90,1.); put(b,w,(0,f*.04,s[0]),s=1.1*(1-m)+1e-3,hide=m>=1); put(c,w,(0,f*.04,s[0]),s=1.15*m*e+1e-3,hide=m<=0)
        for E,c in zip(EN,cl): E.pose(c,0,f)
        for o,u,q,ph in FB: x=(u*9+f*.07)%9-4.5; put(o,(x,-.42,3.75+q),ph+f*.02,s=.9*min(1,4*(4.5-abs(x)))+1e-3)
    else:
        for i,E in enumerate(EN): E.pose(.0,.45+.10*math.sin(f*.05+i),f); E.r.rotation_euler=(.35,.55+.05*math.sin(f*.04+i),.3); E.l.rotation_euler=(-.25,-.35,.2)
        for i,(o,u,an,q,ph,k) in enumerate(PL):
            t0=2+206*u; w=(f-t0)/44.; 
            if w<=0: put(o,hide=True); continue
            w=min(w,1.); a=A_([2.6*math.cos(an)*q,-.45,3.65]); inn=u<.62; tg=A_([2.15*q*math.cos(an),-1.0-.35*abs(math.sin(i)),ZC+1.65*q*math.sin(an)]) if inn else A_([3.0*q*math.cos(an),-1.0,2.62+.30*math.sin(an*3)]); W=[a,A_([.8*a[0],-1.0,2.6]),tg]; p=mv(W,w)+.07*np.sin(f*.08+ph)*w
            if inn and i%3==0: b=ss(f,t0+44,t0+60); nr=A_(EP[k])+PK*.68+A_([.2*math.cos(an),-.45,.45]); p=p+(nr-p)*.6*b*abs(math.sin((f-t0)*.05))
            put(o,p,ph+f*.02,s=1.05*ss(w,0,.08)+1e-3,hide=False)
        for o,u,q,ph in FB: x=(u*9+f*.07)%9-4.5; k=ss(f,10+190*u,40+190*u); put(o,(x,-.42,3.75+q),ph+f*.02,s=k*min(1,4*(4.5-abs(x)))+1e-3,hide=k<=0)
