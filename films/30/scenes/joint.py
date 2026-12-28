# a small joint cut lengthwise. MODE=ok: healthy, loop 0..119. MODE=ra: the lining swells, creeps over the cartilage, eats bone, 0..200. MODE=gout: needles of urate grow, the joint swells, 0..160. MODE=clear: they dissolve, 0..160
from scipy.ndimage import distance_transform_edt as edt_, gaussian_filter as gf_
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','ok'); r=R3(5); GO=MD in('gout','clear')
NX_,NZ_=560,980; X=np.linspace(-3.5,3.5,NX_); Z=np.linspace(-6.3,6.4,NZ_); hx,hz=X[1]-X[0],Z[1]-Z[0]; Xg,Zg=np.meshgrid(X,Z,indexing='ij'); S=np.abs(Xg); P2=np.column_stack([Xg.ravel(),Zg.ravel()]); N1=nz(P2,3,3).reshape(Xg.shape); N2=nz(P2,9,4).reshape(Xg.shape); N3=nz(P2,1.6,8).reshape(Xg.shape); sv=lambda x:1/(1+np.exp(-np.clip(x,-40,40))); inn=lambda m:edt_(m,sampling=(hx,hz)); out_=lambda m:edt_(~m,sampling=(hx,hz))
HZ,HRX,HRZ=2.15,1.52,1.32; zh=lambda x:HZ-HRZ*np.sqrt(np.clip(1-(np.minimum(np.abs(x),HRX*.999)/HRX)**2,0,1))
w1=.92+.05*np.sin(Zg*1.1); HEAD=((S/HRX)**2+((Zg-HZ)/HRZ)**2<1)|((Zg>HZ)&(S<np.maximum(w1,HRX*np.sqrt(np.clip(1-((Zg-HZ)/2.3)**2,0,1)))))
zb=zh(np.minimum(S,1.22))-.56+.10*np.clip(S-1.22,0,1); w2=.86+.66*sv((Zg+1.15)/.26); BASE=(Zg<zb)&(S<np.where(Zg>-.1,1.52-.35*np.clip(Zg+.1,0,1)**2,w2)); q_=R3(9); VP=np.column_stack([q_.uniform(-1.7,1.7,1500),q_.uniform(-6.5,6.5,1500)]); vd,_=cKDTree(VP).query(P2,k=2); VO=(vd[:,1]-vd[:,0]).reshape(Xg.shape); FP=np.column_stack([q_.uniform(-3.6,3.6,900),q_.uniform(-6.5,6.5,900)]); fd,_=cKDTree(FP).query(P2,k=2); FO=(fd[:,1]-fd[:,0]).reshape(Xg.shape)
def fin(p): return 2.55+.10*np.cos(Z*.9)+(.50*p)*np.exp(-((Z-.75)/1.75)**2)      # half width of the finger
def capx(p): return 1.70+(.30+.52*p)*np.exp(-((Zg-.72)/1.25)**2)-1.15*np.clip((np.abs(Zg-1.0)-1.15-.30*p)/.85,0,1)**1.7
def tissue(p,ero,red):
    """p swelling 0..1, ero destruction 0..1, red inflammation 0..1 -> colours and relief"""
    ex=1.50-1.05*ero; notch=lambda x0,z0,a,b:((S-x0)/a)**2+((Zg-z0)/b)**2<(1+.18*N2*.6); er1=notch(1.50,1.62,.42*ero+1e-3,.46*ero+1e-3) if ero>.02 else S<0; er2=notch(1.50,.42,.44*ero+1e-3,.44*ero+1e-3) if ero>.02 else S<0; H=HEAD&~er1; B=BASE&~er2; bone=H|B
    dh=Zg-0*S; tc=.22*(1-.55*ero); surf=zh(S); ch=(~HEAD)&(out_(HEAD)<tc*np.clip((1.42-S)/.25,0,1)**.5)&(Zg<HZ-.15)&(S<ex); cb=(Zg>=zb-.02)&(Zg<zb+(.20*(1-.55*ero))*np.clip((1.36-S)/.25,0,1)**.5)&(S<ex)&~HEAD; cart=(ch|cb)&~bone; cx=capx(p); J=(S<cx)&(Zg>-1.05-.25*p)&(Zg<2.95+.3*p)&~bone&~cart; F=fin(p)[None]
    dcap=cx-S; ts=.12+1.5*p*(.35+.65*ero)+.05*N1*p; syn=J&((dcap<ts)|((Zg>2.2)|(Zg<-.35)))&~((Zg<zh(S)-.18)&(Zg>zb+.16)&(S<np.maximum(ex,.02)))
    c=np.zeros(Xg.shape+(3,)); c[:]=(.95,.74,.62); lay=lambda m,col,k=1.: c.__setitem__(slice(None),c*(1-(np.clip(m*1.,0,1)*k)[...,None])+A_(col)*(np.clip(m*1.,0,1)*k)[...,None])
    lay(S<F-.42,(.98,.82,.46)); lay((S<F-.42)&(FO<.035),(.90,.64,.38)); td=(S>1.62+.55*p*np.exp(-((Zg-.72)/1.5)**2)+.42)&(S<1.62+.55*p*np.exp(-((Zg-.72)/1.5)**2)+.66); lay(td,(.96,.92,.86)); lay(td&(np.sin((S-1.6)*70+1.2*N1)>.3),(.80,.72,.66),.6); lay((S>F-.42),(.92,.64,.54)); lay((S>F-.13),(.46,.27,.18)); lay((S>F-.42)&(S<F-.36),(.86,.52,.44))
    lay((S>1.6)&(S<F-.13),(.88,.22,.18),.42*red*np.exp(-((Zg[0]-.72)/1.8)**2)[None]); lay((S<cx+.15)&(Zg>-1.35-.25*p)&(Zg<3.2+.3*p),(.93,.84,.78)); lay((S<cx+.15)&(S>cx)&(np.sin(S*60+Zg*2)>.2)&(Zg>-1.35-.25*p)&(Zg<3.2+.3*p),(.80,.68,.62),.6)
    lay(J,(.90,.80,.52)); lay(J&(N3>.8),(.95,.88,.64),.6); lay(syn,A_([.90,.50,.46])*(1-red)+A_([.72,.16,.17])*red); lay(syn&(np.sin(dcap*26+2.2*N1+Zg*1.5)>.45),A_([.97,.68,.62])*(1-red)+A_([.90,.38,.34])*red,.6); lay(syn&(np.abs(N2-.4)<.10),(.60,.05,.06),.85*red)
    lay(cart,(.76,.88,.95)); lay(cart&(np.abs(N1)<.16),(.88,.95,.99),.6); db=inn(bone); lay(bone,(.86,.34,.27)); lay(bone&(VO<.034+.02*np.exp(-db/.5)),(.98,.90,.76)); cort=.06+.17*np.clip((np.abs(Zg-1.)-1.7)/1.6,0,1); lay(bone&(db<cort),(.99,.94,.82)); lay(bone&(np.abs(Zg-1.)>3.)&(S<.42+.03*N1),(.97,.78,.42),.85)
    if ero>.02: lay((er1&HEAD)|(er2&BASE),(.74,.17,.17)); lay(((er1&HEAD)|(er2&BASE))&(np.sin(N1*3+Zg*20)>.4),(.92,.44,.38),.6)
    h=.10*bone+.16*cart*np.clip(inn(cart)/.08,0,1)+.10*syn*np.clip(inn(syn)/.10,0,1)*(1+.5*p)-.05*(J&~syn)+.05*(S>F-.42)-.03*(bone&(VO>.06)&(db>cort)); h=gf_(h,1.3); return np.clip(c,0,1),h
Y0=-1.2; FG=grid(NX_,NZ_); Wm=fin(1. if MD!='ok' else 0.); KEEP_=(S<Wm[None]+.02).ravel(); FM=cmesh('fc',np.column_stack([Xg.ravel(),np.full(Xg.size,Y0),Zg.ravel()]),FG[KEEP_[FG].all(1)],np.ones((Xg.size,3))*.5,vmat('jnt',rough=.45,bump=.16,ns=7,coat=.25))
sk=F_('sk',(.40,.22,.14),bump=.35,nscale=8,coat=.15); an=np.linspace(0,np.pi,46); SK=obj(np.zeros((NZ_//4*46,3)),grid(NZ_//4,46),sk); Zs=Z[::4][:NZ_//4]; ED=[obj(np.zeros((NZ_//4*9,3)),grid(NZ_//4,9),sk) for _ in (0,1)]
LV={'ok':lambda f:(0,0,0),'ra':lambda f:(ss(f,8,120),ss(f,60,190),ss(f,4,70)),'gout':lambda f:(.62*ss(f,56,140),0,ss(f,48,120)),'clear':lambda f:(.62*(1-ss(f,40,140)),0,1-ss(f,24,120))}[MD]
# drops of joint fluid gliding between the cartilages
dr=ball(see('syf',(.98,.92,.62),.32,rough=.08,coat=1.),3); DR=[(inst(dr),r.uniform(-1.25,1.25),r.uniform(0,6.28),r.uniform(.03,.05)) for _ in range(26)]
if GO:   # urate needles: sheaves lying on the cartilage and free in the fluid
    nd=tubedr(np.column_stack([0*np.linspace(-1,1,9),0*np.linspace(-1,1,9),np.linspace(-1,1,9)]),.045*np.clip(1-np.abs(np.linspace(-1,1,9))**3,.05,1),F_('ura',(.98,.97,.90),rough=.18,bump=.05,mottled=.05,coat=.8),6); CR=[]
    for i in range(330):
        if i<220: x=r.uniform(-1.42,1.42); up=i%2; z=(zh(x)-.24-r.uniform(0,.05)) if up else (zh(min(abs(x),1.22))-.35+r.uniform(0,.05)); y=Y0-r.uniform(.10,.30); th=r.normal(0,.9)+(np.pi/2 if r.uniform()<.6 else 0); L=r.uniform(.10,.22)
        else: s_=r.choice([-1,1]); x=s_*r.uniform(1.50,2.02); z=r.uniform(-.4,2.3); y=Y0-r.uniform(.14,.32); th=r.uniform(0,3.14); L=r.uniform(.11,.24)
        CR.append((inst(nd),A_([x,y,z]),A_([r.normal(0,.35),th,0]),L,r.uniform()))
    NE=[(neutrophil(.27,60+i,l=4),s_,z,t) for i,(s_,z,t) in enumerate(((1,1.95,70),(-1,1.6,80),(1,.75,88),(-1,.45,96),(1,-.2,104),(-1,2.2,112)))]
view=std((.6,-13.0,1.6),(0,0,.0)); last=[None]
def frame(f):
    p,e,rd=LV(f)
    if last[0]!=(p,e,rd): c,h=tissue(p,e,rd); setc(FM,c.reshape(-1,3)); setv(FM,np.column_stack([(np.sign(Xg)*np.minimum(S,fin(p)[None])).ravel(),Y0-h.ravel(),Zg.ravel()])); last[0]=(p,e,rd)
    W=fin(p)[::4][:len(Zs)]; setv(SK,np.stack([W[:,None]*np.cos(an)[None],Y0+W[:,None]*.95*np.sin(an)[None],np.repeat(Zs[:,None],46,1)],-1).reshape(-1,3)); q=np.linspace(0,2*np.pi,9)
    for s_,o in zip((-1,1),ED): setv(o,np.stack([s_*W[:,None]-s_*.03+.075*np.cos(q)[None],np.repeat((Y0-.03+.075*np.sin(q))[None],len(Zs),0),np.repeat(Zs[:,None],9,1)],-1).reshape(-1,3))
    a=2*np.pi*f/120
    for o,x,u,s in DR: x_=x+.10*math.sin(a+u); put(o,(x_,Y0-.10,float(zh(x_))-.29),s=A_([1.5,.7,.8])*s*(1-e)*(1-.6*p),hide=e>.97)
    if GO:
        for o,b,rt,L,u in CR: g=ss(f,2+56*u,30+60*u) if MD=='gout' else 1-ss(f,16+92*u,48+100*u); put(o,b+A_([.18*p*np.sign(b[0])*(abs(b[0])>1.46),0,0]),rt,s=A_([1,1,1])*L*g+1e-4,hide=g<.01)
        for c,s_,z,t in NE:
            k=ss(f,t-30,t+8) if MD=='gout' else 1-ss(f,30+(t-70),90+(t-70)); x=s_*(2.25*(1-k)+1.74*k+.16*p); c.at((x,Y0-.42*k+.6*(1-k),z+.5*(1-k)),(0,.2*math.sin(a+z)+2*(1-k),0),sc=max(ss(k,.0,.45),.001)); hide(c.e,k<.01)
