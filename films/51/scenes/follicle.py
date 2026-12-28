# the ovary cut open. no MODE 0..240: many resting eggs, a group grows (25-110), one leads, LH flood (112-136), burst (142), yellow body (165-210), scar. MODE=quiet 0..160 (pill): nothing grows. MODE=many 0..160: polycystic
exec(open(HERE+'/lib.py').read()); MO=os.environ.get('MODE',''); r=R3(5); OC=A_([0,.75]); OA,OB=2.72,3.25
u_=np.linspace(0,1,70); a_=np.linspace(0,2*np.pi,361); U,A=np.meshgrid(u_,a_,indexing='ij'); U,A=U.ravel(),A.ravel(); wob=1+.022*np.sin(3*A+1)+.016*np.sin(5*A+2)+.01*np.sin(9*A)
XZ=np.column_stack([OA*U*wob*np.cos(A),OB*U*wob*np.sin(A)]); n1=nz(XZ,1.1,3); n2=nz(XZ,5,4); th_=.045+(.05 if MO=='many' else 0)
c=mix((.80,.50,.44),(.90,.68,.60),np.clip(.5+.45*n1,0,1))*(1+.05*n2)[:,None]; sw=np.sin(XZ[:,0]*6+2.2*np.sin(XZ[:,1]*1.8)+1.2*n1); c=paint(c,(sw>.86)*.45*(U<.93),(.97,.82,.74)); c=paint(c,np.clip((.42-U)/.2,0,1)*.45,(.66,.24,.24)); c=paint(c,U>1-th_*1.5,(.96,.90,.86)); c=paint(c,U>.993,(.80,.62,.60))
OV=cmesh('ov',np.column_stack([XZ[:,0],0*U,XZ[:,1]]),grid(70,361),c,vmat('ovm',rough=.42,bump=.22,ns=3,coat=.35)); BK=cmesh('ovb',np.column_stack([XZ[:,0]*1.004,.1+1.5*np.sqrt(np.clip(1-U**2,0,1)),XZ[:,1]*1.004]),grid(70,361)[:,::-1],np.tile(A_([.94,.84,.80]),(len(U),1)),vmat('ovc',rough=.35,bump=.2,coat=.5))
av=F_('art',(.72,.10,.08),coat=.4); vv=F_('vei',(.28,.26,.52),coat=.35); from scipy.interpolate import CubicSpline as CS
for i in range(9):   # vessels of the centre
    a=i/9*2*np.pi+.3+r.uniform(-.28,.28); kk=r.uniform(.6,1.12); q=A_([[3.6,-.9],[1.9,-.35],[.5,.35]]) if 0 else A_([[.25*math.cos(a),.3*math.sin(a)],[.75*math.cos(a+.35),.95*math.sin(a+.35)],[1.2*math.cos(a+.1),1.55*math.sin(a+.1)],[1.6*math.cos(a+.3),2.05*math.sin(a+.3)]]); q=q*A_([[1,1]]+[[kk,kk]]*3); w=CS(np.linspace(0,1,4),q)(np.linspace(0,1,50)); inst(tubedr(np.column_stack([w[:,0],0*w[:,0]+.0,w[:,1]+OC[1]]),np.linspace(.085,.02,50),av if i%2 else vv,10))
e0=empty((0,0,OC[1])); OV.parent=e0; BK.parent=e0
# resting follicles under the surface
pf=ball(F_('prf',(.98,.80,.60),bump=.15,coat=.3),3,(.075,)*3); pr=ball(F_('prg',(.80,.42,.40),bump=.3),3,(.10,.05,.10)); pn=ball(F_('nu',(.34,.12,.30)),2,(.032,)*3); RS=[]
for i in range(150):
    a=r.uniform(0,2*np.pi); k=r.uniform(.84,.95); p=A_([OA*k*math.cos(a),-.02,OB*k*math.sin(a)+OC[1]])
    if any(np.linalg.norm(p-q)<.23 for q,_ in RS): continue
    e=empty(p); inst(pr,par=e); inst(pf,(0,-.035,0),par=e); inst(pn,(.01,-.10,.01),par=e); RS.append((p,e))
class Folc:   # one growing follicle: painted dish. state g 0..1 = solid to fluid-filled; lut 0..1 = yellow body
    def __init__(s,seed,ea):
        u=np.linspace(0,1,56); a=np.linspace(0,2*np.pi,181); s.u,s.a=[q.ravel() for q in np.meshgrid(u,a,indexing='ij')]; s.x=s.u*np.cos(s.a); s.z=s.u*np.sin(s.a); q=np.column_stack([s.x,s.z]); n=nz(q,4,seed); dots=nz(q,17,seed+1); s.ea=ea; rw=.80+.03*np.sin(4*s.a+seed)
        ce=np.hypot(s.x-.46*math.cos(ea),s.z-.46*math.sin(ea)); s.ce=ce; gran=mix((.96,.70,.56),(.66,.34,.48),np.clip(.5+1.1*dots,0,1)); s.c0=paint(gran,s.u>.90,(.78,.32,.30)); flu=mix((.99,.86,.62),(.97,.78,.52),np.clip(.5+.5*n,0,1)); flu=flu*(1-.42*np.clip((s.u-rw+.30)/.30,0,1)**2*np.clip(.55+.6*np.sin(s.a),0,1))[:,None]; s.c1=paint(paint(gran,(s.u<rw)*(ce>.40),flu),s.u>.915,(.78,.30,.28)); s.c1=paint(s.c1,(s.u>.965),(.90,.60,.52)); s.flu=(s.u<rw)*(ce>.40)
        fo=.5+.5*np.sin(s.a*9+2.6*nz(q,2.2,seed+5)+3*n+6*s.u); s.c2=mix((.98,.76,.18),(.92,.56,.12),np.clip(.5+.6*dots,0,1)); s.c2=paint(s.c2,(fo>.90)*(s.u>.30)*.8,(.76,.26,.18)); s.c2=paint(s.c2,s.u<.26+.06*n,(.66,.12,.12)); s.c2=paint(s.c2,s.u>.94,(.84,.46,.34)); s.c3=np.tile(A_([.96,.92,.88]),(len(s.u),1))*(1+.04*n)[:,None]; s.fo=fo
        s.o=cmesh(f'fo{seed}',np.zeros((len(s.u),3)),grid(56,181),s.c0,vmat('fom',rough=.30,bump=.10,ns=6,coat=.6))
    def set(s,p,R,g,lut=0,scar=0,col=0):
        R=max(R,1e-3); d=.34*g*(1-lut)*s.flu*np.clip((.86-s.u)/.12,0,1)*np.clip((s.ce-.40)/.10,0,1); sh=1-col*.035*(s.fo-.3)*(s.u>.6); V=np.column_stack([p[0]+R*s.x*sh,-.05-.05*np.clip((s.u-.72)/.12,0,1)*(1-s.u**8)*g*(1-lut)-.05*lut*(1-s.u**4)+0*d,p[1]+R*s.z*sh]); setv(s.o,V); c=s.c0*(1-g)+s.c1*g; c=c*(1-lut)+s.c2*lut; c=c*(1-scar)+s.c3*scar; setc(s.o,c); hide(s.o,R<.02)
def onp(a,k): return A_([OA*k*math.cos(a),OB*k*math.sin(a)+OC[1]])
view=std((.5,-13.0,1.6),(-.05,0,.55),fs=3.)
if MO=='many':
    N=14; AN=[i/N*2*np.pi+.12*r.uniform(-1,1) for i in range(N)]; RM=[r.uniform(.40,.52) for _ in range(N)]; FO=[Folc(40+i,r.uniform(0,6)) for i in range(N)]; EG=[Egg(.085,i,corona=0) for i in range(N)]; T0=[r.uniform(0,60) for _ in range(N)]
elif MO=='quiet': N=4; AN=[2.1,.5,4.2,5.4]; RM=[.26,.22,.24,.22]; FO=[Folc(40+i,r.uniform(0,6)) for i in range(N)]; EG=[Egg(.06,i,corona=0) for i in range(N)]
else: N=7; AN=[2.25,.75,3.35,5.6,4.5,1.45,.05]; RM=[1.22,.52,.46,.50,.42,.34,.38]; FO=[Folc(40+i,(2.25+np.pi) if i==0 else r.uniform(0,6)) for i in range(N)]; EG=[Egg(.15 if i==0 else .085,i,corona=26 if i==0 else 0) for i in range(N)]
lm=blob(F_('lh',(.24,.66,.86),coat=.4,rough=.3),5,.075,4); LH=[(inst(lm),r.uniform(),r.normal(0,1,3)) for _ in range(42)] if MO=='' else []
dr=ball(see('ffl',(.99,.86,.60),.62,rough=.08,coat=.9),3,(.07,)*3); DR=[(inst(dr),r.normal(0,1,3),r.uniform(.5,1)) for _ in range(46)] if MO=='' else []
def eggin(i,p,R,g,f): q=.46*R*g; return A_([p[0]+q*math.cos(FO[i].ea),-.06-.10*g*0-EG[i].R*.5,p[1]+q*math.sin(FO[i].ea)])
RP=[p.copy() for p,_ in RS]
def frame(f):
    P=[]
    for i in range(N):
        a=AN[i]
        if MO=='many': R=RM[i]*(.45+.55*ss(f,T0[i],T0[i]+80))*(1+.015*math.sin(f*.1+i)); g=ss(f,T0[i],T0[i]+60); p=onp(a,.965-R/2.9); FO[i].set(p,R,g); EG[i].at(eggin(i,p,R,g,f)); P.append((p,R)); continue
        if MO=='quiet': w=.5-.5*math.cos(2*np.pi*(f/160.+i*.25)); R=.13+(RM[i]-.13)*w*.75; p=onp(a,.93-R/2.9); FO[i].set(p,R,0); EG[i].at(eggin(i,p,R,0,f)); P.append((p,R)); continue
        if i==0:
            R=.16+.36*ss(f,22,80)+.70*ss(f,70,134); g=ss(f,48,92); cl=ss(f,142,160); lu=ss(f,158,186); sc=ss(f,212,239); R=R*(1-.42*cl)+.30*lu*(1-sc)-.52*sc*.6; k=.965-R/2.95*(1-.30*ss(f,100,134)*(1-cl)); p=onp(a,k); FO[i].set(p,R,g*(1-.0*cl),lu,sc,cl); q0=eggin(0,p,R,g,f); u=ss(f,140,172); dv=A_([math.cos(2.35),0,math.sin(2.35)]); EG[0].at(q0*(1-ss(f,140,150))+ (onpe:=A_([*onp(a,1.0)[:1],-.3,onp(a,1.0)[1]]))*ss(f,140,150)+dv*2.4*u**1.3+A_([0,-.3,0])*u,(0,u*2.,0)); hide(EG[0].e,f>176); P.append((p,R)); BL=ss(f,96,134)*(1-cl)
        else: up=ss(f,24+3*i,80); dn=ss(f,84+3*i,128); R=.13+(RM[i]-.13)*up*(1-.86*dn); g=ss(f,52,86); p=onp(a,.93-R/2.9); FO[i].set(p,R,g); setc(FO[i].o,(FO[i].c0*(1-g)+FO[i].c1*g)*(1-.35*dn)+.35*dn*A_([.62,.44,.44])); EG[i].at(eggin(i,p,R,g,f)); EG[i].e.scale=(max(1e-3,(1-.95*dn)),)*3; P.append((p,R))
    if MO=='':
        a0=AN[0]; dA=(A-a0+np.pi)%(2*np.pi)-np.pi; b=1+.16*BL*np.exp(-(dA/.30)**2)*U**6; setv(OV,np.column_stack([XZ[:,0]*b,0*U,XZ[:,1]*b])); setv(BK,np.column_stack([XZ[:,0]*1.004*b,.1+1.5*np.sqrt(np.clip(1-U**2,0,1)),XZ[:,1]*1.004*b]))
        for o,u,v in LH: k=(f-104-26*u)/34.; s_=A_([.35*v[0],-.12,OC[1]-.3+.4*v[2]]); q,R=P[0]; e_=A_([q[0]+R*.98*math.cos(u*40),-.16,q[1]+R*.98*math.sin(u*40)]); w=sm(np.clip(k,0,1)); put(o,s_*(1-w)+e_*w+A_([0,-.25*math.sin(np.pi*w),0]),v*3,s=float(ss(k,0,.12)*(1-ss(f,150,162)))+1e-3,hide=k<0 or f>162)
        for o,v,s_ in DR: k=(f-142)/30.; q,R=P[0]; d=A_([math.cos(2.3+.30*v[0]),-.12+.1*v[1],math.sin(2.3+.30*v[0])]); st=A_([onp(a0,1.02)[0],-.1,onp(a0,1.02)[1]]); put(o,st+d*(2.6*s_*np.clip(k,0,1)**.7),s=float((1-ss(k,.6,1)))*s_+1e-3,hide=k<0 or k>1)
    for q,e in RS: hide(e,any(np.hypot(q[0]-p[0],q[2]-p[1])<R+.09 for p,R in P))
