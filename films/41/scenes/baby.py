# a newborn from the side of the chest, opened: windpipe with rings, behind it (right) the oesophagus ends in a blind bag; its lower part comes out of the windpipe. Saliva spills over, acid climbs. 0-90. A soft tube curls in the bag. 95-140. Repair. 150-225
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-13.4,1.5),(0,0,-.40),fs=2.8); backwall(); NU,NP=70,220; u=np.linspace(-1.6,1.6,NU)
class Trough:
    def __init__(s,m1,m2,rings=False): s.a=obj(np.zeros((NU*NP,3)),grid(NU,NP),m1); s.b=obj(np.zeros((NU*NP,3)),grid(NU,NP)[:,::-1],m2); s.e=[tube(np.c_[np.zeros(NP//2),np.zeros(NP//2),np.linspace(0,1,NP//2)],.1,m2,8) for _ in (0,1)]
    def go(s,P,R,w=.13,y0=0.):   # P: centre line (x,z) from top to bottom, R: radius
        T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.c_[-T[:,1],T[:,0]]; R=np.broadcast_to(R,len(P)); f=lambda R_:np.stack([P[None,:,0]+N[None,:,0]*np.sin(u)[:,None]*R_,y0+np.cos(u)[:,None]*R_,P[None,:,1]+N[None,:,1]*np.sin(u)[:,None]*R_],-1).reshape(-1,3); setv(s.a,f(R)); setv(s.b,f(R+w))
        for sg,o in zip((-1,1),s.e): Q=P+N*sg*(R+w/2)[:,None]; rebuild(o,np.c_[Q[::2,0],0*Q[::2,0]+y0-.02,Q[::2,1]],w/2*1.12,8)
ti,to=F_('tri',(.90,.58,.54),bump=.25,coat=.5),F_('tro',(.84,.60,.54),bump=.3,coat=.3); ei,eo=F_('esi',PINK,bump=.3,coat=.5),F_('eso2',(.66,.24,.21),bump=.4,coat=.3); WP=Trough(ti,to); UPP=Trough(ei,eo); LO=Trough(ei,eo); BR=[Trough(ti,to) for _ in (0,1)]; car=F_('car',(.88,.90,.90),bump=.15,coat=.4)
XT=-1.35; p=np.linspace(0,1,NP); TP=np.c_[XT+0*p,7.2-9.2*p]; WP.go(TP,.62)
for sg,B in zip((-1,1),BR): B.go(np.c_[XT+sg*(.30+1.75*p**1.2),-1.75-4.6*p],.44-.10*p,w=.11,y0=.1)
RG=[]
for i in range(14):
    z=6.6-.62*i
    for sg in (-1,1): RG.append(inst(tubedr(np.c_[XT+sg*(.62+.10)+0*np.linspace(0,1,8),-.10+0*np.linspace(0,1,8),z+np.linspace(-.16,.16,8)],.115,car,10)))
lgm=F_('lng',(.88,.56,.53),bump=.5,nscale=7,coat=.3,mottled=.25); v,fF=ico(5); [obj(v*A_([1.6,1.2,2.3])*(1+.06*nz(v,3,4+i))[:,None]+A_([x,2.0,-5.2]),fF,lgm) for i,x in enumerate((-3.4,.6))]
sv=ball(see('sal',(.86,.94,1.),.55,rough=.05,coat=1.),2); SA=[(inst(sv),r.uniform(),r.uniform(-1,1),r.uniform(-.4,.3),r.uniform(.06,.12)) for _ in range(170)]; ac=ball(F_('acd',(.86,.92,.22),rough=.12,coat=.9,mottled=.03),2); AC=[(inst(ac),r.uniform(),r.uniform(-1,1),r.uniform(.05,.09)) for _ in range(70)]; mk=ball(F_('mlk',(.98,.95,.88),rough=.25,coat=.7,mottled=.03),2); MK=[(inst(mk),r.uniform(),r.uniform(-1,1),r.uniform(.07,.12)) for _ in range(90)]; tb=tube(np.c_[np.zeros(120),np.zeros(120),np.linspace(0,1,120)],.075,F_('cat',(.98,.80,.36),rough=.2,coat=.9),12); ox=beads(A_([[-.055,0,0],[.055,0,0]]),.075,F_('o2',(.70,.86,1.),coat=.6),l=2); OX=[(inst(ox),r.uniform(),r.uniform(-1,1),i%2,r.uniform(0,6)) for i in range(40)]
XE=1.45; ZB=1.55; sp_=np.linspace(0,1,140); CC=[(XE-.1,7.6),(XE-.05,4.5),(XE-.35,2.2),(XE+.05,1.72),(XE+.42,2.3),(XE+.20,3.3),(XE-.35,3.2),(XE-.42,2.4),(XE+.02,2.05)]
from scipy.interpolate import CubicSpline
cs=CubicSpline(np.linspace(0,1,len(CC)),A_(CC))
def low(j):   # lower oesophagus: from the windpipe (j 0) to the upper part (j 1), then down to the stomach
    a=A_([XT+.62,-.95])*(1-j)+A_([XE,ZB+.10])*j; b=A_([.35,-1.0])*(1-j)+A_([XE,.4])*j; c=A_([1.25,-2.3])*(1-j)+A_([XE,-1.8])*j; d=A_([XE-.05,-7.8]); return ((1-p)**3)[:,None]*a+(3*(1-p)**2*p)[:,None]*b+(3*(1-p)*p*p)[:,None]*c+(p**3)[:,None]*d
def frame(f):
    j=ss(f,164,190); cut=ss(f,152,164); jn=ss(f,186,200); fill_=ss(f,2,46)*(1-ss(f,142,156)); R=.62+.16*np.exp(-((7.2-5.6*p-2.6)/1.5)**2)*(1-.6*jn)-.10*jn*sm((p-.75)/.25); Pz=7.2-(7.2-ZB)*p; Ru=R*np.sqrt(np.clip(1-np.clip((p-.90)/.10,0,1)**2*(1-jn),0,1)); UPP.go(np.c_[XE+0*p,Pz],np.maximum(Ru,.02))
    L=low(j); Rl=(.34+.16*sm(p/.5))*1.+.17*jn*np.exp(-(p/.2)**2); pinch=(1-j)*0+cut*(1-jn); Rl=Rl*(1-.75*pinch*np.exp(-(p/.10)**2)); L=L+A_([.55*cut*(1-j),-.25*cut*(1-j)])*np.exp(-(p/.35)**2)[:,None]; LO.go(L,Rl,w=.12,y0=.02+.0*j)
    lev=ZB+.2+5.0*fill_
    for o,u_,x,y,s in SA:   # fills the bag, then runs over into the windpipe
        a0=4+34*u_; k=max(0,(f-a0)/16.); zt=ZB+.15+5.2*u_
        if u_<.72 or f<48: zz=max(zt,8.-9*k*k); put(o,(XE+x*.5*min(1,(zz-ZB)*1.4),y,zz+.03*math.sin(f*.12+u_*50)),s=s*(1-ss(f,140,154)),hide=k<=0 or f>154)
        else: q=((f-48)/44.+u_*3.7)%1; on=f<150; X=bez2((XE,6.9),(.1,7.9),(XT,6.2),min(1,q*2.6)) if q<.385 else (XT+x*.3,6.2-9.6*(q-.385)/.615*1.0); zz=X[1]; put(o,(X[0]+(max(0,-1.75-zz))*.36*(1 if x>0 else -1),y,zz),s=s*.8*min(1,8*(1-q)),hide=not on)
    for o,u_,x,s in AC: q=(f/52.+u_)%1; on=f<150; i=int((1-q/.7)*(NP-1)) if q<.7 else 0; P=L[i] if q<.7 else A_([XT+.35*x,-.95-1.0*(q-.7)/.3*1.2]); put(o,(P[0]+x*.18,-.15,P[1]+.1*x),s=s*min(1,6*q,8*(1-q))+1e-3,hide=not on)
    g=ss(f,94,136)*(1-ss(f,142,152)); hide(tb,g<.01); q=np.linspace(0,max(g,.02),120); Q=cs(q); rebuild(tb,np.c_[Q[:,0],-.35-.12*np.sin(q*9),Q[:,1]],.075,12)
    for o,u_,x,s in MK: k=(f-198-22*u_)/26.; zz=7.6-15.2*(.6*k+.4*k*k); put(o,(XE+x*.28,-.2,zz),s=s,hide=k<0 or zz<-7.6)
    for o,u_,x,b,ph in OX: q=.5-.5*math.cos(2*np.pi*(f/40.)); zz=7.4-10.6*((u_+.35*q)%1); xx=XT+x*.35+(1 if b else -1)*max(0,-1.75-zz)*.40; put(o,(xx,-.05,zz),(0,ph+f*.05,0),s=min(1,(7.4-zz)*2,(zz+3.2)*2)+1e-3)
def bez2(a,b,c,k): return (1-k)**2*A_(a)+2*k*(1-k)*A_(b)+k*k*A_(c)
