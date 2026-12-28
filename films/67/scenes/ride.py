# where nerve meets muscle: rabies touches the ending (24-58), is taken in (58-92), and a dynein motor walks it up the rails; the camera follows (110-239). Antibodies stay outside.
exec(open(HERE+'/lib.py').read()); r=R3(12); OP=1.08; na=64; a=np.linspace(-np.pi/2+OP,1.5*np.pi-OP,na)
zt=np.r_[np.linspace(-1.30,-.95,14),np.linspace(-.9,2.2,50),np.linspace(2.3,21,150)]
def RP(z): z=np.asarray(z,float); b=1.72*np.sqrt(np.clip(1-((z+.02).clip(None,0)/1.30)**2,0,1)); n=.92+(b-.92)*(1-sm((z-.15)/1.7)); return n
def shl(zz,ri,ro,m):
    n=len(zz); A,I=np.meshgrid(a,np.arange(2*n),indexing='ij'); R=np.r_[ri,ro[::-1]]; Z=np.r_[zz,zz[::-1]]; V=np.stack([R[I]*np.cos(A),R[I]*np.sin(A),Z[I]],-1).reshape(-1,3); F=grid(na,2*n); L=2*n; caps=[[j*L+i,j*L+i+1,j*L+2*n-2-i,j*L+2*n-1-i][::fl] for j,fl in ((0,1),(na-1,-1)) for i in range(n-1)]; return obj(V,np.vstack([F,A_(caps)]),m)
Rz=RP(zt); shl(zt,np.maximum(Rz-.085,1e-3),Rz,F_('axm',(.52,.62,.86),rough=.35,bump=.2,nscale=8,mottled=.12,coat=.4)); fil=np.stack([np.r_[0*a],np.r_[0*a]],-1)
mys=[F_('m0',(.93,.83,.60),rough=.35,bump=.12,nscale=10,coat=.4),F_('m1',(.80,.60,.36),rough=.35,bump=.12,nscale=10,coat=.4)]
for z0,z1 in ((2.6,8.3),(8.55,14.3),(14.55,20.8)):
    zz=np.linspace(z0,z1,60); e=np.clip(np.minimum(zz-z0,z1-zz)/.45,0,1); q=np.sin(e*np.pi/2)**.55
    for k in range(5): shl(zz,.93+.105*k*q,.93+.105*(k+.93)*q+.004,mys[k%2])
# rails
def rail(x,y,z0,z1):
    t=np.linspace(z0,z1,int((z1-z0)*36)); b=np.linspace(0,2*np.pi,79); T,B=np.meshgrid(t,b,indexing='ij'); R=.098*(1+.10*np.cos(13*B)+.07*np.sin(T*34+B*3)); return obj(np.stack([x+R*np.cos(B),y+R*np.sin(B),T],-1).reshape(-1,3),grid(len(t),79),F_('rail',(.40,.66,.52),rough=.4,bump=.1,coat=.35))
RL=[(-.50,.05),(.02,.42),(.50,.05)]; [rail(x,y,-.55-.2*abs(x),20.8) for x,y in RL]
ves=ball(F_('acv',(.90,.80,.62),coat=.5),2,b=.05); VS=[(inst(ves),p) for p in (A_([r.uniform(-1.25,1.25),r.uniform(-.15,.75),r.uniform(-.98,.05)]) for _ in range(120)) if p[0]**2+p[1]**2<(RP(p[2])-.22)**2]
for o,p in VS: put(o,p,s=r.uniform(.085,.11))
mit=F_('mito',(.78,.40,.30),bump=.4,nscale=9,coat=.3)
for x,z,q in ((-.95,.45,.4),(.92,.62,-.5),(-.02,3.6,0),(-.05,7.2,.1),(.05,11.,-.1),(0,15.,0)): inst(ball(mit,3,(.17,.17,.44),b=.07),(x,.30 if abs(x)<.2 else .1,z),(0,q,0))
# muscle: folded surface, receptors on the crests
xx=np.linspace(-5,5,900); zz=np.linspace(0,1,90); fo=lambda x:-1.74-.05*x**2*.6-.62*(.5+.5*np.cos(x*7.4))**.45*np.exp(-(x/2.3)**6)+.03; X,Zq=np.meshgrid(xx,zz,indexing='ij'); T_=fo(X); Z=-8+(T_+8)*Zq; d=T_-Z; st=.5+.5*np.sin(X*13); c=mix((.50,.08,.07),(.70,.18,.14),st.ravel()*.8); c=paint(c,(np.abs(((Z.ravel()+.2*np.sin(X.ravel()*.6))/.62)%1-.5)>.44)*(Z.ravel()<-3.0),(.25,.03,.03)); c=paint(c,(Z.ravel()>-3.0)*1.,(.68,.24,.20)); c=paint(c,(d.ravel()<.07)*1.,(.90,.52,.40)); cmesh('mus',np.stack([X,-.45+0*X-.05*np.sin(Z*10)*(Z<-3),Z],-1).reshape(-1,3),grid(900,90),c,vmat('mum',rough=.45,bump=.2,ns=9,coat=.3)); Yb,Xb=np.meshgrid(np.linspace(-.45,4,30),xx,indexing='ij'); obj(np.stack([Xb,Yb,fo(Xb)],-1).reshape(-1,3),grid(30,900),F_('msf',(.80,.38,.30),bump=.2,coat=.4))
rc=ball(F_('achr',(.88,.72,.28),coat=.5),2,(1,1,1.5)); cr=[k*2*np.pi/7.4+np.pi/7.4 for k in range(-3,3)]
for c0 in cr:
    for dx in (-.14,0,.14):
        for y in (-.40,.0,.45): inst(rc,(c0+dx,y,fo(c0+dx)+.05),s=.052)
nr=tubed([[0,0,0],[0,0,-.16]],.022,F_('p75',(.30,.62,.78),coat=.4),6); nh=ball(F_('p75'),2,(.05,.05,.04)); 
for x in np.linspace(-1.25,1.25,9): z=-1.30*math.sqrt(1-(x/1.72)**2)-.0; inst(nr,(x,-.36,z)); inst(nh,(x,-.36,z-.18))
collagen(22,(-6,6),(1.8,3.2),(-1,20),4)
# riders
BM=bullet_me(.125,.42,n=70); sac=see('endo',(.62,.80,.95),.15,rough=.12,coat=1.); sb=ball(sac,4,b=.03); DYN=F_('dyn',(.86,.40,.62),coat=.35); leg=tubed([[0,0,0],[0,0,1]],.026,DYN,6); foot_=ball(DYN,2,(.055,.045,.075)); bod=blob(DYN,6,.10,4,.6); RD=[]
for k,(x0,rail_,z1,dl) in enumerate(((.42,2,0.,0),(-.42,0,-.9,10),(.95,2,-2.0,20),(-.98,0,-2.9,30),(.10,2,-1.7,40))):
    RD.append(dict(v=inst(BM),s=inst(sb),b=inst(bod),L=[inst(leg),inst(leg)],F=[inst(foot_),inst(foot_)],x=x0,r=rail_,lag=z1,t=dl,st=A_([x0*1.6+.4*r.normal(),-.75,-3.2-.5*r.uniform()]),rt=r.uniform(-.6,.6)))
def seg(o,p,q): p,q=A_(p),A_(q); d=q-p; n=np.linalg.norm(d)+1e-9; Z=d/n; X=np.cross(Z,[0,1.,0]); X/=np.linalg.norm(X)+1e-9; Y=np.cross(Z,X); o.matrix_world=Matrix([[X[i],Y[i],Z[i]*n,p[i]] for i in range(3)]+[[0,0,0,1]])
yb=F_('igy',(.95,.76,.28),coat=.4); AB=[]
for k in range(34):
    e=empty(); [inst(tubed(q,.032,yb,6),par=e) for q in ([[0,0,-.17],[0,0,0]],[[0,0,0],[.12,0,.13]],[[0,0,0],[-.12,0,.13]])]; s=1 if k%2 else -1; AB.append((e,A_([s*r.uniform(1.75,3.0),r.uniform(-.8,.3),r.uniform(2.5,16)]),r.uniform(0,6),s))
view=std((2.0,-12.4,0),(0,0,0),fs=5.,lens=44)
def frame(f):
    zl=0.
    for k,R in enumerate(RD):
        t=f-R['t']; x,y=RL[R['r']]; a1,b1,c1=ss(t,-4,42),ss(t,56,90),ss(t,88,112); zb=-1.30*math.sqrt(1-(R['x']/1.72)**2); dock=A_([R['x'],-.42,zb-.33]); ins=A_([R['x']*.75,-.46,zb+.50]); w=max(0,t-106); run=w*.098; on=A_([x-np.sign(x)*.52,y-.42,-.15+run]); p=(R['st']*(1-a1)+dock*a1)*(1-b1)+ins*b1; p=p*(1-c1)+on*c1; p=p+A_([.03*math.sin(f*.13+k),0,.03*math.cos(f*.11+k)])*(1-c1)+A_([.02*math.sin(f*.4+k),0,.015*math.sin(f*.8+k)])*c1
        put(R['v'],p,(0,-1.57*(.35+.65*a1)+R['rt']*(1-a1)+.12*math.sin(f*.2+k)*c1,0),.96); q=ss(t,54,82); put(R['s'],p,s=(.36*max(q,1e-3),.34*max(q,1e-3),.40*max(q,1e-3)),hide=q<=.02)
        h=c1<.6; put(R['b'],p+A_([-(p[0]-x)*.70,.14,.05]),hide=h); 
        for j in (0,1):
            stp=.98; u=(run/stp*1.0*2.0+j*.5)%1; base=math.floor(run/stp*2.0+j*.5); g=base*stp/2+sm(np.clip((u-.35)/.65,0,1))*stp/2; zf=on[2]-.18+(g-run)+.12+j*.0-.25*0; zf=np.clip(zf,on[2]-.34,on[2]+.34); lift=.07*math.sin(math.pi*np.clip((u-.35)/.65,0,1)); ft=A_([x-np.sign(x)*(.07+lift),y-.085+(.03 if j else -.04),zf]); put(R['F'][j],ft,hide=h); seg(R['L'][j],p+A_([-(p[0]-x)*.70,.10,.05+(.05 if j else -.05)]),ft); R['L'][j].hide_render=h
        if k==0: zl=on[2]*c1 if c1>0 else 0
    for e,p,b,s in AB: put(e,p+A_([-s*.18*abs(math.sin(f*.05+b)),0,.25*math.sin(f*.03+b)]),(0,b+.4*math.sin(f*.04+b),0))
    zt_=-.95+zl*1.0*ss(f,104,150)+ (0 if f<104 else 0); m=ss(f,104,150); view((2.0-.7*m,-12.4+1.6*m,zt_+1.2-.4*m),(0,0,zt_-.35*m))
