# the wall of the kidney filter: blood above, windows, mesh, cells with feet below, urine at the bottom. 0-45 water passes, albumin stays. 45-150 the feet melt together, albumin leaks. 160-240 the feet grow back
exec(open(HERE+'/lib2.py').read()); r=R3(8); view=std((.3,-11.2,1.6),(0,0,-.10),fs=2.8); X=np.linspace(-7.5,7.5,300); wv=lambda x:.10*np.sin(x*.9)
def slab(z0,h,m,y0=-1.2,y1=4.6,x0=-7.5,x1=7.5): x=np.linspace(x0,x1,160); y=np.linspace(y0,y1,14); A,B=np.meshgrid(x,y,indexing='ij'); obj(np.stack([A,B,z0+h/2+wv(A)],-1).reshape(-1,3),grid(160,14),m); obj(np.stack([A,B,z0-h/2+wv(A)],-1).reshape(-1,3),grid(160,14)[:,::-1],m); q=np.linspace(-h/2,h/2,8); A,B=np.meshgrid(x,q,indexing='ij'); obj(np.stack([A,0*A+y0-.02,z0+B+wv(A)],-1).reshape(-1,3),grid(160,8),m)
em=F_('fen',(.88,.46,.38),bump=.3,coat=.3); WX=np.arange(-6.6,6.7,.95)
for i,x in enumerate(WX): t=np.linspace(-1,1,30); [inst(tubedr(np.c_[x+.33*t,0*t+y,1.05+wv(x)+0*t],.15*np.sqrt(np.clip(1-np.abs(t)**6,0,1))+.02,em,12)) for y in (-1.15,-.3,.6,1.5,2.4)]
slab(.60,.34,F_('gbm',(.90,.80,.52),bump=.6,nscale=9,coat=.15,mottled=.3)); gm=F_('gbmf',(.76,.62,.34),bump=.2)
for i in range(46): x=r.uniform(-7,6.5); t=np.linspace(0,1,18); tube(np.c_[x+1.3*t,0*t-1.24,.60+wv(x+1.3*t)+.13*np.sin(t*r.uniform(4,12)+i)],.018,gm,6)
FX=np.arange(-5.94,6.0,.66); fm=F_('pod',(.60,.80,.74),bump=.3,nscale=5,coat=.35); fm2=F_('pod2',(.74,.86,.66),bump=.3,nscale=5,coat=.35); v5,f5=ico(5); FT=[]
for i,x in enumerate(FX): FT.append((obj(v5*1.,f5,fm if i%2 else fm2),x,i))
for k,(x,R) in enumerate(((-3.5,1.1),(.0,1.2),(3.5,1.1))):
    c=Cell(R,30+k,mem=fm if k else fm2,cyt=F_('podc',(.74,.84,.78),rough=.55,bump=.3),nuc=((0,.02,.36,.34,0),),gran=((MI(),12,.05,.08),),l=5); c.at((x,-.3,-2.75))
    for j in range(5): a=x-1.45+.72*j; t=np.linspace(0,1,24); P=bez((x+(-.7+.35*j)*R,-.35,-2.0),(a,-.6,-1.3),(a,-.7,-.12),0)*0+np.array([bez((x+(-.7+.35*j)*R,-.35,-1.95),(a,-.6,-1.4),(a,-.7,-.10),q) for q in t]); inst(tubedr(P,.20-.08*t,fm if k else fm2,12))
zi=F_('zip',(.96,.88,.70),coat=.4); ZP=[(inst(tubedr(np.c_[np.linspace(-.12,.12,8),0*np.linspace(0,1,8),0*np.linspace(0,1,8)],.022,zi,6),((FX[i]+FX[i+1])/2,-1.02+.0*j,.16+.09*j)),i) for i in range(len(FX)-1) for j in range(3)]
alm=albumin(.36); wt=water(.050); ig=igg(.22); PA=spread(34,((-3.9,3.9),(-1.25,-.5),(1.75,5.0)),.62,7); AL=[(inst(alm),p,r.uniform(0,6,3),r.uniform(),i) for i,p in enumerate(PA)]; IG=[(inst(ig),p,r.uniform(0,6,3)) for p in spread(8,((-3.9,3.9),(-1.25,-.7),(2.2,5.)),1.2,8)]; RB=LoopRed(5,(-6,6),(-.1,1.2),(2.9,4.9),.62,120,4); wx=[(a+b)/2 for a,b in zip(WX[:-1],WX[1:]) if abs(a+b)/2<3.8]; sx=[(a+b)/2 for a,b in zip(FX[:-1],FX[1:])]
W=[(inst(wt),int(r.integers(len(wx))),r.uniform(),r.uniform(-1,1),r.uniform(0,6,3)) for _ in range(130)]
def frame(f):
    w=2*np.pi*f/120; RB.go(f); e=ss(f,46,96)*(1-ss(f,162,226))
    for o,x,i in FT:
        t=v5; lo=1-e; W_=.255*(1+.42*e); H=.30*(1-.45*e); V=np.c_[np.sign(t[:,0])*np.abs(t[:,0])**(1-.45*e)*W_,t[:,1]*1.9+.8,np.sign(t[:,2])*np.abs(t[:,2])**(1-.3*e)*H]; V[:,2]+=.09+wv(x)+.10*e; V[:,0]+=x; setv(o,V)
    for o,i in ZP: o.scale=(1,1,1); hide(o,e>.12); o.location=(o.location[0],o.location[1],o.location[2])
    for o,p,rt,u,i in AL:
        x=(p[0]+3.9+7.8*f/120.)%7.8-3.9; q=A_([x,p[1],p[2]+.12*math.sin(w+rt[0])]); s=min(1,6*(3.9-abs(x))+.01); 
        if i%2:   # leaks, one after another, comes again at the top when gone
            t=(f-(64+70*u))/44.
            if 0<t<1.15: j=int(np.argmin([abs(a-((p[0]+3.9+7.8*(f-44*t)/120.)%7.8-3.9)) for a in wx])); g=wx[j]; x0=(p[0]+3.9+7.8*(f-44*t)/120.)%7.8-3.9; a0=A_([x0,p[1],p[2]]); k1=sm(min(1,t/.35)); k2=sm(min(1,max(0,(t-.32)/.4))); k3=max(0,(t-.70)/.45); q=a0*(1-k1)+A_([g,-1.45,1.35])*k1; q=q*(1-k2)+A_([g+.1,-1.45,-.75])*k2; q=q+A_([.5*k3,0,-3.4*k3]); s=1-ss(t,1.0,1.15)
            elif t>=1.15: s=s*ss(t,1.15,1.6)*(ss(f,176,226))
        put(o,q,rt+A_([0,w,0]),s=s+1e-3)
    for o,p,rt in IG: x=(p[0]+3.9+7.8*f/120.)%7.8-3.9; put(o,(x,p[1],p[2]),rt+A_([0,w,0]),s=min(1,6*(3.9-abs(x))+.01))
    for o,j,u,dx,rt in W:
        k=(f/60.+u)%1; g=wx[j]; s_=min(sx,key=lambda a:abs(a-g)); P=[A_([g-1.2+.5*dx,-1.2,3.2+dx]),A_([g+.06*dx,-1.42,1.35]),A_([s_,-1.42,.35]),A_([s_+.05*dx,-1.35,-.5]),A_([s_+.7*dx,-1.2,-4.8])]; kk=k*4; m=min(int(kk),3); t=kk-m; put(o,P[m]*(1-t)+P[m+1]*t,rt+A_([0,w,w]),s=min(1,10*k,10*(1-k))+1e-3)
