# a cercaria on the skin: it holds on (0-34), melts its way in (34-110), the tail falls off (62-90), the young worm crosses the skin (110-176) and slips into a small vein (180-219)
exec(open(HERE+'/lib.py').read()); r=R3(7); TOP=2.15; VZ=-3.05
def top(x,y): return TOP+.07*np.sin(np.ravel(x)*1.5+np.ravel(y))+.05*nz(np.stack([np.ravel(x),np.ravel(y)],-1),1.6,2)
KP=sp([(-.35,2.75),(-.22,2.1),(-.05,1.35),(.18,.6),(.10,-.4),(-.12,-1.4),(-.25,-2.35),(.1,-2.95),(.9,-3.05),(4.5,-3.05)],400); LEN=np.r_[0,np.cumsum(np.linalg.norm(np.diff(KP,axis=0),axis=1))]
xs=np.linspace(-4.4,4.4,430); zs=np.linspace(0,1,360); X,Zq=np.meshgrid(xs,zs,indexing='ij'); T_=top(X,0*X).reshape(X.shape); Z=-7.4+(T_+7.4)*Zq; D=(T_-Z).ravel(); P2=np.column_stack([X.ravel(),Z.ravel()]); jn=1.55+.24*np.sin(X.ravel()*2.4+.5)+.05*nz(P2,3,3); hole=np.abs(Z.ravel()-VZ)<.62
def col():
    c=np.tile(A_([.72,.40,.33]),(len(P2),1))*(1+.09*nz(P2,2.2,5)+.05*np.sin(P2[:,0]*7+5*np.sin(P2[:,1]*2)))[:,None]; ep=D<jn; q=np.stack([np.round(P2[:,0]*3.1+.5*(np.round(D*3.4)%2)),np.round(D*3.4)],-1); hx=(np.round(P2[:,0]*3.1+.5*(np.round(D*3.4)%2))-.5*(np.round(D*3.4)%2))/3.1; rr=np.hypot(P2[:,0]-hx,(D-np.round(D*3.4)/3.4)*1.05); c=paint(c,ep,(.43,.215,.145)); c=paint(c,ep*(rr>.128),(.30,.14,.095)); c=paint(c,ep*(rr<.062)*(D>.40),(.20,.075,.085)); c=paint(c,ep*(jn-D<.20)*(rr<.10),(.115,.045,.035)); c=paint(c,(np.abs(D-jn)<.035)*1.,(.84,.60,.50)); hn=D<.30; c=paint(c,hn,(.50,.315,.225)); return c*(1-.30*hn*(np.sin(D*70+2*np.sin(P2[:,0]*3))>.35))[:,None]
C0=col(); Yr=-1.0-.03*nz(P2,3,6); G=grid(430,360); SM_=vmat('cswk',rough=.5,bump=.22,ns=11,coat=.2,mott=.07); FC=cmesh('cs',np.column_stack([P2[:,0],Yr,P2[:,1]]),G[~hole[G].any(1)],C0,SM_)
xt=np.linspace(-6,6,130); yt=np.linspace(-1.0,7,70); Xt,Yt=np.meshgrid(xt,yt,indexing='ij'); gl_=.05*np.sin(Xt*4.2+1.3*np.sin(Yt*.8)); Zt=top(Xt,Yt).reshape(Xt.shape)+gl_*np.clip((Yt+1)/.6,0,1); q=np.column_stack([Xt.ravel(),Yt.ravel()]); cmesh('tp',np.column_stack([q,Zt.ravel()]),grid(130,70)[:,::-1],np.tile(A_([.26,.115,.065]),(len(q),1))*(1+.12*nz(q,3,4)+2.0*gl_.ravel())[:,None],SM_)
TB=Tube((-7,7),z=VZ,y=-1.0,wall=.09,n=20,Rc=.20,sp=1.2,q=.82)
# collagen threads across the deeper skin
cl=F_('col_',(.90,.68,.58),rough=.5,bump=.15); 
for k in range(46):
    z0=r.uniform(-6.9,.1); 
    if abs(z0-VZ)<1.0: continue
    x=np.linspace(-4.6,4.6,40); tube(np.column_stack([x,-1.04+0*x-.03*r.uniform(),z0+.16*np.sin(x*r.uniform(.8,1.6)+r.uniform(0,6))]),r.uniform(.018,.045),cl,6)
obj([[-2.2,-.45,2.05],[2.2,-.45,2.05],[2.2,-.45,VZ+.75],[-2.2,-.45,VZ+.75]],[[0,1,2,3]],F_('bkw',(.34,.09,.07),bump=.3)); bm=vmat('swm',rough=.33,bump=.22,ns=9,coat=.45,mott=.10); N_=60; th=np.linspace(0,2*np.pi,25); BO=[None]; TL=inst(cercaria_me(0,1.)); bpy.data.objects.remove(TL)
def along(d): i=np.interp(d,LEN,np.arange(400)); return np.column_stack([np.interp(i,np.arange(400),KP[:,j]) for j in (0,1)])
tm=F_('ctl',(.80,.72,.58),rough=.35,bump=.2,coat=.4); TO=[]
en=ball(glow('enz',(.55,.95,.45),.9),2); EZ=[(inst(en),r.uniform(),r.normal(0,1,3),r.uniform(.022,.045)) for _ in range(70)]
view=std((2.2,-14.4,3.2),(0,0,-.75),fs=4.5,lens=44)
def head(f): return .02*0+.60+.05*math.sin(f*.35)*(f<40)+1.05*ss(f,34,84)+1.35*ss(f,78,128)+2.35*ss(f,120,180)+1.9*ss(f,176,219)
def frame(f):
    hd_=head(f); ln=1.05+.55*ss(f,96,140)+.10*math.sin(f*.33); ra=.215-.055*ss(f,90,140); sg=hd_-ln
    d=np.linspace(hd_,sg,N_); Q=along(np.maximum(d,-9)); ov=np.minimum(d,0); Q[:,1]-=ov*.95; Q[:,0]+=ov*.28; t=np.linspace(0,1,N_); pul=1+.10*np.sin(t*11-f*.5); R=ra*np.sqrt(np.clip(1-(2*t-1)**4,.003,1))*(.82+.35*t)*pul; Y=-1.28+.0*t-.02; inv=ss(f,186,214); Y=Y+.22*inv
    T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; Nn=np.column_stack([-T[:,1],T[:,0]]); V=np.stack([Q[:,0:1]+Nn[:,0:1]*R[:,None]*np.cos(th),Y[:,None]+R[:,None]*np.sin(th),Q[:,1:2]+Nn[:,1:2]*R[:,None]*np.cos(th)],-1).reshape(-1,3); tt=np.repeat(t,25); c=np.tile(A_([.86,.70,.52]),(len(V),1))*(1+.10*np.sin(tt*46))[:,None]; c=paint(c,np.exp(-((tt-.07)/.05)**2),(.62,.36,.26)); c=paint(c,np.exp(-((tt-.55)/.10)**2)*.6,(.66,.42,.30))
    if BO[0] is None: BO[0]=cmesh('body',V,grid(N_,25),c,bm)
    else: setv(BO[0],V); setc(BO[0],c)
    # the way in: skin parts around the body and closes behind it
    w=np.zeros(len(P2)); pth=along(np.linspace(max(0,sg-.5),max(.05,hd_),50)); m=(P2[:,1]>pth[:,1].min()-.8)&(P2[:,1]<pth[:,1].max()+.8)&(np.abs(P2[:,0])<2)&(D>-.1); q=P2[m]; dd=np.linalg.norm(q[:,None]-pth[None],axis=2); j=dd.argmin(1); dm=dd[np.arange(len(q)),j]; push=.26*ss(f,30,52)*np.exp(-(dm/.34)**2); v=(q-pth[j])/(dm[:,None]+1e-6); PX=P2.copy(); PX[m]+=v*push[:,None]*(P2[m][:,1]<TOP+.2)[:,None]
    y=Yr.copy(); y[m]+=.30*ss(f,30,52)*np.exp(-(dm/.22)**2); setv(FC,np.column_stack([PX[:,0],y,PX[:,1]])); c=C0.copy(); k=np.zeros(len(P2)); k[m]=np.exp(-(dm/.42)**2); rd=ss(f,40,110); c=paint(c,k*.45*rd,(.72,.16,.11)); setc(FC,c); FC.data.update()
    # tail: beats, stops, falls
    for o in TO: bpy.data.objects.remove(o)
    TO.clear(); fl=ss(f,64,98); amp=(1-ss(f,50,70)); u=np.linspace(0,1,40); base=A_([Q[-1,0],Y[-1],Q[-1,1]]) if f<66 else A_(frame.b); 
    if f<66: frame.b=[float(i) for i in base]; frame.d=[-.28,.96]
    if f<108:
        dx,dz=(-.28,.96); wv=.17*amp*np.sin(u*5.5-f*.75)*u; P=np.column_stack([base[0]+dx*1.35*u+wv*dz,base[1]+0*u,base[2]+dz*1.35*u-wv*dx]); a=2.0*fl; pv=P[0]; R3_=np.array([[math.cos(a),0,-math.sin(a)],[0,1,0],[math.sin(a),0,math.cos(a)]]); P=(P-pv)@R3_.T+pv+A_([-2.4*fl**1.5,-.5*fl,.55*math.sin(math.pi*min(1,fl*1.1))-.25*fl]); TO.append(inst(tubedr(P,.066*(1-.45*u),tm,12))); e=P[-1]; q=(P[-1]-P[-4]); q/=np.linalg.norm(q); nn=A_([-q[2],0,q[0]])
        for g in (1,-1): TO.append(inst(tubedr(e+u[:14,None]*(1/u[13])*(q*.42+nn*g*.24+nn*.10*math.sin(f*.75)*amp),.034*(1-.75*u[:14]/u[13]),tm,8)))
        if f>96: 
            for o in TO: o.location.x=-1.2*ss(f,96,108)*3
    for o,ph,v,s in EZ:
        b=((f/26.)+ph)%1; on=30<f<176 and hd_<LEN[-1]-5.0; p=along(np.array([hd_+.10+.55*b]))[0]; put(o,(p[0]+.16*v[0]*(.3+b),-1.42-.05*abs(v[1]),p[1]+.12*v[2]*(.3+b)),s=s*math.sin(math.pi*b)+1e-4,hide=not on)
    TB.set(lambda x:.52+0*x,f); view()
