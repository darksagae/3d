# the bile duct, opened, with a stone stuck above its door. 0-115 rods multiply in the standing bile and pass into the blood vessel beside it. 118-240 a camera below; the door is widened, a basket catches the stone and pulls it out, bile runs
exec(open(HERE+'/lib.py').read()); r=R3(12); view=std((.55,-13.6,1.2),(.45,0,-.45),fs=2.8); NU,NZ=220,520; ZP=-2.75; X0=-.45
z=np.linspace(ZP,7.4,NZ); u=np.linspace(-1.6,1.6,NU); U,Z=np.meshgrid(u,z,indexing='ij'); ZS=-1.35; RS=.62; ET=sm((1.6-np.abs(U))/.15); n1=nz(np.stack([U*2,Z],-1).reshape(-1,2),2.5,3).reshape(U.shape)
def RD(z,op,re,zs): base=.98-.62*sm((-1.55-z)/1.0); base=np.where(z>-1.55,.98,base); base=base+(.68-.36)*op*sm((-1.55-z)/1.0); narrow=.98-.22*re*sm((z+1.5)/1.); return np.maximum(np.minimum(base,narrow),(RS+.05)*np.exp(-((z-zs)/.62)**4))
DU=obj(np.zeros((NU*NZ,3)),grid(NU,NZ),vmat('dul',rough=.28,bump=.2,ns=7,coat=.6,mott=.08)); DU.data.color_attributes.new('c','FLOAT_COLOR','POINT'); OU=obj(np.zeros((NU*NZ,3)),grid(NU,NZ)[:,::-1],F_('duo_',(.60,.66,.36),bump=.3)); iz=np.arange(0,NZ,4); CE=[(sg,w,tube(np.zeros((len(iz),3))+np.c_[0*iz,0*iz,iz*.01],.085,m,10)) for sg in (-1,1) for w,m in ((.07,F_('d1',(.84,.68,.34),coat=.3)),(.21,F_('d2',(.80,.52,.38),bump=.3)))]
# the gut below: back wall with ring folds, and the cut upper wall with the door
def gutc(x,zz): return .55+.0*x
NX=300; xg=np.linspace(-6.5,6.5,NX); zg=np.linspace(-9.5,ZP-.02,300); XG,ZG=np.meshgrid(xg,zg,indexing='ij'); fo=.34*np.abs(np.sin((XG*1.0+.25*np.sin(ZG*1.2))*1.9))**.6; yb=1.7+.0*XG-1.65*np.clip((ZG-ZP+.9)/.9,0,1)**2.2-fo*(1-np.clip((ZG-ZP+.9)/.9,0,1)); GW=obj(np.stack([XG,yb,ZG],-1).reshape(-1,3),grid(NX,300),F_('duw',(.86,.52,.42),rough=.4,bump=.4,nscale=10,mottled=.2,coat=.35))
wm=F_('dwm',(.70,.30,.24),bump=.4,nscale=5); wl=F_('dwl',(.90,.60,.50),coat=.3,bump=.3); WL=[]
for sg in (-1,1):
    for w,m,rr in ((-.02,wl,.10),(.16,wm,.12)): WL.append((sg,w,tube(np.column_stack([np.linspace(0,6,50),0*np.linspace(0,6,50)-.02,np.zeros(50)]),rr,m,10)))
lip=F_('lip',(.92,.56,.46),coat=.4,bump=.3); LIP_=[inst(ball(lip,4,(.30,.34,.22)))for _ in range(2)]
# tissue around
bgm=F_('pan',(.80,.56,.38),rough=.65,bump=.7,nscale=3,mottled=.25,coat=.1); XB=np.linspace(-9,9,2); obj(A_([[-9,1.9,10],[9,1.9,10],[9,1.9,ZP],[-9,1.9,ZP]]),A_([[0,1,2],[0,2,3]]),bgm)
q=R3(4); lob=blob(F_('lob',(.86,.62,.42),bump=.4,coat=.2),9,.42,3,.75); [inst(lob,(x,1.7,zz),q.uniform(0,6,3),q.uniform(.9,1.3)) for x in np.arange(-4,5,.85) for zz in np.arange(ZP+.6,6,.85) if abs(x-X0)>1.2]
# blood vessel at the side
VX=2.35; RV=.62; zz_=np.linspace(ZP+.0,7.4,200); uu=np.linspace(-1.6,1.6,80); UV,ZV=np.meshgrid(uu,zz_,indexing='ij'); vx=lambda z:VX+.10*np.sin(z*.9)+.0*z
obj(np.stack([vx(ZV)+RV*np.sin(UV),RV*np.cos(UV),ZV],-1).reshape(-1,3),grid(80,200),F_('vi',(.78,.28,.24),bump=.2,coat=.4)); [tube(np.column_stack([vx(zz_)+sg*(RV+.07),0*zz_-.02,zz_]),.085,F_('vw',(.90,.60,.50),bump=.3),10) for sg in (-1,1)]
rc=rbcd(.30); RB=[(inst(rc),k/9.,q.uniform(-.24,.24),q.uniform(0,6,3)) for k in range(9)]
stone=(lambda v,f:data(v*(.86+.18*np.exp(-((v[:,None]-fib(24)[None])**2).sum(2).min(1)/.05)+.04*nz(v,6,2))[:,None]*RS,f,F_('blk',(.05,.043,.035),rough=.35,bump=.7,nscale=9,coat=.55)))(*ico(5)); ST=inst(stone)
rod=[rodd(.17,.062,F_('rod%d'%i,c),.03) for i,c in enumerate(((.62,.44,.74),(.74,.50,.66)))]; BC=[]
PP=spread(92,((-.72,.72),(-.95,-.15),(-.55,3.9)),.27,5)
for i,p in enumerate(PP): BC.append((inst(rod[i%2]),A_([X0+p[0],p[1],p[2]]),r.uniform(0,6,3),0 if i<7 else 6+92*((i-7)/(len(PP)-7))**.7,p,r.uniform(),i))
gd=ball(BILEm(),2,(1,1,1)); GD=[(inst(gd),r.uniform(-.7,.7),r.uniform(-.8,-.1),r.uniform(),r.uniform(0,6)) for _ in range(110)]
FL=[(inst(gd),r.uniform(-1,1),r.uniform(),r.uniform(0,6)) for _ in range(70)]
# camera and basket
sc=empty(); blk=F_('sco',(.05,.055,.07),rough=.3,coat=.6); t=np.linspace(0,1,60); path=np.column_stack([.25+4.6*t**1.5,-.25-.0*t,-4.95-1.35*np.sin(t*1.7)+.5*t]); inst(tubed(path,.36,blk,24),par=sc); inst(ball(glow('lens',(1.,.96,.84),3.),3),(.10,-.42,-4.62),s=.09,par=sc); inst(ball(F_('len2',(.18,.26,.36),rough=.05,coat=1.),3),(.33,-.52,-4.70),s=.11,par=sc)
sh=inst(tubed(np.column_stack([0*t,0*t,-3.6*t]),.075,F_('she',(.42,.66,.80),coat=.6),14)); wrm=F_('wire',(.80,.82,.86),rough=.18,metal=1.) if 'metal' in F_.__code__.co_varnames else F_('wire',(.80,.82,.86),rough=.15,coat=1.); s_=np.linspace(0,1,40); WR=[tube(np.c_[0*s_,0*s_,s_],.026,wrm,8) for _ in range(6)]
def rebuild(o,P,rr,n): kit_P=np.asarray(P,float); me=tubed(kit_P,rr,o.data.materials[0],n); V=np.empty(len(me.vertices)*3); me.vertices.foreach_get('co',V); setv(o,V.reshape(-1,3)); bpy.data.meshes.remove(me)
def frame(f):
    op=ss(f,130,152); out=ss(f,184,216); re=ss(f,200,236); down=out; zs=ZS-2.75*out; xs=X0+.45*out**2; ys=-.30-.75*out; RR=RD(Z,op,re,ZS-1.4*min(1,1.8*out)); lz=lambda a:X0+.0*a
    q=RR-ET*.035*np.abs(np.sin(U*9+2*n1)); setv(DU,np.stack([X0+q*np.sin(U),q*np.cos(U),Z],-1).reshape(-1,3)); setv(OU,np.stack([X0+(RR+.28)*np.sin(U),(RR+.28)*np.cos(U),Z],-1).reshape(-1,3))
    inf=ss(f,20,110)*(1-.5*re); c=np.broadcast_to(A_([.62,.54,.18]),(U.size,3))*(1+.10*n1.ravel())[:,None]; c=paint(c,inf*.55*sm((Z.ravel()+1.4)/.6),(.74,.22,.12)); setc(DU,np.clip(c,0,1)); rz=RD(z[iz],op,re,ZS-1.4*min(1,1.8*out))
    for sg,w,o in CE: rebuild(o,np.c_[X0+sg*(rz+w),0*iz-.02,z[iz]],.085,10)
    r0=float(RD(A_([ZP]),op,re,-9)[0]); [setattr(o,'location',(X0+sg*(r0+.26),0,ZP-.02+(w if w>0 else w)*1.)) for sg,w,o in WL]; [setattr(o,'scale',(sg,1,1)) for sg,w,o in WL]; [put(o,(X0+sg*(r0+.17),-.05,ZP-.02),(0,sg*.3,0)) for o,sg in zip(LIP_,(-1,1))]
    put(ST,(xs,ys,zs),(0,.6*out,0))
    for o,k0,dx,rt in RB: k=(k0+f/80.)%1; zz=ZP+.2+9.6*k; put(o,(vx(zz)+dx,-.12,zz),rt+A_([f*.05,0,f*.03]),s=min(1,14*k)+1e-3)
    pr=.05*ss(f,30,110)*math.sin(f*.5)
    for o,p,rt,b,p0,uu,i in BC:
        a=ss(f,b,b+10) if b else 1; j=.05*A_([math.sin(f*.11+rt[0]),0,math.cos(f*.09+rt[1])]); x=p+j; t0=46+60*uu; mv=(i%4==0 and i>6)
        if mv and f>t0: k=(f-t0)/60.; h=ss(k,0,.5); u2=max(0,k-.45); zq=p[2]+.6*h+3.6*u2; x=(p+j)*(1-h)+A_([vx(zq)-.15+.3*uu,-.75,zq])*h; x[2]=zq
        go=ss(f,192+16*uu,226+14*uu); x=x if (mv and f>t0) else x+A_([.25*go*(x[2]*0),-.25*go,-(x[2]+6.4)*go]); hd=(f<b) or x[2]>6.8 or go>.97 and not mv
        wash=1-ss(f,205,238) if mv else 1; put(o,x,rt+A_([.3*math.sin(f*.1+i),f*.02,0]),s=a*wash*(1-ss(go,.85,1))+1e-3,hide=hd)
    for o,x,y,uu,ph in GD:
        fl=max(0,f-196)/40.; zz=-.75+5.6*uu+.04*math.sin(f*.07+ph); zz=zz-7.5*fl*fl*.6-2*fl; top=5.6
        while zz<-6.6: zz+=12.5
        rr=float(RD(A_([zz]),op,re,-9)[0]) if zz>ZP else .9; put(o,(X0+x*min(1,rr/.98)+.03*math.cos(f*.06+ph),y,zz),s=(.06 if zz>-.8 or f>196 else .001),hide=zz>7.2)
    for o,x,uu,ph in FL:
        k=((f-203)/32.+uu)%1; on=f>203+30*uu; h=6.8*k*k; put(o,(X0+.35*x*(1+2.0*k),-.5-.3*k,ZP+.9-h),s=.085*min(1,8*k)+1e-3,hide=not on)
    # scope arrives, sheath goes up, basket opens round the stone
    a=ss(f,112,136); put(sc,(6.5*(1-a),0,-1.4*(1-a))); gu=ss(f,150,166); hide(sh,f<134); opn=ss(f,162,176); cl=ss(f,178,186); tipz=-4.6+gu*2.45-2.65*out; tipz=tipz; bx=X0+.10+.0*gu; t9=np.linspace(0,1,60)[:,None]; e0=A_([.27+6.5*(1-a),-.62,-4.86-1.4*(1-a)]); e1=A_([X0+.10+.42*out,-.62-.45*out,max(tipz,-4.55)]); e2=A_([e1[0]+.05,e1[1],min(e1[2],-4.2)-.30]); rebuild(sh,(1-t9)**2*e0+2*t9*(1-t9)*e2+t9**2*e1,.075,14)
    for i,o in enumerate(WR):
        b=i*np.pi/3+.3; W=(RS+.10)*opn*(1-.07*cl); H=1.85*opn+.05; zc=zs; s=s_; P=np.column_stack([xs*opn+(X0+.10+.42*out)*(1-opn)+W*np.sin(np.pi*np.clip(s,0,1))**.7*np.cos(b),ys*opn-.62*(1-opn)+W*np.sin(np.pi*s)**.7*np.sin(b),(tipz-.05)*(1-s)+(zs+RS+.28)*s*opn+(tipz+.05)*s*(1-opn)]); rebuild(o,P,.028,8); hide(o,f<160)
