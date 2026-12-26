# a capillary in dengue: soft coat, red cells, platelets (0-40); N S one and signals arrive (24-70); the coat is stripped (62-108); cells part and plasma runs out (100-239); the blood thickens, platelets fall (130-239)
exec(open(HERE+'/lib.py').read()); r=R3(4); ZL,ZU=-1.75,2.25; E1=Endo(ZL,2.05,3,3,-1.2); E2=Endo(0,2.05,3,3,-1.2,seed=5)
def up(g):
    E2.gap(g)
    for o,x,y,z,i,j in E2.o: o.rotation_euler=(0,math.pi,0); o.location=(x,y,ZU)
bx=np.linspace(-9,9,180); bz=np.linspace(-9,9,180); BX,BZ=np.meshgrid(bx,bz,indexing='ij'); qb=np.column_stack([BX.ravel(),BZ.ravel()]); ins=(1-sm((np.abs(qb[:,1]-.25)-2.0)/.15)); cb=paint(np.tile(A_([.42,.17,.15]),(len(qb),1))*(1+.10*nz(qb,1.2,3))[:,None],ins,(.60,.17,.13)); cmesh('bk',np.column_stack([qb[:,0],4.4+0*qb[:,0],qb[:,1]]),grid(180,180)[:,::-1],cb,vmat('bkm',rough=.6,bump=.3,ns=3,coat=.1))
collagen(26,(-8,8),(-1.0,3),(-6.2,-2.35),3,col=(.66,.42,.36)); collagen(14,(-8,8),(-1.0,3),(2.9,5.8),4,col=(.66,.42,.36))
tp=lambda x:.09+.28*np.exp(-(((np.asarray(x)+1.025)%2.05-1.025)/.42)**2)
hm=[tubed([[0,0,0],[.02*g,0,.20],[.07*g,.01,.36],[.05*g,0,.50]],.011,F_('gly',(.80,.88,.62),rough=.4,coat=.3),4) for g in (1,-1,2)]; HR=[(inst(hm[k%3]),r.uniform(-3.7,3.7),(-1.75 if k%2 else r.uniform(-2.2,1.2)),1 if k%5<3 else -1,r.uniform(),r.normal(0,1,3)) for k in range(1100)]
rb=rbcd(.46); PO=[]; 
for _ in range(9000):
    if len(PO)>=62: break
    p=A_([r.uniform(-5.5,5.5),r.uniform(-1.1,2.4),r.uniform(-.95,1.45)])
    if all(min(np.linalg.norm(p-q_),np.linalg.norm(p+[11,0,0]-q_),np.linalg.norm(p-[11,0,0]-q_))>.62 for q_ in PO): PO.append(p)
RB=[(inst(rb),p,r.uniform(0,6,3),k<22,r.uniform()) for k,p in enumerate(PO)]
pl=plate_me(.15); PL=[(inst(pl),A_([r.uniform(-5,5),r.uniform(-1.5,.3),r.uniform(-.9,1.4)]),r.uniform(),r.normal(0,1,3),k) for k in range(30)]
ns=beads([(.085*math.cos(a),.03*(-1)**k,.085*math.sin(a)) for k,a in enumerate(np.arange(6)*math.pi/3)],.055,F_('ns1',(.30,.52,.86),coat=.4),l=2); NS=[(inst(ns),r.uniform(),r.uniform(-3.2,3.2),r.normal(0,1,3),1 if k%5<3 else -1) for k in range(44)]; sg=ball(glow('sig',(.98,.35,.62),1.5),2,b=.1); SG=[(inst(sg),r.uniform(),r.uniform(-3.2,3.2),r.normal(0,1,3),1 if k%5<3 else -1) for k in range(60)]
pm=ball(see('pls',(.96,.74,.26),.42,rough=.08,coat=1.),2,b=.05); PM=[(inst(pm),r.uniform(),(-3.075,-1.025,1.025,3.075)[k%4],r.normal(0,1,3),1 if k%7<5 else -1,r.uniform(.05,.115)) for k in range(300)]
view=std((1.0,-13.4,.9),(0,0,-.55),fs=5,lens=44)
def frame(f):
    g=.20*ss(f,98,140); E1.gap(g); up(g*.8); th=ss(f,122,205); mv=(f*.050 if f<122 else 122*.050+(f-122)*.050*(1-.55*th))
    for o,x,y,s,q,v in HR:
        x=x+0; b=(f-62-40*q)/34.; z0=(ZL+float(tp(x))-.03) if s>0 else ZU-float(tp(x))+.03; sw=.18*math.sin(f*.12+x*2); 
        if b<=0: put(o,(x,y,z0),(0 if s>0 else math.pi,sw*s,0),1.,hide=False)
        else: put(o,(x+5.5*b*b+.5*b,y-.1*b,z0+s*(1.1*b*(1-.4*b)+.15)),(v[0]*b*3+(0 if s>0 else math.pi),sw+v[1]*b*3,v[2]*b*2),max(1e-3,1-.5*b),hide=b>1.1)
    for o,p,rt,early,q in RB:
        x=(p[0]+mv+5.5)%11-5.5; u=1. if early else ss(f,118+70*q,160+70*q); x=lerp(-6.6,x,u) if u<1 else x; put(o,(float(x),p[1],p[2]+.05*math.sin(f*.05+q*9)),rt+mv*.25,hide=u<=0)
    for o,p,q,v,k in PL:
        x=(p[0]+mv*1.05+5.5)%11-5.5; t0=128+70*q; b=ss(f,t0,t0+30)
        if k%3==0: tx=(-3.0,-1.0,1.05,3.1)[k%4]+.12*v[0]; put(o,lerp((x,p[1],p[2]),(tx,-1.95,ZL+.17+.05*abs(v[2])),b),v*(1-b)+f*.03*(1-b),1.)
        else: put(o,(x,p[1],p[2]),v+f*.03,max(1-b,1e-3),hide=b>.98 or (k%6==1 and False))
    for S_,t_,sz in ((NS,24,1.),(SG,34,.05)):
        for o,q,x,v,s in S_: b=(f-t_-34*q)/34.; e=A_([x,-1.85+.2*v[1]*.4,(ZL+float(tp(x))+.40) if s>0 else ZU-float(tp(x))-.40]); u=sm(np.clip(b,0,1)); w=ss(f,92,116); put(o,lerp(A_([x-5.5,-1.5,.3+.5*v[2]]),e,u),v*(1-u)+v[0],sz*max(1-w,1e-3),hide=b<=0 or w>.98)
    for o,q,x,v,s,sz in PM:
        b=((f-104)/58.-q); 
        if b<0: o.hide_render=True; continue
        b%=1.; z0=ZL if s>0 else ZU; 
        if b<.42: u=sm(b/.42); p=lerp(A_([x+1.1*v[0]*.7,-1.6+.3*v[1]*.5,.25+.3*v[2]]),A_([x+.05*v[0],-1.9,z0]),u)
        else: u=(b-.42)/.58; p=A_([x+.05*v[0]+.95*np.clip(v[0],-1.6,1.6)*u**.8,-1.9+.3*u*v[1],z0-s*(3.0 if s>0 else 1.9)*u**.8*(.75+.25*abs(np.clip(v[2],-1.5,1.5)))])
        put(o,p,v,sz*math.sin(math.pi*min(1,.12+b*.86))**.4*(1+.5*ss(f,130,220)),hide=False)
    view()
