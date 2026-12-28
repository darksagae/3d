# inside a brain vessel: bacteria in their coats are carried in the blood, hold on, open a joint or pass through a cell, and reach the fluid below. 0-199
exec(open(HERE+'/lib.py').read()); q=R3(4); ZC=1.45; RR=1.95; T=Tube(x=(-7,7),z=ZC,wall=.26,n=1,Rc=.85,sp=2.9,q=.40,m=F_('ti',(.80,.34,.28),bump=.3,nscale=4),m2=F_('to',(.74,.42,.36),bump=.3,nscale=4)); ZW=ZC-RR
tj=F_('tj',(.30,.62,.72),coat=.45); JX=(-2.05,1.55); tb=ball(tj,2); JB=[]
for x in JX:
    for a in np.linspace(0,np.pi,34): inst(tb,(x+.10*math.sin(5*a),(RR-.02)*math.sin(a)-.02,ZC+(RR-.02)*math.cos(a)),s=.055)
    for sg in (1,-1):
        for r_ in (.04,.13,.22): 
            for d in (-.055,.055): o=inst(tb,(x+d,-.05,ZC+sg*(RR+r_)),s=.062); JB.append((o,x,d,sg,A_(o.location)))
[inst(ball(F_('nu',(.36,.16,.34)),3,(.62,.26,.13)),(x,.05,ZC+sg*(RR+.10))) for x,sg in ((-.35,-1),(2.6,1),(-3.4,1),(-.5,1),(3.4,-1))]
gp=F_('gap',(.05,.02,.03),rough=.9,bump=0,coat=0); GP=[obj(np.zeros((4,3)),[[0,1,2,3]],gp) for _ in JX]; vc=ball(see('vac',(.96,.80,.74),.45,coat=.6),4); VC=inst(vc,(0,0,0))
# the fluid space below: web, cortex surface
sx=lambda x:-3.55+.62*np.sqrt(np.clip(1-np.abs((((x+.4)/3.2+.5)%1-.5)*2)**5,0,1)); X=np.linspace(-4.4,4.4,260); Y=np.linspace(-.55,3.8,50); Xt,Yt=np.meshgrid(X,Y,indexing='ij'); cx=vmat('cx',rough=.42,bump=.15,ns=7,coat=.35,mott=.08); cmesh('cxt',np.column_stack([Xt.ravel(),Yt.ravel(),sx(Xt+.25*np.sin(Yt)).ravel()]),grid(260,50),np.tile(A_([.84,.52,.48]),(Xt.size,1)),cx); zt=np.linspace(0,1,40); cmesh('cxf',np.stack([np.repeat(X[:,None],40,1),np.full((260,40),-.55),sx(X-.13)[:,None]-zt[None]*3.6],-1).reshape(-1,3),grid(260,40),paint(np.tile(A_([.84,.56,.52]),(260*40,1)),sm((np.tile(zt*3.6,260)-.9)/.12),(.93,.84,.72)),cx)
tm=F_('trab',(.92,.78,.74),coat=.4,bump=.1)
for i in range(26): x=q.uniform(-4,4); y=q.uniform(.3,2.6); inst(tubed([[x,y,ZW-.3],[x+q.normal(0,.12),y,(ZW+sx(x))/2],[x+q.normal(0,.25),y,float(sx(x))]],q.uniform(.012,.026),tm,6))
hm=F_('pil',(.86,.74,.90),coat=.3); PIL=tubed([[0,0,0],[.03,0,-.16],[-.02,0,-.34]],.010,hm,5)
BA=[]
for i in range(16):
    e=diplo(.155,cap=True); hs=[inst(PIL,(q.uniform(-.2,.2),0,-.12),(0,q.uniform(-.7,.7),0),par=e) for _ in range(6)]; BA.append((e,hs,i,q.uniform(0,6.28,3)))
RT=[]   # route: j=joint, c=through a cell, b=carried on
for i in range(16): RT.append(('j',JX[0]) if i in(0,3,6,9) else ('j',JX[1]) if i in(1,7,10) else ('c',-.20+.0*i) if i in(2,5) else ('b',0))
view=std((.35,-13.0,1.0),(0,0,-.45),fs=2.6)
def frame(f):
    T.set(lambda x:RR+0*x,f,v=1.,T=44); op=[ss(f,52,72),ss(f,60,80)]; view((.35,-13.0+.9*ss(f,30,90),1.0),(0,0,-.45-.25*ss(f,60,130)))
    for o,x,d,sg,p in JB:
        k=op[JX.index(x)]*(sg<0); o.location=(p[0]+np.sign(d)*.21*k,p[1],p[2])
    for g,x,k in zip(GP,JX,op): w=.20*k+1e-4; setv(g,A_([[x-w,-.03,ZW+.005],[x+w,-.03,ZW+.005],[x+w,-.03,ZW-.265],[x-w,-.03,ZW-.265]])); hide(g,k<.02)
    vis=0
    for e,hs,i,h in BA:
        kd,gx=RT[i]; t=6+6.2*i; w=.05*A_([math.sin(f*.08+h[0]),0,math.cos(f*.07+h[1])]); r=A_([0,.3*math.sin(f*.05+h[2]),0])
        if kd=='b': p=A_([-4.8+((f-t*.6)*.055+i*.9)%9.6,-.75,ZC+.75*math.sin(h[0])]); r=r+A_([f*.03,h[1],f*.02])
        else:
            st=gx+(.55 if i%2 else -.55)*(kd=='j'); tx=gx+1.3*math.sin(h[1]*3); K=[(t,-4.8,-.70,ZC+.4*math.sin(h[0])),(t+26,st-.7,-.68,ZW+.55),(t+36,st,-.62,ZW+.22),(t+54,st,-.62,ZW+.22),(t+64,gx,-.50,ZW+.10),(t+78,gx,-.46,ZW-.14),(t+92,gx+.1,-.55,ZW-.62),(t+124,tx,-.75,-1.55-.9*abs(math.sin(h[2])))]; K=A_(K); p=A_([_PI(K[:,0],K[:,j])(np.clip(f,K[0,0],K[-1,0])) for j in (1,2,3)]); on=ss(f,t+30,t+38)*(1-ss(f,t+54,t+62)); w=w*(1-.8*on); thr=ss(f,t+56,t+66)*(1-ss(f,t+84,t+94)); r=r*(1-on)+A_([0,1.5708*thr*(kd=='j'),0])
            if kd=='c': v=ss(f,t+52,t+68)*(1-ss(f,t+78,t+94)); 
            if kd=='c' and v>vis: vis=v; put(VC,p+A_([0,.05,0]),s=.36*v)
        shift(e,p+w,r); pk=(ss(f,t+28,t+40)*(1-ss(f,t+50,t+60)) if kd!='b' else 0); [put(o,s=max(pk,.01),hide=pk<.02) for o in hs]
    hide(VC,vis<.02)
