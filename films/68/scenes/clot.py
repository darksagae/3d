# a small vessel in Ebola. Infected macrophages roll in with tissue factor on their skin (0-50); threads of fibrin and platelets make small clots everywhere (50-140), the platelets are used up (to 160); the lining opens (164-180) and there is nothing left to close it (180-239)
exec(open(HERE+'/lib.py').read()); r=R3(4); ZL,ZU=-2.0,2.6; E1=Endo(ZL,2.05,3,3,-1.2); E2=Endo(0,2.05,3,3,-1.2,seed=5)
E2.gap(0)
for o,x,y,z,i,j in E2.o: o.rotation_euler=(0,math.pi,0); o.location=(x,y,ZU)
bx=np.linspace(-9,9,180); BX,BZ=np.meshgrid(bx,bx,indexing='ij'); qb=np.column_stack([BX.ravel(),BZ.ravel()]); ins=(1-sm((np.abs(qb[:,1]-.3)-2.2)/.15)); cb=paint(np.tile(A_([.42,.17,.15]),(len(qb),1))*(1+.10*nz(qb,1.2,3))[:,None],ins,(.50,.12,.10)); cmesh('bk',np.column_stack([qb[:,0],4.4+0*qb[:,0],qb[:,1]]),grid(180,180)[:,::-1],cb,vmat('bkm',rough=.6,bump=.3,ns=3,coat=.1))
collagen(30,(-8,8),(-1.0,3),(-6.4,-2.6),3,col=(.66,.42,.36)); collagen(12,(-8,8),(-1.0,3),(3.2,6.0),4,col=(.66,.42,.36))
rb=rbcd(.40); PO=[]
for _ in range(9000):
    if len(PO)>=34: break
    p=A_([r.uniform(-5.5,5.5),r.uniform(-.9,2.4),r.uniform(-1.2,1.8)])
    if all(min(np.linalg.norm(p-q_),np.linalg.norm(p+[11,0,0]-q_),np.linalg.norm(p-[11,0,0]-q_))>.80 for q_ in PO): PO.append(p)
RB=[(inst(rb),p,r.uniform(0,6,3),r.uniform(),k) for k,p in enumerate(PO)]
MC=[(macrophage(.78,3+k,l=5,feet=(((.9,-.1,-.7),.45,.06),((-.9,0,-.7),.45,.06),((.2,0,-1),.4,.06))),x,s) for k,(x,s) in enumerate(((-1.45,1),(1.75,-1)))]; tfm=F_('tf',(.98,.78,.18),rough=.25,coat=.6); tf=beads([(0,0,.04),(0,0,.12),(.035,0,.20),(-.035,0,.20)],(.035,.035,.045,.045),tfm,l=2); eb=thread_me(.62,.022,2,sc=(.90,.72,.36),hook=False)
for C,x,s in MC:
    for a in np.linspace(0,2*np.pi,34)[:-1]: i=int(a/2/np.pi*219); b=C.bd[i]; put(inst(tf,par=C.e),(b[0]*1.0,-.33*.78,b[2]*1.0),(0,math.atan2(b[0],b[2]),0))
    for _ in range(9): a,q=r.uniform(0,6.28),r.uniform(.25,.62); put(inst(eb,par=C.e),(q*math.cos(a)*.78,-.33*.78-.05,q*math.sin(a)*.78),(0,r.uniform(0,6),0))
CL=[(-1.55,-.55,.95,50),(1.75,.85,.95,62),(-.1,2.05,.62,78),(.05,-1.35,.60,90),(-2.75,1.75,.70,98),(3.0,-1.2,.70,104)]; fb=F_('fib',(.92,.88,.74),rough=.4,coat=.3); FB=[]
for k,(x,z,R,t0) in enumerate(CL):
    for _ in range(int(46*R)): a,b=r.uniform(0,2*np.pi,2); p0,p1=A_([math.cos(a),r.uniform(-.5,.3),math.sin(a)*.8]),A_([math.cos(b),r.uniform(-.5,.3),math.sin(b)*.8]); m=(p0+p1)/2+r.normal(0,.22,3); FB.append((inst(tubedr(sp([p0*R*1.15,m*R,p1*R*1.15],18),np.linspace(.020,.014,18),fb,6)),k,r.uniform(),A_([p0[0]*R*1.15,p0[1]*R*1.15,p0[2]*R*1.15])))
pl=plate_me(.15); PL=[]
for k in range(74): i=k%len(CL); x,z,R,t0=CL[i]; v=r.normal(0,1,3); v/=np.linalg.norm(v); PL.append((inst(pl),A_([r.uniform(-5.5,5.5),r.uniform(-1.6,.4),r.uniform(-1.3,1.9)]),i,A_([x+R*.78*v[0],-1.45-.25*abs(v[1]),z+R*.62*v[2]]),r.uniform(),r.normal(0,1,3)))
GX=1.025; HO=[(inst(rb),r.uniform(),r.normal(0,1,3)) for _ in range(46)]; view=std((1.0,-13.4,1.0),(0,0,-.45),fs=5,lens=44)
def frame(f):
    g=.30*ss(f,162,184); E1.gap(g,only={(0,0),(1,0),(0,1),(1,1)}); E1.o[0]; cg=ss(f,56,140); mv=f*.050 if f<70 else 3.5+(f-70)*.050*(1-.35*cg)
    for C,x,s in MC: u=ss(f,0,44); zz=(ZL+.93) if s>0 else (ZU-.93); C.at((lerp(-5.6 if s>0 else -6.4,x,u),-1.05,zz+.5*s*(1-u)),(0 if s>0 else math.pi,.0,0) if False else (0,(0 if s>0 else math.pi)+ (1-u)*-2.0,0))
    for o,k,q,p in FB: x,z,R,t0=CL[k]; u=ss(f,t0+26*q,t0+22+26*q); put(o,A_([x,-1.25,z])+p*(1-u),s=max(u,1e-3),hide=u<=0)
    for o,p,i,tg,q,v in PL:
        x=(p[0]+mv*1.05+5.5)%11-5.5; t0=CL[i][3]+4+34*q; b=ss(f,t0,t0+26); x0=(p[0]+(t0*.050 if t0<70 else 3.5+(t0-70)*.045)*1.05+5.5)%11-5.5; st=A_([x if f<t0 else x0,p[1],p[2]]); put(o,lerp(st,tg,b),v+f*.03*(1-b))
    for o,p,rt,q,k in RB:
        x=(p[0]+mv+5.5)%11-5.5; put(o,(x,p[1]+.9*cg*(p[1]<0),p[2]+.05*math.sin(f*.05+q*9)),rt+mv*.25)
    for o,q,v in HO:
        t0=172+58*q; b=(f-t0)/38.; 
        if b<=0: o.hide_render=True; continue
        if b<.4: u=sm(b/.4); p=lerp((GX+1.4*v[0]*.6,-1.5+.2*v[1]*.4,-.4+.3*v[2]),(GX+.06*v[0],-1.75,ZL),u)
        else: u=min(1.6,(b-.4)/.6); p=A_([GX+.06*v[0]+1.0*np.clip(v[0],-1.8,1.8)*u**.8,-1.75+.25*v[1]*u,ZL-(1.0+1.9*q+.5*abs(v[2]))*u**.75*(1-.12*u)])
        put(o,p,v*3+min(b,1.5)*3,.85*min(1,b*5),hide=False)
    view()
