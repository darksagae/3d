# a stem cell in its place beside a sinusoid. MODE=divide: one becomes two, one stays, one leaves and changes (0-160). MODE=out: the anchor is cut and stem cells float into the blood. MODE=home: donor stem cells come with the blood, slip through the wall and settle
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','divide'); r=R3(5); ZT=-.55; RS=1.05
TV=Tube(x=(-6.4,6.4),y=-.1,z=ZT-RS,wall=.10,m=F_('si',(.74,.30,.30),bump=.3,nscale=4),m2=F_('so',(.80,.52,.46),bump=.3,nscale=4),n=9,Rc=.40,seed=3,sp=1.6,q=.9); closeloop(TV)
nu_=F_('enu',(.40,.16,.36),bump=.3); [inst(ball(nu_,3,(.34,.30,.075)),(x,-.12+.0,ZT+.055)) for x in np.arange(-5.4,6,2.3)]
# reticular cells of the niche: long thin arms, the signal comes from them
rm=F_('ret',(.46,.62,.50),bump=.35,nscale=5,coat=.2); RT=[(-1.75,.95,1),(1.55,2.35,2)]
for x,z,sd in RT:
    q=R3(sd+4); B=[[x,.55,z]]; inst(ball(rm,4,(.50,.38,.36),b=.12,seed=sd),(x,.55,z),(0,.5,0)); inst(ball(nu_,3,(.22,.12,.18)),(x,.20,z))
    for a in np.linspace(0,2*np.pi,8)[:-1]+q.uniform(0,.8): u=np.linspace(0,1,30); L_=q.uniform(1.6,2.8); tube_=tubedr(np.column_stack([x+math.cos(a)*u*L_+.16*np.sin(u*6+sd),.55+.35*u,z+math.sin(a)*u*L_*.9+.14*np.cos(u*7)]),.16*(1-u)**1.3+.028,rm,8); inst(tube_)
PR=[proto(blast(1,1)),proto(eryth(0)),proto(eryth(1)),proto(myelo()),proto(eryth(2))]
P,ks=pack(170,r.uniform(.44,.56,170),(-4.6,4.6),(-.0,7.),6,lambda P,R:np.column_stack([0*R,np.clip(ZT+.14+R-P[:,1],0,None)])*.7); BK=[(clone(PR[r.integers(5)],(P[i,0],1.75,P[i,1]),(0,r.uniform(0,6),0),.46)) for i in ks]
P2,k2=pack(60,r.uniform(.44,.56,60),(-4.6,4.6),(-8.,-3.0),7,lambda P,R:np.column_stack([0*R,-np.clip(P[:,1]+R-(ZT-2*RS-.14),0,None)])*.7); [clone(PR[r.integers(5)],(P2[i,0],.5,P2[i,1]),(0,r.uniform(0,6),0),.48) for i in k2]
sg=ball(glow('cx',(.95,.62,.12),.35),2); SG=[(inst(sg,s=.05),i%2,r.normal(0,1,3),r.uniform()) for i in range(60)]
S0=A_([-.25,-.55,ZT+.10+.72]); view=std((.8,-11.6,1.9),(.1,0,.35),fs=1.4)
if MD=='divide':
    T2=Twin(lambda:stemc(1,7)); mb=bpy.data.materials
    MA=[F_('sm'),F_('sc'),F_('sn')]
    # the daughter that leaves gets her own materials, so her colour can change slowly
    CP=[]
    for o,_ in T2.b.M: m=o.data.materials[0].copy(); o.data.materials[0]=m; CP.append(m)
    c0=[[tuple(e.color) for e in [n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements] for m in CP]; TG=[(.50,.44,.68),(.62,.58,.84),(.38,.16,.44)]
else:
    ST=[stemc(1,7+i) for i in range(4)]
def frame(f):
    sig=1.
    TV.set(lambda x:RS+0*x,f,T=20,v=1.)
    if MD=='divide':
        d=ss(f,22,66); R=.72; sc=R*(1-.16*d+.14*ss(f,70,110)); w=ss(f,78,158); st=.03*math.sin(f*.12); ca=S0+A_([-.0,0,st]); an=.35
        el=.98*d*sc; T2.go(S0+A_([0,0,.10*d]),el,an,sc)
        u=A_([math.cos(an),0,math.sin(an)]); a0=S0+A_([0,0,.10*d])-u*el; b0=S0+A_([0,0,.10*d])+u*el; b1=A_([1.75,-.7,1.55]); q=ss(f,66,100); put(T2.a.e,a0*(1-q)+(S0+A_([-.12,0,0]))*q+A_([0,0,st*q])); put(T2.b.e,b0*(1-w)+b1*w+A_([0,-.2*math.sin(np.pi*w),.25*math.sin(np.pi*w)]),(0,-.5*w,0),1+.16*w)
        for m,c,t in zip(CP,c0,TG):
            for e,cc,k in zip([n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements,c,(.82,1)): e.color=[cc[i]*(1-w)+t[i]*k*w for i in range(3)]+[1]
        tg=S0
    else:
        tg=S0; lo=ZT-RS
        for i,C in enumerate(ST):
            rest=A_([[-.25,-.55,ZT+.82],[-1.95,-.5,ZT+.80],[1.45,-.5,ZT+.80],[.55,-.45,ZT+2.05]][i]); 
            if MD=='out': dl=(18,40,0,66)[i]; g=ss(f,26+dl,76+dl); s0=max(0,f-(62+dl)); X=rest[0]+.25*g+.055*np.interp(s0,[0,25,400],[0,12.5,387.5]); thr=rest[0]+.25*g; z=rest[2]*(1-g)+(lo+.18*(i%2))*g if i<3 else rest[2]*(1-g)+(lo-.05)*g
            else:
                t1=48+(40,62,0,20)[i]; g=ss(f,t1,t1+46); xs=rest[0]-.25; dt=max(0,t1-f); X=(xs-.055*np.interp(dt,[0,25,400],[0,12.5,387.5]))+.25*g; z=(lo+.18*(i%2))*(1-g)+rest[2]*g
            gz=ZT+.05
            def fn(V):
                V=V*.68; Z=V[:,2]+z; k=np.exp(-((Z-gz)/.34)**2)*min(1,5*g)*min(1,5*(1-g)) if 0<g<1 else 0*Z; W=V.copy(); W[:,0]*=1-.68*k; W[:,1]*=1-.45*k; W[:,2]*=1+.12*(k.max() if len(k) else 0); return W
            C.deform(fn); put(C.e,(X,rest[1]-.35*math.sin(np.pi*g),z+.03*math.sin(f*.12+i)*(1-g if MD=='out' else g)))
        sig=1-ss(f,6,30) if MD=='out' else ss(f,110,150)
    for o,k,v,p in SG:
        x,z,_s=RT[k]; h=(f/80.+p)%1; a=A_([x,.0,z]); b=tg+A_([v[0]*.45,-.1+.2*v[1],.35+.3*abs(v[2])]); put(o,a*(1-h)+b*h+A_([.15*math.sin(6*h+p*6),-.45*math.sin(np.pi*h),.2*math.sin(np.pi*h)]),s=.055*sig*math.sin(np.pi*h)**.5+1e-3,hide=sig<.03)
