# parietal cell membrane with proton pumps: H out, K in. 0-80 working; DRUG=1: the drug wakes in acid and locks the pumps (80-160)
DR=bool(os.environ.get('DRUG')); M_=Mem(h=.17,r=.088); r=R3(3); pa=F_('pmp',(.20,.42,.66),bump=.3,nscale=7,coat=.35); pb_=F_('pmb',(.36,.60,.76),bump=.3,nscale=7,coat=.35); ho=F_('hold',(.10,.20,.34),coat=.3)
P=[]
for x,y in ((-1.9,-1.0),(.35,-.9),(2.4,-.75),(-.8,1.2),(1.6,1.7),(-3.2,1.5)):
    e=empty((x,y,0)); g=[]
    for s_ in (-1,1): 
        up=inst(beads([[s_*.30,0,.12],[s_*.34,.05,.42],[s_*.30,0,-.18],[s_*.30,.02,-.48],[s_*.28,-.05,.62]],[.24,.22,.22,.24,.16],pa if s_<0 else pb_),par=e); lo=inst(beads([[s_*.34,0,-.80],[s_*.42,.1,-1.08],[s_*.20,-.05,-1.2]],[.25,.24,.22],pb_ if s_<0 else pa),par=e); g+=[up,lo]
    P.append((e,g,x,y))
hh=hplus=ball(F_('hpl',(.98,.86,.14),rough=.3,coat=.4,mottled=.05),3,(.10,)*3); kk=ball(F_('kio',(.66,.38,.86),rough=.3,coat=.4,mottled=.05),3,(.14,)*3); atp=blob(glow('atp',(.98,.50,.14),.6),4,.13,3)
I=[(inst(hh),inst(kk),i,k) for i in range(6) for k in range(3)]; BG=[(inst(hh),r.uniform(-4.5,4.5),r.uniform(-1.4,3),r.uniform(1.,4.6),r.uniform(0,6,2)) for _ in range(70)]; BK=[(inst(kk),r.uniform(-4.5,4.5),r.uniform(-1.4,3),r.uniform(1.,4.4),r.uniform(0,6,2)) for _ in range(14)]
dg=blob(F_('ppi0',(.62,.62,.60),coat=.3),5,.16,4); dw=blob(glow('ppi1',(.86,.12,.34),.25),5,.16,4); D=[(inst(dg),inst(dw),i,A_([r.uniform(-1.5,1.5),-.4,3.6+r.uniform(-.5,.8)])) for i in range(6)]
mi=F_('mit',(.60,.22,.18),bump=.4); [inst(ball(mi,4,(.75,.42,.38),b=.06,fr=6,seed=i),(x,y,z),(0,a,0)) for i,(x,y,z,a) in enumerate(((-2.2,.6,-3.1,.3),(.4,.2,-3.6,-.4),(2.6,.8,-3.0,.7),(-.9,.9,-5.,.1),(1.9,.4,-5.2,-.3),(-3.6,1.,-5.,.8)))]; AT=[(inst(atp),i,r.uniform()) for i in range(6)]
view=std((.8,-12.0,2.3),(0,0,-.35))
def frame(f):
    for i,(e,g,x,y) in enumerate(P):
        lk=ss(f,96+i*7,104+i*7) if DR else 0; ph=((f+i*13)%40)/40.; w=math.sin(2*np.pi*ph)*(1-lk)
        for j,o in enumerate(g): s_=-1 if j<2 else 1; o.rotation_euler=(0,s_*.14*w*(1 if j%2==0 else -1),0)
    for h,k_,i,j in I:
        lk=DR and f>100+i*7; e,g,x,y=P[i]; ph=((f+i*13+j*40)%120)/120.; u=ph; zz=-2.2+5.2*u; put(h,(x+.05*math.sin(9*u)+.5*max(0,u-.72)*(-1)**i,y-.30,zz),hide=lk); zk=2.8-5.*u; put(k_,(x+.22+.4*max(0,.3-u),y-.32,zk),hide=lk)
    n=1. if not DR else 1-.8*ss(f,110,160)
    for q,(o,x,y,z,p) in enumerate(BG): put(o,(x+.2*math.sin(f*.06+p[0]),y,z+.2*math.cos(f*.05+p[1])),hide=q>n*70)
    for o,x,y,z,p in BK: put(o,(x+.2*math.sin(f*.05+p[0]),y,z+.2*math.cos(f*.06+p[1])))
    for o,i,u in AT: k=(f/40.+u)%1; e,g,x,y=P[i]; put(o,(x-1.0+.75*k,y-.3,-2.1+.9*k),s=1.1*(1-ss(k,.8,1.))+1e-3,hide=DR and f>96+i*7)
    for a,b,i,p0 in D:
        x,y=P[i][2:]; u=ss(f,58+i*7,98+i*7); p=p0*(1-u)+A_([x,y-.36,.72])*u if f>=30 else p0; q=ss(f,0,40); p=p+A_([0,0,2.4*(1-q)]); aw=f>44+i*4; put(a,p,(f*.05+i,0,0),s=1.25,hide=(not DR) or aw); put(b,p,(f*.05*(1-u)+i,0,0),s=1.35,hide=(not DR) or not aw)
