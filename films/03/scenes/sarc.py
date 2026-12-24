# inside a heart muscle cell: thin and thick threads. 0-39 beats at rest length; 40-119 stretched first, stronger pull; 120-199 same, loops. DRUG=1: digoxin, more calcium, stronger grip (0-199)
DR=bool(os.environ.get('DRUG')); r=R3(4)
act=F_('act',(.86,.52,.26),bump=.25,nscale=9,coat=.25); act2=F_('act2',(.78,.40,.20),bump=.25,nscale=9,coat=.25); trop=F_('trop',(.30,.52,.44),bump=.2,coat=.3); myo=F_('myo',(.52,.10,.12),bump=.3,nscale=8,coat=.25); hd=F_('mhd',(.72,.18,.16),bump=.25,nscale=9,coat=.3); zm=F_('zd',(.66,.58,.62),bump=.5,nscale=7,coat=.15); ca=ball(glow('cal',(.40,.80,1.),.7),3,(.095,)*3)
LA_,LM=2.04,1.62      # length of a thin thread, half length of a thick thread
def thin():           # two twisted strings of actin beads with regulatory protein, from 0 to +x
    n=52; x=np.arange(n)*LA_/n+.05; a=np.arange(n)*.50; P=np.vstack([np.column_stack([x,.066*np.cos(a+q),.066*np.sin(a+q)]) for q in (0,np.pi)]); m=beads(P,.062,act,l=2); t=np.linspace(0,1,160); aa=t*n*.50
    return m,[tubed(np.column_stack([t*LA_+.05,.115*np.cos(aa+q+1.5),.115*np.sin(aa+q+1.5)]),.020,trop,6) for q in (0,np.pi)]
TH,TR=thin(); t=np.linspace(-1,1,60); TK=tubedr(np.column_stack([t*LM,0*t,0*t]),.105*np.clip((1-np.abs(t)**14),.05,1)**.5,myo,16)
HM=beads([[0,0,.0],[0,.0,.05],[0,.0,.10],[0,.0,.155]],[.030,.030,.036,.062],hd,l=2)   # a pair is mirrored
ROWS=[(z,y) for y in (0.,1.05,2.1) for z in np.arange(-3.6,4.4,1.2)]
Z=[]; T=[]; K=[]; H=[]
for x0 in (-1,1): pass
SAR=(-1,0,1)          # three sarcomeres side by side
_v=[]
for k in (-1.5,-.5,.5,1.5):
    q=grid(70,40); ys=np.linspace(-.5,3.2,40); zs=np.linspace(-5.2,5.2,70); Zg,Yg=np.meshgrid(zs,ys,indexing='ij'); W=.075*np.sign(np.sin(Zg*5.24))*np.abs(np.sin(Zg*5.24))**.5+.05*nz(np.stack([Zg.ravel(),Yg.ravel()],1),1.4,int(k*2+9)).reshape(Zg.shape)
    F=np.vstack([q,q[:,::-1]+Zg.size]); V=np.vstack([np.stack([W-.07,Yg,Zg],-1).reshape(-1,3),np.stack([W+.07,Yg,Zg],-1).reshape(-1,3)]); fr=np.arange(70)*40; e=np.column_stack([fr[:-1],fr[1:],fr[1:]+Zg.size,fr[:-1]+Zg.size]); Z.append((obj(V,np.vstack([F,e]),zm),k))
for z,y in ROWS:
    for s in SAR:
        K.append((inst(TK),s,y,z))
        for d in (-1,1):
            for i in range(7): 
                for sd in (-1,1): H.append((inst(HM),s,d,.28+i*.205,y,z,sd,r.uniform(-.5,.5)))
for y in (0.,1.05,2.1):
    for z in np.arange(-4.2,4.9,1.2):
        for s in SAR:
            for d in (-1,1): T.append(([inst(m) for m in (TH,TR[0],TR[1])],s,d,y,z,r.uniform(0,6)))
C=[(inst(ca),r.uniform(-4.6,4.6),r.uniform(-.55,1.7),r.uniform(-4.2,4.4),r.uniform(0,6,3),i/90.) for i in range(90)]
for o in scn.objects: pass
view=std((1.3,-12.6,3.6),(0,.2,-.55),lens=37,fs=1.4,bg=(.040,.014,.018)); cyc.area('fr',(0,-9,1),(0,0,0),7,420,(1,.92,.88))
def grip(f): p=(f%40)/40.; return float(sm((p-.10)/.26)*(1-sm((p-.52)/.34)))
def frame(f):
    if DR: st,am=.35,.62+.38*ss(f,40,150)
    else: st=ss(f,44,74); am=.55+.45*st
    g=grip(f); L=4.55+.62*st-(.42+.62*am)*g            # length of one sarcomere
    for o,k in Z: put(o,(k*L,0,0))
    for o,s,y,z in K: put(o,(s*L,y,z))
    for O,s,d,y,z,a in T:
        for o in O: put(o,(s*L-d*L/2,y,z),(a,0,0 if d>0 else np.pi))
    for o,s,d,x,y,z,sd,j in H:
        w=.5-.5*math.cos(2*np.pi*(2*(f%40)/40.+j)); tilt=d*(1.22*(1-g)+(.50-1.0*w)*g)      # at rest the heads lie along the thread; with calcium they stand up, hold on, and swing towards the middle
        put(o,(s*L+d*x,y-.03,z+sd*.085),(0,tilt*sd+(0 if sd>0 else np.pi),0),s=1.75)
    n=(.30+.35*st if not DR else .25+.75*ss(f,40,150))
    for o,x,y,z,ph,u in C: 
        near=z-((z+4.2)%1.2)+(1.2 if (z+4.2)%1.2>.6 else 0); zz=z+(near+.20*(1 if ph[0]>3 else -1)-z)*g*.92
        put(o,(x+.10*math.sin(2*np.pi*f/40+ph[0]),y,zz+.08*math.cos(2*np.pi*f/40+ph[1])*(1-g)),s=.35+.65*float(sm((f%40-0)/6)*(1-sm((f%40-26)/12))),hide=u>n)
