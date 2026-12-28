# the wall of the gut with its glands. Donor T cells come up from below and kill the young cells in the depth of the glands; nothing replaces the surface any more and it falls away. 0..230
exec(open(HERE+'/lib.py').read()); r=R3(5); GX=[-2.7,-.9,.9,2.7]; ZT=2.0; ZB=-2.45; HW=.52; Y0=-1.0   # glands: middle, top, depth, half width of the lining line
lp=F_('lap',(.92,.70,.64),bump=.3,nscale=4,rough=.55,coat=.1)
# path of the lining: across the surface, down one side of a gland, round the bottom and up the other side
def path(x):
    P=[]; 
    for z in np.arange(ZT-.42,ZB+HW,-.05): P.append((x-HW,z,1.,0.))
    for a in np.linspace(np.pi,2*np.pi,24): P.append((x+HW*math.cos(a),ZB+HW+HW*math.sin(a),-math.cos(a),-math.sin(a)))
    for z in np.arange(ZB+HW,ZT-.42,.05): P.append((x+HW,z,-1.,0.))
    return A_(P)
def cells(P,d): s=np.r_[0,np.cumsum(np.hypot(*np.diff(P[:,:2],axis=0).T))]; n=int(s[-1]/d); return [[np.interp((i+.5)*s[-1]/n,s,P[:,j]) for j in range(4)] for i in range(n)]
cm=ball(F_('crc',(.94,.68,.60),bump=.3,coat=.25),3,(1,1,1),b=.04); cy=ball(F_('crb',(.80,.46,.58),bump=.3,coat=.25),3,b=.04); gb=ball(F_('mug',(.62,.84,.80),rough=.25,coat=.5),3); nu=ball(F_('nu'),2); C=[]
# wall of the tissue between the glands: painted face with holes for the glands
def colf(x,z,d): n=nz(np.column_stack([x,z]),4,3); n2=nz(np.column_stack([x,z]),12,4); c=np.tile(A_([.95,.76,.70]),(len(x),1))*(1+.05*n[:,None]); c=paint(c,(np.sin(z*9+x*3+2*n)>.75)*.4,(.99,.88,.82)); D=ZB-z; c=paint(c,(D>.50+.03*n)*(D<.74),(.74,.28,.24)); return paint(c,D>.74,(.96,.84,.74))
def inside(x,z): m=np.zeros(len(x),bool); 
def hole(x,z):
    m=np.zeros(len(x),bool)
    for g in GX: m|=(np.abs(x-g)<HW+.18)&(z>ZB+HW); m|=np.hypot(x-g,z-ZB-HW)<HW+.18
    return m
section((-5.4,5.4),lambda x,y:ZT-.14+0*x,-6.4,colf,y=Y0+.10,nx=900,nz_=620,ny=10,back=.4,topcol=(.95,.76,.70),hole=hole)
bk=F_('bkk',(.62,.30,.30),bump=.3,nscale=3,rough=.7,coat=0); obj([[-6,.55,-7],[6,.55,-7],[6,.55,ZT-.2],[-6,.55,ZT-.2]],[[0,1,2,3]],bk)
for g in GX:
    P=path(g); L=cells(P,.27)
    for j,(x,z,nx,nz_) in enumerate(L):
        dep=(ZT-z)/(ZT-ZB); goblet=(j*7+int(g*10))%4==0 and dep<.72; th=math.atan2(nz_,nx); o=inst(gb if goblet else (cy if dep>.80 else cm)); m=inst(nu); C.append(dict(o=o,m=m,x=x,z=z,nx=nx,nz=nz_,th=th,dep=dep,g=g,j=j,bot=dep>.78,sf=False,u=r.uniform()))
    for y in (-.25,.15): 
        for j,(x,z,nx,nz_) in enumerate(L): dep=(ZT-z)/(ZT-ZB); C.append(dict(o=inst(cm),m=None,y=y,x=x,z=z,nx=nx,nz=nz_,th=math.atan2(nz_,nx),dep=dep,g=g,j=j,bot=dep>.78,sf=False,u=r.uniform()))
SX=[x for x in np.arange(-5.0,5.05,.29) if min(abs(x-g) for g in GX)>HW-.02]
for j,x in enumerate(SX): goblet=j%4==1; o=inst(gb if goblet else cm); m=inst(nu); C.append(dict(o=o,m=m,x=x,z=ZT-.02,nx=0.,nz=1.,th=np.pi/2,dep=0.,g=GX[int(np.argmin([abs(x-g) for g in GX]))],j=j,bot=False,sf=True,u=r.uniform())); [C.append(dict(C[-1],o=inst(cm),m=None,y=y,u=r.uniform())) for y in (-.25,.15)]
VS=[]; [VS.append(inst(tubedr(np.column_stack([np.linspace(-6,6,60),0*np.linspace(0,1,60)+Y0+.05,z+.08*np.sin(np.linspace(0,14,60))]),R,m,12))) for z,R,m in ((-3.75,.11,F_('vs',(.72,.07,.06),coat=.4)),(-4.12,.14,F_('vb',(.24,.22,.52),coat=.4)))]
rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); T=[]
for i in range(20): 
    c=lymphocyte(.27,30+i%8,col=(.40,.58,.80),l=4); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.27,(0,np.pi/2-a,0),.30,par=c.e) for a in np.arange(9)*2*np.pi/9]
    g=GX[i%4]; q=i//4; an=[-2.35,-.80,-1.57,-2.95,-.20][q]; T.append((c,A_([g+(HW+.42)*math.cos(an),Y0-.22,ZB+HW+(HW+.42)*math.sin(an)]),8+9*q+3*(i%4),r.uniform(0,6),r.uniform(-1,1)))
gz=ball(glow('gzm',(.98,.34,.22),.7),2); GZ=[(inst(gz),i%20,r.uniform(),r.normal(0,1,3)) for i in range(100)]; fr=ball(F_('crb'),2,b=.1); FR=[]
for c in C:
    if c['bot'] and c['m'] is not None: FR+= [(inst(fr),c,r.uniform(0,6.28),r.uniform(.05,.10),r.uniform()) for _ in range(4)]
me=rbcd(.12); BLD=[(inst(me),r.uniform(-3.6,3.6),r.uniform(),r.uniform(0,6,3),r.normal(0,1,2)) for _ in range(44)]; wt=ball(see('wat',(.70,.84,.96),.40,rough=.06,coat=.8),2); WA=[(inst(wt),r.choice(GX),r.uniform(),r.normal(0,1,2),r.uniform(.05,.11)) for _ in range(70)]
view=std((.4,-13.0,1.2),(0,0,-.75))
def frame(f):
    a=2*np.pi*f/120
    for c in C:
        x,z,nx,nz_=c['x'],c['z'],c['nx'],c['nz']; gi=GX.index(c['g']); kill=0.; fall=0.; up=0.
        if c['bot']: t=74+9*gi+26*c['u']; kill=ss(f,t,t+34)
        elif c['sf'] or c['dep']<.30: t=136+14*c['u']+9*gi+30*c['dep']; fall=ss(f,t,t+58)
        s=max(1-kill,.001)*(1-.35*fall)*max(1-ss(fall,.8,1),.001); p=A_([x+.10*fall*math.sin(c['j']),c.get('y',Y0)-.25*fall,z+ (2.1*fall**1.5 if c['sf'] or fall else 0)]); fade=1-.0*fall
        put(c['o'],p,(c['j']*.7*fall,-c['th']+fall*2*math.sin(c['j']),0),A_([.25,.20,.15])*s,hide=s<.02)
        if c['m'] is not None: put(c['m'],p+A_([-nx*.10,-.19*s,-nz_*.10])*(1-.3*fall),s=.055*s,hide=s<.02)
    for (o,c,an,s,u) in FR: gi=GX.index(c['g']); t=74+9*gi+26*c['u']; k=ss(f,t+4,t+26); g=ss(f,t+20,t+110); p=A_([c['x']+c['nx']*(.25+.10*math.cos(an)),Y0-.25,c['z']+c['nz']*.25+.12*math.sin(an)]); p[2]+=3.0*g*u; p[0]+=(c['g']-p[0])*(.45+.4*u)*min(1,1.6*g); put(o,p,(an,an,0),s=s*k*(1-ss(g,.6,1))+1e-4,hide=k<=.02 or g>=.98)
    for c,p,t0,ph,sd in T: k=ss(f,t0,t0+46); st=A_([p[0]+sd*1.2,Y0-.25,-3.75]); gr=ss(f,t0-6,t0+8); c.at(st*(1-k)+p*k+.025*A_([math.sin(a+ph),0,math.cos(a+ph)]),(0,2*(1-k)+.2*math.sin(a+ph),0),sc=max(gr,.001)); hide(c.e,gr<=.01)
    for o,i,u,v in GZ: c,p,t0,ph,sd=T[i]; g_=GX[i%4]; tg=A_([g_,p[1],ZB+HW]); d=tg-p; d/=np.linalg.norm(d); g=(f-t0-50)/34.-u; q=g%1; on=1-ss(f,170,210); put(o,p+d*(.27+.32*q)+A_([.06*v[0],-.14,.06*v[2]]),s=.032*min(1,8*q,5*(1-q))*on+1e-4,hide=g<0 or on<.02)
    for o,x,u,rt,v in BLD: g=(f-176-36*u)/60.; q=min(max(g,0),1); put(o,(x+.3*v[0]*q,Y0-.30,ZT-.1+2.6*q*(.35+.65*abs(math.sin(rt[0]*7)))),rt+f*.03,s=min(1,6*q)+1e-4,hide=g<=0)
    for o,g_,u,v,s in WA: g=(f/70.+u)%1; on=ss(f,96+40*u,120+40*u); put(o,(g_+.16*v[0]*(1+2.5*max(0,g-.55)),Y0-.05,ZB+HW+.2+(ZT-ZB+2.6)*g),s=s*min(1,8*g,5*(1-g))*on+1e-4,hide=on<.02)
