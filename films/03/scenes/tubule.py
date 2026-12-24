# wall of the kidney tube: urine above, cell below. MODE loop: carrier for sodium, potassium and two chlorides, blocked by furosemide; sglt: carrier for sodium and sugar, blocked by an SGLT2 inhibitor
# 0-79 working (loops every 40), 60-110 the drug arrives and sits, 110-200 salt (or sugar) and water stay in the tube and flow away (160-199 loops)
MD=os.environ.get('MODE','loop'); M_=Mem(h=.17,r=.088,col=(.80,.50,.30)); r=R3(5); S_=MD=='sglt'
ca,cb_=((.22,.46,.40),(.38,.64,.54)) if not S_ else ((.46,.30,.54),(.64,.48,.70)); pa=F_('ca',ca,bump=.3,nscale=7,coat=.35); pb_=F_('cb',cb_,bump=.3,nscale=7,coat=.35)
C=[]
for x,y in ((-1.95,-.95),(.15,-.90),(2.25,-.80),(-.95,1.25),(1.35,1.6),(-3.2,1.6),(3.4,1.4)):
    e=empty((x,y,-.17)); H=[]
    for s in (-1,1): h=empty((0,0,0)); h.parent=e; inst(beads([[s*.30,.06,.42],[s*.36,.0,.12],[s*.36,.02,-.20],[s*.31,.06,-.50],[s*.40,.22,.62],[s*.42,.22,-.70],[s*.22,.38,.0],[s*.24,.36,.38],[s*.24,.36,-.40]],[.21,.23,.23,.21,.17,.17,.24,.20,.20],pa if s<0 else pb_),par=h); H.append(h)
    C.append((e,H,x,y))
def ion(n,c,R): return ball(F_(n,c,rough=.3,coat=.4,mottled=.05),3,(R,)*3)
na=ion('na',(.98,.72,.14),.105); k_=ion('ki',(.60,.34,.86),.135); cl=ion('cl',(.40,.80,.42),.130)
def ring(): a=np.arange(6)/6*2*np.pi; P=np.column_stack([.15*np.cos(a),.03*np.sin(3*a),.15*np.sin(a)]); return np.vstack([P,[[.26,.03,.10],[-.26,-.03,-.10],[.12,.05,-.27],[-.10,.05,.28]]]),[.085]*6+[.06]*4
gl=beads(*ring(),F_('glu',(.94,.92,.88),rough=.3,coat=.5,mottled=.05),l=2); wa=beads([[0,0,0],[.055,0,.042],[-.055,0,.042]],[.052,.034,.034],F_('wat',(.42,.66,.94),rough=.2,coat=.6,mottled=.03),l=2)
CG=[(na,A_([-.10,0,.12])),(k_,A_([.11,0,.10])),(cl,A_([-.09,0,-.13])),(cl,A_([.12,0,-.14]))] if not S_ else [(na,A_([-.13,0,-.14])),(gl,A_([.07,0,.10]))]
I=[(inst(m),off,i,j,q,r.normal(0,1,3)) for i in range(len(C)) for q in (0,1,2) for j,(m,off) in enumerate(CG)]
fr=[(na,16),(k_,8),(cl,20)] if not S_ else [(na,16),(gl,14),(cl,8)]; FREE=[(inst(m),r.uniform(0,1),r.uniform(-1.3,3.2),r.uniform(.75,4.6),r.uniform(0,6,3),u,m is gl) for m,n in fr for u in (np.arange(n*2)+.5)/(n*2)]; WT=[(inst(wa),r.uniform(0,1),r.uniform(-1.4,3.2),r.uniform(.60,4.9),r.uniform(0,6,3),(i+.5)/230.) for i in range(230)]; WI=[(inst(wa),r.uniform(-4.5,4.5),r.uniform(-1.3,3),r.uniform(-4.6,-1.3),r.uniform(0,6,3)) for i in range(46)]
dm=glow('fur',(.92,.10,.20),.30); db=F_('fur2',(.96,.60,.20),coat=.4); q6=np.arange(6)/6*2*np.pi; DP=np.column_stack([.16*np.cos(q6),0*q6,.16*np.sin(q6)]); D1=beads(DP,[.095]*6,dm,l=2); D2=beads([[.30,0,.06],[.42,0,-.06],[-.28,0,.10],[-.34,.02,-.08]],[.085,.08,.09,.075],db,l=2)
DD=[]
for i in range(len(C)): e=empty(); inst(D1,par=e); inst(D2,par=e); DD.append((e,i,r.normal(0,1,3)))
view=std((.9,-11.8,2.9),(.05,0,-.30),lens=39)
def frame(f):
    for i,(e,H,x,y) in enumerate(C):
        lk=ss(f,84+i*4,100+i*4); a=.5-.5*math.cos(2*np.pi*(((f+i*13)%40)/40.)); t=(-.17+.34*a)*(1-lk)-.17*lk       # opens to the urine, then to the cell
        for s,h in zip((-1,1),H): h.rotation_euler=(0,s*(-t),0)
    for o,off,i,j,q,v in I:
        e,H,x,y=C[i]; k=((f+i*13)/40.+q)%3/3.; t0=f-(k*3-1.)*40        # three waves of cargo on each carrier; one enters every 40 frames
        ok=t0<76+i*4; u=k*3; site=A_([x,y-.06,-.17])
        if u<1: g=sm(u); p=A_([x+.9*v[0]*(1-g),y-.45*(1-g),1.75-1.80*g+.0])+off*(1+1.8*(1-g))
        elif u<1.55: g=(u-1)/.55; p=site+off+A_([0,0,.12-.42*sm(g)])
        else: g=(u-1.55)/1.45; p=site+off*(1+2.2*g)+A_([.6*v[1]*g,-.25*g,-.30-3.6*g])
        put(o,p,(v[0]*3,f*.02,v[1]*3),s=min(1.,8*k,8*(1-k))+1e-3,hide=not ok)
    kp=ss(f,100,165); fl=max(0,f-60); drift=(f/160.+1.0*(fl**2/2/60. if fl<60 else 30+(fl-60))/80.)
    for o,x,y,z,ph,u,big in FREE: q=(x+drift)%1; put(o,(-5.2+10.4*q,y,z+.12*math.sin(2*np.pi*f/40+ph[0])),ph+f*.02*(1 if big else 0),s=max(1e-3,min(1,12*q,12*(1-q),10*(.45+.65*kp-u))),hide=False)
    for o,x,y,z,ph,u in WT: q=(x+drift)%1; put(o,(-5.2+10.4*q,y,z+.10*math.sin(2*np.pi*f/40+ph[0])),ph+f*.03,s=1.25*max(1e-3,min(1,12*q,12*(1-q),10*(.34+.76*kp-u))))
    for o,x,y,z,ph in WI: put(o,(x+.10*math.sin(2*np.pi*f/40+ph[0]),y,z+.10*math.cos(2*np.pi*f/40+ph[1])),ph,s=1.2)
    for e,i,v in DD:
        _,H,x,y=C[i]; g=ss(f,58+i*4,96+i*4); p0=A_([x-2.6+.4*v[0],y-.3,3.4+.3*v[1]]); a=ss(f,40,60); put(e,(p0+A_([0,0,2.4*(1-a)]))*(1-g)+A_([x,y-.10,.04])*g,(0,(1-g)*(f*.06+i),0),s=1.25); hide(e,f<41)
