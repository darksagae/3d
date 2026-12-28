# the surface of a macrophage: a germ arrives (0-50), Toll-like receptor four feels endotoxin, number five feels the tail; the messenger enters the nucleus (75-130) and alarm signals leave the cell (from 140). 0..230
exec(open(HERE+'/lib.py').read()); r=R3(5); Y0=-1.; ZM=1.25; MB=Mem(x=(-4.9,4.9),y=(-1.2,3.0),h=.165,r=.085,col=(.80,.58,.66)); collagen(12,(-6,6),(3.2,4.5),(-6,0),3,r=(.015,.04),col=(.46,.28,.30))
# receptors: horseshoe outside, stalk through the membrane, domain inside; in pairs
def tlr(x,c1,c2):
    E=[]
    for s in (-1,1):
        e=empty((x+s*.30,Y0,ZM)); m=F_(f't{c1}',c1,bump=.3,coat=.35); t=np.linspace(-.9,np.pi+.3,11); P=[[s*(.42*math.sin(q)),0,.86-.40*math.cos(q)] for q in t]; inst(beads(P,[.125]*11,m,l=3),par=e); inst(beads([[0,0,.42],[0,0,.18],[0,0,-.08],[0,0,-.32]],[.10,.085,.085,.09],m,l=2),par=e); inst(beads([[0,0,-.55],[.10*s,0,-.70],[-.06*s,0,-.80]],[.17,.14,.14],F_(f'u{c2}',c2,bump=.3,coat=.35),l=3),par=e); E.append((e,s))
    return E
R4=tlr(-1.35,(.36,.62,.80),(.24,.46,.66)); R5=tlr(1.55,(.86,.58,.30),(.72,.42,.20))
# the germ lies above; its wall carries endotoxin; its tail hangs to the right
GE=empty(); GE.rotation_mode='XYZ'; inst(rodd(1.30,.62,SALM()),par=GE); lm=beads([[0,0,0],[0,0,.09],[0,0,.18]],[.045,.04,.045],glow('lps',(.98,.52,.30),.3),l=2); q=R3(3)
for i in range(210): x=q.uniform(-1.24,1.24); an=q.uniform(0,2*np.pi); rr=.62*math.sqrt(max(0,1-abs(x/1.30)**8)); inst(lm,(x,rr*math.cos(an),rr*math.sin(an)),(-an+np.pi/2,0,0),1.,par=GE)
fm=F_('flg',(.60,.76,.56),coat=.2); u=np.linspace(0,1,90); fl=[]
for i,(b,l,dz) in enumerate(((-.10,3.0,-.9),(.25,2.8,.5),(.0,3.0,.1),(-.3,2.6,-.35))): P=np.column_stack([1.15+l*u,-.15+b+.10*np.cos(u*26+i),-.1+dz*u+.13*np.sin(u*26+i)*np.minimum(1,u*6)]); fl.append(tube(P,.045,fm,8,GE))
lamp=ball(glow('lmp',(.98,.92,.36),.8),3); LA=[(inst(lamp),x+s*.30,k) for k,x in ((0,-1.35),(1,1.55)) for s in (-1,1)]
# inside: the messenger held by its keeper, the nucleus with a gene
NC=A_([0,.6,-4.45]); nv,nf_=ico(5); SZ=A_([4.1,2.2,2.60]); V=nv*SZ*(1+.02*nz(nv,3,3))[:,None]; k=V[:,1]>-1.15; nm=F_('nuo',(.50,.30,.56),bump=.35,nscale=5,coat=.25); ni=F_('nui',(.20,.09,.24),bump=.3,nscale=3,rough=.7,coat=0); obj(V+NC,nf_[k[nf_].all(1)],nm); obj(V*.965+NC,nf_[k[nf_].all(1)][:,::-1],ni); an=np.linspace(0,2*np.pi,160); c_=math.sqrt(1-(1.15/2.2)**2); RIM=np.column_stack([4.03*c_*np.cos(an),0*an-1.15,2.55*c_*np.sin(an)])+NC; tube(RIM,.085,nm,10)
pore=tubed(np.column_stack([.17*np.cos(np.linspace(0,2*np.pi,20)),.17*np.sin(np.linspace(0,2*np.pi,20)),0*np.linspace(0,1,20)]),.06,F_('por',(.80,.62,.82),coat=.3),7); PO=[RIM[int(j/(2*np.pi)*159)] for j in (1.05,1.45,1.70,2.10)]; [inst(pore,p+[0,-.06,0]) for p in PO]
g1=empty((0,-.95,-3.95)); dna(4.4,.21,4.6,par=g1)
n1=blob(F_('nfa',(.96,.56,.20),bump=.35,coat=.35),8,.25,2,.6); n2=blob(F_('nfb',(.90,.76,.28),bump=.35,coat=.35),8,.23,5,.6); ik=blob(F_('ikb',(.50,.52,.62),bump=.35,coat=.3),7,.23,9,.6); NF=[]
for i,x in enumerate((-2.5,-.75,.95,2.6)): e=empty(); inst(n1,(-.16,0,0),par=e); inst(n2,(.18,0,.02),par=e); NF.append((e,inst(ik),A_([x,Y0-.1,-.55-.25*(i%2)]),70+9*i,A_([-1.35+.9*i,-1.32,-3.72])))
sg=ball(glow('sg2',(.98,.90,.50),.7),2); SG=[(inst(sg),i%4,r.uniform(),r.normal(0,1,3)) for i in range(48)]
rn=tubed(np.column_stack([np.linspace(-.4,.4,40),0*np.linspace(0,1,40),.08*np.sin(np.linspace(0,12,40))]),.035,F_('mrn',(.90,.30,.36),coat=.4),7); RN=[(inst(rn),i/7.,i%2) for i in range(7)]
CY=[beads([[0,0,0],[.12,0,.04],[-.11,0,.05],[0,.03,.14]],[.12,.10,.10,.09],glow('cy%d'%i,c,.35),l=2) for i,c in enumerate(((.98,.36,.32),(.98,.80,.26),(.40,.80,.95),(.70,.90,.45)))]; CT=[(inst(CY[i%4]),i/40.,r.normal(0,1,3),r.uniform(-3.2,3.2)) for i in range(40)]
view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120; W=lambda x,y:.045*np.sin(x*1.1+a)+.03*np.sin(y*1.5-a); MB.go(lambda x,y:ZM+W(x,y)); w=lambda x:float(W(np.float64(x),np.float64(Y0)))
    ar=ss(f,0,52); put(GE,(-1.55-1.2*(1-ar),-.75,3.12+1.9*(1-ar)+.03*math.sin(a)),(0,.03*math.sin(a)-.25*(1-ar),0)); on=(ss(f,52,64),ss(f,58,70))
    for x,E,o in ((-1.35,R4,on[0]),(1.55,R5,on[1])):
        for e,s in E: put(e,(x+s*(.46-.16*o),Y0,ZM+w(x)),(0,.02*math.sin(a+s),0))
    for o,x,j in LA: s=.13*on[j]*(1+.12*math.sin(f*.3)); put(o,(x,Y0-.17,ZM-.70+w(x)),s=max(s,.001),hide=on[j]<.02)
    for o,j,u,v in SG:
        g=(f-66)/34.-u; q=g%1; ox=(-1.6,-1.05,1.3,1.85)[j]; b=NF[j]; act=1-ss(f,b[3]+20,b[3]+34); p=A_([ox,Y0-.2,ZM-.95])*(1-q)+(b[2]+[0,-.3,.25])*q; put(o,p+A_([.10*v[0],0,.10*v[2]]),s=.05*min(1,8*q,5*(1-q))*act+1e-4,hide=g<0 or act<.02)
    for i,(e,k_,p0,t0,gn) in enumerate(NF):
        rel=ss(f,t0+12,t0+30); q=ss(f,t0+26,t0+84)*1.; po=PO[(3,2,1,0)[i]]; K=[p0,po+A_([0,-.15,.5]),po+A_([0,-.15,-.35]),gn]; p=A_([np.interp(q,[0,.42,.60,1],[k__[j] for k__ in K]) for j in range(3)]); put(e,p+.02*A_([math.sin(a+i),0,math.cos(a+i)]),(0,2*q,0)); put(k_,p0+A_([.02+.55*rel,-.05,-.26-.30*rel])+.02*A_([math.sin(a+i),0,0]),(0,rel,0),max(1-.999*ss(f,t0+34,t0+56),.001)); hide(k_,f>t0+56)
    for o,u,j in RN: g=(f-140)/84.-u*.95; q=g%1; po=PO[(1,2)[j]]; s0=A_([(-.6,.7)[j],-1.4,-3.55]); e=A_([(-.9,.9)[j],Y0-.35,-.2]); p=s0*(1-min(q/.45,1))+(po+[0,-.2,0])*min(q/.45,1) if q<.45 else (po+[0,-.2,0])*(1-(q-.45)/.55)+e*((q-.45)/.55); put(o,p,(0,.6*math.sin(q*6),0),min(1,6*q,6*(1-q))+1e-4,hide=g<0)
    for o,u,v,x in CT: g=(f-160)/62.-u*.9; q=g%1; x_=x if min(abs(x+1.35),abs(x-1.55))>.8 else x*.12; p=A_([x_+.25*v[0]*q,Y0-.45,-.1+5.6*q+.15*v[2]]); put(o,p,v+f*.02,min(1,8*q,5*(1-q))*.95+1e-4,hide=g<0)
