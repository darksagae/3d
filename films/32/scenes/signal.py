# inside a T cell. MODE=on: a foreign flag, calcium, calcineurin, the messenger enters the nucleus, interleukin two leaves and comes back, DNA is copied. MODE=drug: tacrolimus sits on calcineurin, basiliximab covers the receptor, mycophenolate takes the building blocks away. 0..230
exec(open(HERE+'/lib.py').read()); DG=os.environ.get('MODE','on')=='drug'; r=R3(5); ZM=2.75; YF=-1.0
MB=Mem(x=(-4.8,4.9),y=(-1.2,3.0),h=.165,r=.085,col=(.46,.58,.76)); pro=lambda P,R,m:beads(A_(P),A_(R),m,l=3)
# foreign flag from the kidney cell above, receptor below
XT,XR=-1.85,1.75; ta=F_('tca',(.90,.64,.18),bump=.3,coat=.35); tb=F_('tcb',(.98,.82,.44),bump=.3,coat=.35); TR=empty(); inst(pro([[-.14,0,-.75],[-.14,0,-.45],[-.14,0,-.15],[-.17,0,.15],[-.20,0,.42],[-.18,0,.70]],[.09,.09,.09,.16,.16,.15],ta),par=TR); inst(pro([[.14,0,-.75],[.14,0,-.45],[.14,0,-.15],[.17,0,.15],[.20,0,.42],[.18,0,.70]],[.09,.09,.09,.16,.16,.15],tb),par=TR); [inst(pro([[s*.42,.05,-.95],[s*.40,.05,-.70],[s*.38,.05,-.4],[s*.38,.05,-.1],[s*.40,.05,.18]],[.11,.09,.09,.10,.14],F_('cd3',(.74,.50,.24),coat=.3)),par=TR) for s in (-1,1)]
FLG=flag(2,(.98,.24,.18)); FLG.scale=(2.0,)*3; UP=inst(ball(F_('kcl',(.88,.60,.50),bump=.3,coat=.25),5,(5.4,2.0,1.6),b=.03),(0,1.0,7.0))
# ways for calcium, the enzyme and the messenger
ch=pro([[.13*math.cos(q),.13*math.sin(q),z] for q in np.arange(4)*np.pi/2+.4 for z in (-.55,-.35,-.12,.10)],[.10]*16,F_('cch',(.36,.62,.70),bump=.2,coat=.35)); XC=-.35; inst(ch,(XC,YF,ZM-.05)); ca=ball(glow('ca2',(.40,.95,.90),.6),2); CA=[(inst(ca),r.uniform(),r.normal(0,1,3)) for _ in range(46)]
CN=empty((XT+.55,YF-.1,.72)); inst(blob(F_('cna',(.30,.66,.42),bump=.35,coat=.35),11,.46,3,.62),par=CN); inst(blob(F_('cnb',(.60,.84,.50),bump=.35,coat=.35),6,.30,5,.6),(.50,-.05,.28),par=CN); lamp=inst(ball(glow('lmp',(.98,.92,.36),.8),3),(-.02,-.52,.05),par=CN)
nf=blob(F_('nft',(.92,.52,.20),bump=.35,coat=.35),9,.30,2,.62); ph=ball(glow('pho',(.98,.96,.70),.5),2); NF=[]
for i in range(4): e=empty(); inst(nf,par=e); P=[inst(ph,(.34*math.cos(q),-.18,.34*math.sin(q)),s=.075,par=e) for q in (.5,1.9,3.4,5.0)]; NF.append((e,P,38+34*i))
# nucleus, cut open, with two pieces of DNA
NC=A_([0,.6,-4.15]); nv,nf_=ico(5); SZ=A_([4.1,2.2,2.75]); V=nv*SZ*(1+.02*nz(nv,3,3))[:,None]; k=V[:,1]>-1.15; nm=F_('nuo',(.50,.30,.56),bump=.35,nscale=5,coat=.25); ni=F_('nui',(.20,.09,.24),bump=.3,nscale=3,rough=.7,coat=0); obj(V+NC,nf_[k[nf_].all(1)],nm); obj(V*.965+NC,nf_[k[nf_].all(1)][:,::-1],ni); an=np.linspace(0,2*np.pi,160); c_=math.sqrt(1-(1.15/2.2)**2); RIM=np.column_stack([4.03*c_*np.cos(an),0*an-1.15,2.70*c_*np.sin(an)])+NC; tube(RIM,.085,nm,10)
pore=tubed(np.column_stack([.17*np.cos(np.linspace(0,2*np.pi,20)),.17*np.sin(np.linspace(0,2*np.pi,20)),0*np.linspace(0,1,20)]),.06,F_('por',(.80,.62,.82),coat=.3),7); PO=[RIM[int(j/(2*np.pi)*159)] for j in (1.05,1.45,1.95,2.30)]; [inst(pore,p+[0,-.06,0],(0,0,0)) for p in PO]
g1=empty((-1.45,-.95,-2.95)); dna(2.7,.21,3.0,par=g1); g1.rotation_euler=(0,.08,0)
g2=empty((1.55,-.95,-2.95)); g2.rotation_euler=(0,-.05,0); [dna(1.5,.19,1.7,par=g2,fn=lambda P,s=s:np.column_stack([P[:,0]-.75,P[:,1],P[:,2]+s*(.34-.34*np.clip((P[:,0]+.75)/1.5,0,1)**2)])) for s in (-1,1)]; dna(1.5,.19,1.7,par=g2,fn=lambda P:P+A_([.80,0,0])); pol=[inst(blob(F_('pol',(.44,.62,.86),bump=.3,coat=.35),6,.20,4,.6),par=g2) for _ in (0,1)]
nb=[ball(glow('n%d'%i,c,.35),2) for i,c in enumerate(((.95,.55,.30),(.40,.75,.95),(.55,.90,.45),(.95,.85,.40)))]; NB=[(inst(nb[i%4]),r.uniform(),r.normal(0,1,3),i%2) for i in range(64)]
rn=tubed(np.column_stack([np.linspace(-.4,.4,40),.0*np.linspace(0,1,40),.08*np.sin(np.linspace(0,12,40))]),.035,F_('mrn',(.90,.30,.36),coat=.4),7); RN=[(inst(rn),i/5.) for i in range(5)]
il=beads([[0,0,0],[.09,0,.05],[-.08,0,.05],[0,.03,.12]],[.085,.075,.075,.07],glow('il2',(.98,.44,.72),.4),l=2); IL=[(inst(il),i/26.,r.normal(0,1,3)) for i in range(26)]
ra=F_('ira',(.52,.40,.80),bump=.3,coat=.35); RC=empty((XR,YF,ZM)); [inst(pro([[x,0,-.80],[x,0,-.50],[x,0,-.15],[x*1.1,0,.15],[x*1.3,0,.42],[x*1.1,0,.66]],[.10,.09,.09,.13,.15,.13],F_('irb%d'%i,c,bump=.3,coat=.35)),par=RC) for i,(x,c) in enumerate(((-.26,(.52,.40,.80)),(0,(.68,.56,.90)),(.26,(.42,.32,.66))))]; RIL=inst(il,(0,-.10,.74),s=1.35,par=RC)
sg=ball(glow('sg2',(.72,.48,1.),.7),2); SG=[(inst(sg),r.uniform(),r.normal(0,1,3)) for _ in range(34)]
if DG:
    TA=empty(); inst(blob(F_('fkb',(.86,.42,.36),bump=.35,coat=.35),8,.34,6,.6),par=TA); inst(beads([[0,-.36,0],[.12,-.36,.08],[-.10,-.36,.10],[.02,-.36,-.13]],[.10,.09,.09,.09],glow('tac',(1.,.94,.40),.6),l=2),par=TA); Yb=inst(igY(F_('bas',(.40,.80,.95),coat=.45),2.6)); mp=beads([[0,0,0],[.10,0,.03],[-.09,0,.05],[.03,0,-.10]],[.085,.075,.075,.075],F_('myc',(.26,.72,.62),coat=.4),l=2); MP=[(inst(mp),r.uniform(),r.normal(0,1,3)) for _ in range(16)]; pr_=beads([[0,0,0],[.09,0,.02],[.17,0,.07],[.25,0,.03]],[.055,.055,.055,.045],glow('ster',(.42,.92,.98),.4),l=2); PR=[(inst(pr_),A_([r.uniform(-3.4,3.4),YF-.2,r.uniform(-1.2,2.0)]),r.uniform(),r.uniform(0,6,3)) for _ in range(12)]
view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120; W=lambda x,y:.05*np.sin(x*1.1+a)+.03*np.sin(y*1.5-a); MB.go(lambda x,y:ZM+W(x,y)); w=lambda x:float(W(np.float64(x),np.float64(YF)))
    if not DG: tch=ss(f,6,34); t_on=ss(f,34,44); ni_=1.; il_on=lambda u:ss(f,112+20*u,120+20*u); rs=ss(f,142,152); rep=ss(f,160,172)
    else: tch=1.; t_on=1-ss(f,46,60); ni_=1-ss(f,50,70); il_on=lambda u:1-ss(f,64+30*u,74+30*u); rs=1-ss(f,96,112); rep=1-ss(f,150,185)
    z0=ZM+w(XT); put(TR,(XT,YF,z0),(0,.03*math.sin(a),0)); put(FLG,(XT,YF+.02,z0+.72+1.05+1.4*(1-tch)),(0,np.pi,0)); UP.location.z=7.0+1.0*(1-tch)
    for o,u,v in CA:
        g=((f-(36 if not DG else -90))/46.-u); q=g%1; on=1. if not DG else 1.; e=A_([CN.location.x+.15*v[0],YF-.55,CN.location.z+.25*v[2]]); s=A_([XC+.35*v[0],YF-.2,ZM+1.1]); m=A_([XC,YF-.15,ZM-.1]); p=s*(1-q/.35)+m*(q/.35) if q<.35 else m*(1-(q-.35)/.65)+e*((q-.35)/.65); put(o,p,s=.055*min(1,8*q,5*(1-q))*on+1e-4,hide=g<0)
    CN.rotation_euler=(0,.08*math.sin(a),0); lamp.scale=(max(.17*t_on*(1+.1*math.sin(f*.3)),.001),)*3
    for i,(e,P,t0) in enumerate(NF):
        T_=136.; at=A_([CN.location.x-.62,YF-.35,CN.location.z-.28]); wt=A_([-3.0,YF-.1,.55]); por=PO[2]+A_([0,-.15,0]); gn=A_([-1.45+.5*(i%3-1),-1.35,-2.72]); K=[wt,at,at,por+[0,0,.45],por-[0,0,.35],gn,gn]; U_=[0,.24,.36,.56,.64,.80,1.]; pos=lambda q:A_([np.interp(q,U_,[k_[j] for k_ in K]) for j in range(3)])
        if not DG: g=(f-t0)/T_; q=g%1 if g>0 else 0; p=pos(q); sc=min(1,12*q+.01)*(1-ss(q,.92,1)); sc=1. if (g<=0 and i==0) else sc
        else:
            f0=60.; q0=((f0+i*T_/4.)%T_)/T_; q=((f+i*T_/4.)%T_)/T_ if f<=f0 else q0; p=pos(q); sc=min(1,12*q+.01)*(1-ss(q,.92,1))
            if f>f0 and q0>.30: q=q0+(f-f0)/T_; p=pos(min(q,1)); sc=1-ss(q,.92,1)
            elif f>f0: k=ss(f,60,104); p=p*(1-k)+A_([-2.85+.55*i,YF-.3,-.35+.42*(i%2)])*k; sc=sc*(1-k)+k
        put(e,p,(0,q*5,0),max(sc,.001)); hide(e,sc<.01); [put(x_,s=.075*(1-ss(q,.27,.36))+1e-4) for x_ in P]
    for o,u in RN: g=((f-88)/80.-u) if not DG else (f/80.+u); q=g%1; on=1. if not DG else 1-ss(f,64+40*u,90+40*u); por=PO[1]; s=A_([-1.0,-1.35,-2.6]); e=A_([.15,YF-.3,.2]); p=s*(1-min(q/.45,1))+(por+[0,-.2,0])*min(q/.45,1) if q<.45 else (por+[0,-.2,0])*(1-(q-.45)/.55)+e*((q-.45)/.55); put(o,p,(0,.6*math.sin(q*6),0),s=min(1,6*q,6*(1-q))*on+1e-4,hide=g<0 or on<.02)
    for o,u,v in IL: g=((f-112)/70.-u*1.) if not DG else (f/70.+u); q=g%1; K=[A_([.25,YF-.3,.15]),A_([.55+.1*v[0],YF-.35,ZM-.5]),A_([.75+.2*v[0],YF-.4,ZM+1.0+.25*v[2]]),A_([XR,YF-.2,ZM+.85])]; p=A_([np.interp(q,[0,.4,.72,1],[k_[j] for k_ in K]) for j in range(3)]); on=il_on(u); put(o,p,v+f*.02,s=min(1,8*q,5*(1-q))*on+1e-4,hide=g<0 or on<.02)
    put(RC,(XR,YF,ZM+w(XR)),(0,.03*math.sin(a+1),0)); RIL.scale=(max(1.35*(rs if not DG else 1-ss(f,70,84)),.001),)*3
    for o,u,v in SG: g=((f-152)/50.-u) if not DG else (f/50.+u); q=g%1; por=PO[0]; K=[A_([XR,YF-.2,ZM-.8]),por+A_([0,-.1,.1]),A_([1.55+.4*v[0],-1.4,-2.8])]; p=A_([np.interp(q,[0,.7,1],[k_[j] for k_ in K]) for j in range(3)]); on=1. if not DG else 1-ss(f,96,112); put(o,p+A_([.12*v[0],0,.1*v[2]]),s=.05*min(1,8*q,5*(1-q))*on+1e-4,hide=g<0 or on<.02)
    mv=((f-164)/66. if not DG else min(f,165)/165.*.5+.2); mv=min(max(mv,0),1) if not DG else mv; x=-.95+1.2*mv
    for s_,o in zip((-1,1),pol): put(o,(x,-.18,s_*(.34-.34*np.clip((x+1.5)/1.5,0,1)**2)),(0,f*.05*rep,0),s=max(rep if not DG else 1,.001))
    for o,u,v,lo in NB: g=((f-150)/36.-u) if not DG else f/36.+u; q=g%1; on=1. if not DG else 1-ss(f,110+40*u,130+40*u); e=A_([1.55+x,-1.2,-2.95+(.3 if lo else -.3)]); st=e+A_([.9*v[0],-.3,.7*v[2]]); put(o,st*(1-q)+e*q,s=.055*min(1,8*q,5*(1-q))*on+1e-4,hide=g<0 or on<.02)
    if DG:
        k=ss(f,14,52); put(TA,A_([-4.6,YF-.6,2.0])*(1-k)+A_([CN.location.x+.12,YF-.62,CN.location.z+.05])*k,(0,1.5*(1-k)+.05*math.sin(a),0),1.05)
        k=ss(f,66,104); put(Yb,A_([4.6,YF-.3,5.2])*(1-k)+A_([XR,YF-.18,ZM+w(XR)+1.12])*k,(0,np.pi-1.2*(1-k),0))
        for o,u,v in MP: k=ss(f,100+22*u,136+22*u); e=A_([1.55+x+.75*v[0]*.6,-1.45,-2.95+.55*v[2]*.7]); put(o,A_([4.4,-1.6,-.4+v[2]*.3])*(1-k)+e*k,v+f*.01,s=1.15*min(1,8*k)+1e-4,hide=k<=0)
        for o,p,u,rt in PR: k=ss(f,150+30*u,190+30*u); put(o,p+A_([-.0,0,1.8*(1-k)]),rt+f*.01,s=1.1*k+1e-4,hide=k<=0)
