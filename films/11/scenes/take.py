# a young red cell takes iron (0-200): transferrin docks (0-40), is swallowed, gives its iron to the mitochondria, the empty carrier goes back; haem is made and the cell turns red.
# MODE=low: most carriers are empty, the cell stays small and pale. MODE=ring: iron is not built in, it piles up in the mitochondria around the nucleus
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','norm'); r=R3(6); R0=2.15; S=A_([.1,.1,.75])
MT=[F_('tmem',(.5,.5,.5),bump=.2),F_('tcyt',(.5,.5,.5),rough=.5,coat=.1)]; RP=[[n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements for m in MT]; c0=[(.40,.40,.62),(.56,.54,.76)]; c1={'norm':[(.60,.07,.06),(.70,.13,.11)],'low':[(.66,.46,.50),(.84,.70,.72)],'ring':[(.64,.44,.52),(.80,.64,.70)]}[MD]
HC=Cell(1.,3,mem=MT[0],cyt=MT[1],nuc=((.02,.0,.40,.38,.2),),rough=.025,nucm=F_('tnu',(.30,.11,.36),bump=.4,nscale=4,mottled=.3),l=5)
mi=F_('mit',(.78,.42,.26),bump=.4,nscale=9,coat=.2); NM=9; MA=[2*np.pi*(k+.3)/NM for k in range(NM)]; MP=[A_([1.22*math.cos(a),-.74,1.17*math.sin(a)]) for a in MA]; MM=[inst(ball(mi,4,(.34,.16,.17),b=.06,fr=7,seed=k),par=None) for k in range(NM)]
rc=F_('trr',(.26,.42,.72),bump=.3,nscale=6,coat=.35); RB=beads([[0,0,-.08],[0,0,.10],[-.10,0,.26],[.10,0,.26]],[.07,.075,.10,.10],rc,l=2); NR=18; RA=[2*np.pi*(k+.5)/NR for k in range(NR)]; RO=[inst(RB) for _ in RA]
TR=transf(.27); PK=POCK(.27); fe=FE(.075); hm=haem(.17); bl=ball(glow('prus',(.05,.16,.62),.12),2,(.062,)*3); ves=see('ves',(.86,.80,.90),.32); VB=ball(ves,4)
NC=20; EV=[]
for i in range(NC):
    k=int((i*7)%NR); t0=-26+i*9.4; full=(MD!='low') or i%5==0; a=RA[k]; m=int(np.argmin([abs(math.remainder(a+ (.35 if i%2 else -.35)-q,2*np.pi)) for q in MA])); EV.append((inst(TR),inst(VB,s=1e-3),[inst(fe) for _ in range(2)] if full else [],[inst(hm,s=1e-3) for _ in range(3)] if (full and MD!='ring') else [],[inst(bl,s=1e-3) for _ in range(9)] if MD=='ring' else [],k,t0,a,m,r.normal(0,1,3),r.uniform(0,6,3),[r.normal(0,1,3) for _ in range(9)]))
P,ks=pack(170,r.uniform(.44,.54,170),(-5.4,5.4),(-8,8),6,it=200); PR=[proto(blast(1,1)),proto(eryth(0)),proto(eryth(1)),proto(eryth(2)),proto(myelo())]; [clone(PR[r.integers(5)],(P[i,0],5.4,P[i,1]),(0,r.uniform(0,6),0),.5) for i in ks]
fog(4.4,.62); view=std((.7,-11.8,1.6),(.05,0,.45),fs=.8)
def frame(f):
    w=ss(f,34,190); 
    for E_,a,b in zip(RP,c0,c1): c=A_(a)*(1-w)+A_(b)*w; E_[0].color=[*(c*.82),1]; E_[1].color=[*c,1]
    R=R0*(1-(.10 if MD!='low' else .30)*ss(f,60,200)); q0=R/R0; fn=lambda V:V*R*A_([1+.012*math.sin(f*.07),1,1-.012*math.sin(f*.07)]); HC.deform(fn); put(HC.e,S)
    for o,p,a in zip(MM,MP,MA): sw=1+.10*w*(MD=='ring'); put(o,S+p*A_([q0,q0,q0])+A_([0,0,.02*math.sin(f*.1+a)]),(0,-a+np.pi/2,0),(sw,)*3)
    for o,a in zip(RO,RA): d=A_([math.cos(a),0,math.sin(a)]); put(o,S+d*R*1.02+A_([0,-.35*R*.95,0]),(0,np.pi/2-a,0))
    for tr,vb,fs_,hs,bs,k,t0,a,m,v,rt,vv in EV:
        d=f-t0; dr=A_([math.cos(a),0,math.sin(a)]); y=A_([0,-.35*R*.95-.05,0]); dock=S+dr*(R*1.02+.42)+y; far=S+dr*(R+4.2)+A_([1.2*v[0],-.8,.6*v[1]]); inn=S+dr*R*.72+A_([0,-.92,0]); mp=S+MP[m]*q0+A_([0,-.22,0])
        ro=A_([0,np.pi/2-a,0])
        if d<0: p=far+(dock-far)*0; rr=rt
        elif d<40: u=ST(d/40.); p=far*(1-u)+dock*u; rr=rt*(1-u)+ro*u
        elif d<72: u=ST((d-40)/32.); p=dock*(1-u)+inn*u; rr=ro
        elif d<94: p=inn; rr=ro
        elif d<122: u=ST((d-94)/28.); p=inn*(1-u)+dock*u; rr=ro
        else: u=cl((d-122)/40.); u=u*u; p=dock*(1-u)+(far+A_([2*v[2],0,0]))*u; rr=ro*(1-u)+rt*u
        off=d<-4 or d>166; put(tr,p,rr,hide=off); sv=ss(d,44,58)*(1-ss(d,104,118)); put(vb,p,s=.50*sv+1e-3,hide=sv<.02)
        RR=rot(rr)
        for j,q in enumerate(fs_):
            pk=p+RR@PK[j]; u=ST(cl((d-76-6*j)/26.)); put(q,pk*(1-u)+(mp+A_([.10*(j-.5),0,0]))*u,s=1-ss(d,102+6*j,112+6*j)+1e-3,hide=off or d>120)
        for j,h in enumerate(hs):   # new haem leaves the mitochondrion and spreads in the cell
            e_=d-108-7*j; u=1-math.exp(-max(0,e_)/22.); g=vv[j]; an=a+.5*g[0]; rad=R*(.50+.38*((j*.37+k*.21)%1)); put(h,mp*(1-u)+(S+A_([math.cos(an)*rad,-.86,math.sin(an)*rad]))*u,rt*.3+A_([0,f*.02,0]),s=min(1,max(0,e_)/10.)+1e-3,hide=e_<=0)
        for j,b in enumerate(bs):
            e_=d-100-3*j; g=vv[j]; put(b,mp+A_([.26*g[0]*.7*math.cos(MA[m]-np.pi/2)-.10*g[1]*math.sin(MA[m]-np.pi/2),-.02-.04*abs(g[2]),.26*g[0]*.7*math.sin(MA[m]-np.pi/2)+.10*g[1]*math.cos(MA[m]-np.pi/2)]),s=min(1,max(0,e_)/12.)+1e-3,hide=e_<=0)
