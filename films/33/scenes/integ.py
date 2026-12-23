# integrase cuts our DNA and pastes the viral DNA in. 0..160. DRUG=1: the drug blocks integrase, viral DNA stays out
exec(open(HERE+'/lib.py').read()); DR=bool(os.environ.get('DRUG')); r=R3(5); m1,m2=F_('h1',(.62,.60,.66)),F_('h2',(.80,.74,.66)); v1,v2=glow('v1',(.78,.10,.24),.12),F_('v2',(.96,.60,.26))
H1,H2,VD=empty(),empty(),empty(); dna(6.4,.36,5,m1,m2,par=H1,fn=lambda P:P+[-3.2,0,0]); dna(6.4,.36,5,m1,m2,par=H2,fn=lambda P:P+[3.2,0,0]); dna(3.0,.36,3,v1,v2,par=VD)
hs=F_('his',(.66,.52,.72),bump=.3,nscale=4,coat=.25); BG=[]
for i in range(9): x,z=-6+1.6*i+r.normal(0,.2),(3.6 if i%2 else -3.8)+r.normal(0,.4); inst(ball(hs,4,(.62,.62,.46),b=.08),(x,2.6,z),r.uniform(0,6,3)); u=np.linspace(0,1,60); tube(np.column_stack([x+.72*np.cos(u*11),2.6+.72*np.sin(u*11),z-.35+.7*u]),.10,m1 if i%2 else m2,8)
IA,IB=[inst(beads(R3(k).normal(0,.42,(20,3))*A_([.8,.9,1.05]),R3(k).uniform(.26,.40,20),IN())) for k in (3,4)]; dg=blob(glow('insti',(.20,.78,.95),.6),6,.24,2); D=[inst(dg) for _ in range(2)]; view=std((.5,-12.2,1.9),(0,0,.1)); nb=[(inst(ball(F_('nuc_',(.72,.62,.80),coat=.2),2,(.05,)*3)),A_([r.uniform(-4,4),r.uniform(-1.5,2),r.uniform(-5,5)]),r.uniform(0,6,3)) for _ in range(40)]
def frame(f):
    a=ss(f,0,46); cut_=0 if DR else ss(f,58,84); jo=0 if DR else ss(f,84,128); L=1.62*cut_*1.0; sp=.35*math.sin(f*.03); put(H1,(-L,0,-.2),(f*.012,0,0)); put(H2,(L,0,-.2),(f*.012,0,0)); z=4.6*(1-a)+1.55-1.75*jo; wob=.12*math.sin(f*.1) if DR else 0; put(VD,(wob,-.05,z),(f*.012,0,.9*(1-a)+.0))
    le=ss(f,134,158) if not DR else ss(f,100,150); 
    for s_,o in ((-1,IA),(1,IB)): put(o,(s_*(1.45+(.0))+s_*2.*le+wob,.25,z*(1-.0)-.10-.35*(1-jo)*a+1.6*le),(0,s_*.25*math.sin(f*.12),0))
    for s_,o in ((-1,D[0]),(1,D[1])): k=ss(f,34,58); put(o,A_([s_*3.4,-1.6,4.2])*(1-k)+A_([s_*1.35+wob,-.85,z-.45])*k,(f*.03,0,0),hide=not DR)
    for o,p,ph in nb: put(o,p+.2*np.sin(f*.04+ph))
