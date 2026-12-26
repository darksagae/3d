# a neutrophil grows up (0-112): granules appear, the nucleus bends from round to bean, horseshoe and lobes; then it squeezes through the wall into the stream (112-200)
exec(open(HERE+'/lib.py').read()); r=R3(14); ZV=-1.55; RS=1.0
TV=Tube(x=(-6.4,6.4),y=-.1,z=ZV,wall=.10,m=F_('si',(.74,.30,.30),bump=.3,nscale=4),m2=F_('so',(.80,.52,.46),bump=.3,nscale=4),n=7,Rc=.34,seed=3,sp=1.6,q=.85); closeloop(TV)
PR=[proto(blast(1,1)),proto(eryth(0)),proto(eryth(1)),proto(eryth(2)),proto(myelo()),proto(neutrophil(1,2,l=4)),proto(lymphocyte(1,3,l=4))]
P,ks=pack(210,r.uniform(.42,.52,210),(-4.6,4.6),(-.5,7.5),16,lambda P,R:np.column_stack([0*R,np.clip(ZV+RS+.12+R-P[:,1],0,None)])*.7); [clone(PR[r.choice(7,p=[.1,.15,.15,.12,.28,.12,.08])],(P[i,0]*1.15,3.2,P[i,1]),(0,r.uniform(0,6),0),.46) for i in ks]
P2,k2=pack(60,r.uniform(.42,.52,60),(-4.6,4.6),(-8.,-2.7),17,lambda P,R:np.column_stack([0*R,-np.clip(P[:,1]+R-(ZV-RS-.12),0,None)])*.7); [clone(PR[r.integers(7)],(P2[i,0],.5,P2[i,1]),(0,r.uniform(0,6),0),.46) for i in k2]
MT=[F_('wmem',(.5,.5,.5),bump=.3),F_('wcyt',(.5,.5,.5),rough=.55,coat=.1)]; RP=[[n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements for m in MT]; KC=[((.44,.46,.72),(.78,.60,.66)),((.58,.62,.88),(.92,.76,.78))]
HC=Cell(1.,9,mem=MT[0],cyt=MT[1],nuc=(),gran=((F_('ng',(.70,.34,.46)),90,.026,.050),),rough=.035,l=5); NN=130; NO=obj(np.zeros((NN*21,3)),grid(NN,21),F_('nw',(.32,.12,.36),bump=.4,nscale=4)); NO.parent=HC.e
def nucleus(m):   # m 0 round, 1 bean, 2 horseshoe, 3 lobes
    h=np.interp(m,[0,1,2,3],[.62,.66,.98,1.12]); r0=np.interp(m,[0,1,2,3],[.62,.44,.27,.26]); ph=np.interp(m,[0,1,2,3],[.001,1.3,3.9,4.4]); lb=np.clip(m-2,0,1); t=np.linspace(-1,1,NN); rad=r0*np.sqrt(np.clip(1-np.abs(t)**(2+4*min(1,m)),0,1)); rad=rad*(1-.66*lb*np.exp(-(np.minimum(np.abs(np.abs(t)-.52),np.abs(t))/.075)**2)); a=t*ph/2; rho=2*h/ph; C=np.column_stack([rho*np.sin(a),0*t,rho*(1-np.cos(a))]); C[:,2]-=C[:,2].mean()-.02; T=np.column_stack([np.cos(a),0*t,np.sin(a)]); N=np.column_stack([-np.sin(a),0*t,np.cos(a)]); th=np.arange(21)/20*2*np.pi; V=C[:,None]+rad[:,None,None]*(np.cos(th)[None,:,None]*N[:,None]+np.sin(th)[None,:,None]*A_([0,1,0])[None,None]); V=V.reshape(-1,3); V[:,1]=V[:,1]*.8-.33; return V
G0=[(g[0],g[1],g[2],g[3]) for g in HC.G]; S=A_([-.55,-.35,1.25]); fog(2.2,.45); view=std((.7,-11.8,1.5),(.05,0,.15),fs=1.3)
READY=[clone(PR[5],s=.62) for _ in range(2)]
def frame(f):
    TV.set(lambda x:RS+0*x,f,T=20,v=1.); k=ss(f,8,100)
    for E_,(a,b) in zip(RP,KC): c=A_(a)*(1-k)+A_(b)*k; E_[0].color=[*(c*.82),1]; E_[1].color=[*c,1]
    m=np.interp(f,[6,40,72,108],[0,1,2,3]); R=np.interp(f,[0,20,100,112],[1.18,1.22,.98,.96]); g=ss(f,116,172); z=S[2]*(1-g)+(ZV+.15)*g; dt=max(0,f-160); X=S[0]+.35*g+.055*np.interp(dt,[0,25,400],[0,12.5,387.5]); gz=ZV+RS+.05
    def fn(V):
        V=V*R; Z=V[:,2]+z; k_=np.exp(-((Z-gz)/.42)**2)*min(1,5*g)*min(1,5*(1-g)) if 0<g<1 else 0*Z; W=V.copy(); W[:,0]*=1-.66*k_; W[:,1]*=1-.40*k_; W[:,2]*=1+.12*k_.max(); return W
    HC.deform(fn); setv(NO,fn(nucleus(m)))
    for i,(o,p,s_,u) in enumerate(G0): q=ss(f,4+44*u,30+50*u); o.scale=(s_*R*q+1e-4,)*3; o.hide_render=bool((((nucleus(m)[::5,[0,2]]-p[[0,2]])**2).sum(1)<.012).any())
    put(HC.e,(X,S[1]-.45*math.sin(np.pi*g),z+.025*math.sin(f*.1)*(1-g)))
    for i,e in enumerate(READY): x=-3.6-2.4*i+.055*(f-62); put(e,(x,-.55,ZV+(.18 if i else -.22)),(0,f*.015,0))
