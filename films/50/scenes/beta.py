# a beta cell cut open. 0-30 rest, 30-150 a meal: glucose in, potassium channel shuts, calcium in, insulin out. 150-240: calm again, then the tablet shuts the channel with little sugar
exec(open(HERE+'/lib.py').read()); r=R3(4); R=3.1; cz=-.35
C=Cell(R,5,mem=F_('bm',(.40,.52,.80),bump=.35,nscale=3),cyt=F_('bc',(.60,.72,.92),rough=.55,bump=.2,coat=.1),nuc=((-.18,-.52,.34,.30,.2),),gran=(),rough=.035); C.at((0,0,cz)); YF=C.cut-.10
hal=see('hal',(.92,.95,1.),.30,rough=.2,coat=.3); hb=ball(hal,3,(.19,)*3); G=[]
th=r.uniform(0,2*np.pi,400); q=r.uniform(.15,.90,400)**.5; PG=[]
for a,b in zip(th,q):
    p=A_([b*R*.88*math.cos(a),b*R*.88*math.sin(a)])
    if np.hypot(p[0]+.55,p[1]+1.6)<1.30 or (p[0]<-1.2 and p[1]>.7) or any(np.hypot(*(p-k))<.42 for k in PG): continue
    PG.append(p)
for p in PG: e=empty(); inst(hb,par=e); inst(insd(.085),par=e); G.append((e,p,r.uniform(0,6,3)))
mi=F_('mit',(.72,.30,.22),bump=.4); MT=[inst(ball(mi,4,(.42,.2,.22),b=.05,fr=7,seed=i),(x,YF-.05,z+cz),(0,a,0)) for i,(x,z,a) in enumerate(((-1.35,1.35,.5),(-1.9,.75,1.1),(1.0,-1.7,-.3)))]
def wall_(a,dr=0): return A_([(R+dr)*math.cos(a),YF-.02,(R+dr)*math.sin(a)+cz])
def chan(a,m,s=1.): e=empty(wall_(a)); e.rotation_euler=(0,-a+np.pi/2,0); L=[inst(beads([[k*.20,0,.24],[k*.24,-.05,0],[k*.18,0,-.24]],[.15,.17,.15],m),s=s,par=e) for k in (-1,1)]; return e,L
gl,_g=chan(2.25,F_('glt',(.30,.62,.40),coat=.35)); kch,KL=chan(1.45,F_('kch',(.58,.30,.72),coat=.35)); cch,CL=chan(.80,F_('cach',(.20,.44,.72),coat=.35))
gm=glucd(.05); GL=[(inst(gm),r.uniform(),r.normal(0,1,3)) for _ in range(34)]; GO=[(inst(gm),A_([r.uniform(-3.3,1.),r.uniform(-1.4,-.9),r.uniform(3.2,5.3)]),r.uniform(0,6,3)) for _ in range(46)]
kb=ball(F_('kio',(.66,.38,.86),rough=.3,coat=.4,mottled=.05),3,(.10,)*3); KI=[(inst(kb),r.uniform(),r.normal(0,1,3)) for _ in range(12)]; cb=ball(glow('cai',(.40,.95,.80),.5),2,(.075,)*3); CA=[(inst(cb),r.uniform(),r.normal(0,1,3)) for _ in range(40)]; at=blob(glow('atp',(.98,.40,.14),.7),4,.10,3); AT=[(inst(at),r.uniform(),r.normal(0,1,3)) for _ in range(9)]
tb=blob(F_('tab',(.90,.16,.42),coat=.4),5,.16,4); TB=inst(tb); cap=tube(np.column_stack([np.linspace(-6,6,40),0*np.linspace(0,1,40)+1.2,-4.5+.12*np.sin(np.linspace(0,8,40))]),.75,see('capw',(.86,.30,.26),.26,coat=.4),20); rb=Drift(9,(-6,6),(1.,1.4),(-4.7,-4.3),.36,.06,3)
rel=sorted(range(len(G)),key=lambda i:-np.hypot(*(G[i][1]*[.6,1]-[1.4,-1.2]))*0+np.hypot(*(G[i][1]-[1.9,-1.6]))); A1,A2=rel[:9],rel[9:18]
view=std((.5,-13.2,1.2),(.05,0,.15),fs=3.)
Kshut=lambda f:ss(f,62,76)*(1-ss(f,146,162))+ss(f,186,196); Cop=lambda f:ss(f,78,90)*(1-ss(f,146,160))+ss(f,200,210); meal=lambda f:.12+.88*ss(f,18,40)*(1-ss(f,120,160))
def frame(f):
    ks,co,m=Kshut(f),Cop(f),meal(f); C.deform(lambda V:V*(1+.004*math.sin(f*.15)))
    for i,o in enumerate(KL): o.location=((-1)**(i+1)*.06*(1-ks)*1.6-(-1)**(i+1)*.10*ks,0,0)
    for i,o in enumerate(CL): o.location=((-1)**(i+1)*(.10*co-.09*(1-co)),0,0)
    for i,(o,p,ph) in enumerate(GO): put(o,p+.15*np.sin(f*.07+ph),ph+f*.03,s=max(1e-3,min(1,m*len(GO)-i)))
    w=wall_(2.25)
    for i,(o,u,v) in enumerate(GL):   # through the gate, to a mitochondrion
        k=(f/60.+u)%1; b=f-60*k; on=meal(b)>u*.0+(i/34.)*.95; a=w+A_([-.9+.3*v[0]*.4,-.35,1.3]); q=ss(k,0,.4); z=ss(k,.4,.95); t_=A_([-1.55,YF-.25,1.1+cz]); p=a*(1-q)+w*q+A_([0,-.16,0]) if k<.4 else w*(1-z)+(t_+.12*v)*z+A_([0,-.16,0]); put(o,p,v+f*.05,s=1-ss(k,.9,1)+1e-3,hide=not on)
    for i,(o,u,v) in enumerate(AT): k=(f/44.+u)%1; b=f-44*k; on=36<b<118; a=A_([-1.4,YF-.25,1.2+cz]); t_=wall_(1.45,-.42); put(o,a*(1-k)+t_*k+A_([.1*v[0],-.12,.15*v[2]*math.sin(np.pi*k)]),v,s=1-ss(k,.9,1)+1e-3,hide=not on)
    for o,u,v in KI: k=(f/50.+u)%1; b=f-50*k; on=Kshut(b+14)<.25 and (k<.35 or Kshut(f)<.35); d=-1.1+2.1*k; p=wall_(1.45,d); put(o,p+A_([.28*v[0]*abs(d),-.12,.1*v[2]*abs(d)]),hide=not on)
    for i,(o,u,v) in enumerate(CA): k=(f/46.+u)%1; b=f-46*k; on=Cop(b)>.6; d=1.1-2.9*k; p=wall_(.80,d); put(o,p+A_([.45*v[0]*abs(d)*.6,-.12,.45*v[2]*abs(d)*.6]),s=1-ss(k,.85,1)+1e-3,hide=not on)
    for i,(e,p,ph) in enumerate(G):
        t0=98+A1.index(i)*4 if i in A1 else 208+A2.index(i)*2.2 if i in A2 else None; b=A_([p[0]+.03*math.sin(f*.11+ph[0]),YF-.10,p[1]+cz+.03*math.cos(f*.1+ph[1])])
        if t0 is None: put(e,b,ph); continue
        a=math.atan2(-2.0-.10*((i*7)%5),.4+.45*((i*3)%6)); u=ss(f,t0-14,t0+6); g_=wall_(a,-.10); x=b*(1-u)+g_*u; v=ss(f,t0+6,t0+34); out=A_([g_[0]*1.05+.5*math.sin(ph[0]),.55,-4.35+.3*math.sin(ph[1])]); x=x*(1-v)+out*v+A_([0,-.35*math.sin(np.pi*v),0]); z=ss(f,t0+30,t0+44); x=x+A_([3.4*z,0,0]); put(e,x,ph+f*.02,s=1.0); e.children[0].hide_render=v>.03; hide(e.children[1],f>t0+46)
    u=ss(f,166,186); w=wall_(1.45,.34); put(TB,A_([3.4,-1.6,4.9])*(1-u)+w*u+A_([.0,-.18,0]),(f*.04*(1-u),0,0),hide=f<164)
