# scar remodelling: thin fibres in every direction are cut away and replaced by thick fibres along the line of pull; fibroblasts lay them. 0..200
r=R3(7); view=std((.5,-13.0,1.0),(0,0,0)); m3=F_('c3',(.82,.58,.62),rough=.5,bump=.2,mottled=.15,coat=.1); m1=F_('c1',(.93,.77,.62),rough=.45,bump=.55,nscale=7,mottled=.2,coat=.15); T=[]; t=np.linspace(-1,1,36)
for i in range(170): a=r.uniform(0,np.pi); L=r.uniform(1.6,3.6); c=A_([r.uniform(-4,4),r.uniform(-.7,2.6),r.uniform(-5.6,5.6)]); d=A_([math.cos(a),r.normal(0,.15),math.sin(a)]); n=A_([-d[2],0,d[0]]); P=t[:,None]*d*L+n*(.22*np.sin(t*r.uniform(2,5)+r.uniform(0,6)))[:,None]; T.append((tube(P-0,r.uniform(.020,.040),m3,7),c,r.uniform(),a))
K=[]
for i in range(74): z=r.uniform(-5.9,5.9); y=r.uniform(-.2,3.2); X=np.linspace(-8,8,70); P=np.column_stack([X,y+.10*np.sin(X*.8+i),z+.16*np.sin(X*1.0+r.uniform(0,.8))]); K.append((P,r.uniform(.07,.15),r.uniform(),1 if i%2 else -1,[None]))
fb=F_('fbl',(.74,.42,.46),bump=.3); FI=[]
for x,z,sd in ((-1.2,2.6,1),(1.4,-.2,-1),(-1.0,-3.1,1),(1.9,4.7,-1)): e=empty(); inst(tubedr(np.column_stack([t*2.2,0*t,.10*np.sin(t*4)]),.02+.30*(1-t**2)**1.5,fb,14),par=e); inst(ball(F_('nu',(.34,.12,.30)),3,(.42,.2,.17)),(0,-.18,0),par=e); FI.append((e,x,z,sd))
mp=blob(F_('mmp',(.38,.60,.56),bump=.3,coat=.3),8,.20,5,l=3); MM=[(inst(mp),r.uniform(0,6,3),r.uniform(),r.uniform(-3.2,3.2),r.uniform(-5,5)) for _ in range(26)]
def frame(f):
    for o,c,u,a in T:      # a thin fibre is cut and shrinks, some stay
        k=1-ss(f,24+110*u,58+110*u) if u<.86 else 1.; al=ss(f,40,190); turn=0 if u<.86 else -(a if a<np.pi/2 else a-np.pi)*al*.9; put(o,c,(0,-turn,0),s=(max(k,1e-3)),hide=k<=.01)
    for P,R,u,sd,h in K:
        if h[0]: bpy.data.objects.remove(h[0]); h[0]=None
        g=ss(f,30+95*u,92+95*u)
        if g>.02: n=max(4,int(70*g)); Q=P[:n] if sd>0 else P[::-1][:n]; e=np.clip((n-1-np.arange(n))/6.,0,1)**.5 if g<1 else np.ones(n); h[0]=inst(tubedr(Q,R*(.35+.65*ss(f,60+95*u,150+50*u))*np.maximum(e,.05),m1,10))
    for i,(e,x,z,sd) in enumerate(FI): put(e,(x+sd*(-1.3+2.6*f/200.),-.75,z+.08*math.sin(f*.06+i)),(0,(.5-.45*ss(f,30,150))*(1 if i%2 else -1),0),s=(1+.06*math.sin(f*.12+i),1,1))
    for o,rt,u,x,z in MM: q=f*.02+u*6; k=ss(f,6+10*u,24+10*u)*(1-ss(f,160+20*u,190+10*u)); put(o,(x+.6*math.sin(q),-.95,z+.6*math.cos(q*.8)),rt+f*.03,s=k*.85+1e-3,hide=k<=0)
