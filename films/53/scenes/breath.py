# real brain, brainstem, airway and lungs. The rhythm centre fires, the lungs fill. Brake pressed: slower, shallower, long pauses. 0-240. MODE=fine 0-120: steady loop
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE',''); C0=A_([0,-95,1385.]); K=1/52.; W3=lambda P:(A_(P,float)-C0)*K*A_([1,1,1]); BR=organ('brain'); LU=organ('lungs')
bm=vmat('brv',rough=.40,bump=.16,ns=3,coat=.4,mott=.10); LG=[]; ang=math.radians(0)
for k,(V,F) in BR.items():
    if k=='wm': continue
    st=k in('pons','med','mid'); c=np.tile(A_([.82,.54,.48]) if not st else A_([.90,.72,.58]),(len(V),1))*(1+.05*nz(V,.2,3))[:,None]; o=cmesh(k,W3(V),F,c,bm)
lm=vmat('luv',rough=.45,bump=.25,ns=9,coat=.3,mott=.16); 
for k,(V,F) in LU.items():
    if k in('tra','bro'): inst(data(W3(V),F,F_('air_',(.88,.76,.66),bump=.2,nscale=6))); continue
    c=np.tile(A_([.84,.52,.48]),(len(V),1))*(1+.10*nz(V,.10,4))[:,None]; LG.append((cmesh(k,W3(V),F,c,lm),W3(V),c))
med=BR['med'][0]; mc=A_([0,med[:,1].min()-1.0,1494.]); s_=ball(glow('spk',(1.,.70,.22),3.),3); P0=[inst(s_,W3(mc+A_([dx,0,dz])),s=.05) for dx,dz in ((-4,6),(4,6),(-4,-4),(4,-4),(0,1))]
inst(tubedr(W3(_PI([0,.5,1],A_([[0,-76,1482],[0,-68,1440],[0,-58,1370]]))(np.linspace(0,1,40))),6.5*K*np.linspace(1,.92,40),F_('cord',(.90,.76,.62),bump=.1),14)); nm=F_('phr',(.93,.84,.55),coat=.4); NV=[]
for sg in (1,-1): P=_PI(np.linspace(0,1,6),A_([[sg*4,-70,1428],[sg*15,-80,1420],[sg*25,-105,1390],[sg*30,-150,1330],[sg*31,-172,1250],[sg*46,-168,1165]]))(np.linspace(0,1,120)); inst(tubedr(W3(P),.030,nm,8)); NV.append((W3(P),[inst(s_,s=.06) for _ in range(3)]))
dm=F_('dia',(.62,.20,.16),bump=.4,nscale=9,coat=.3); X_,Y_=np.meshgrid(np.linspace(-1,1,70),np.linspace(0,1,40),indexing='ij'); dome=lambda d:np.stack([X_*132,-22-Y_*168,1118+(30-26*d)*np.clip(1-np.abs(np.abs(X_)-.48)**2*3.2,0,1)*np.clip(1-((Y_-.45)/.75)**2,0,1)-26],-1).reshape(-1,3); DI=obj(W3(dome(0)),(lambda G,V:G[((V[G][:,:,0]/2.52)**2+((V[G][:,:,1]+.20)/1.72)**2<1).all(1)])(grid(70,40),W3(dome(0))),dm)
o2=O2(.052); q=R3(3); AIR=[(inst(o2),q.uniform(),q.normal(0,1,3),q.integers(2)) for _ in range(70)]
c_=kit.camera(46); world(bg=(.030,.012,.016)); c_.data.dof.use_dof=False; cyc.area('k',(-5,-13,8),(0,0,0),6,2300,(1,.95,.9)); cyc.area('f',(8,-12,-4),(0,0,0),8,1000,(.9,.92,1)); cyc.area('r',(5,8,9),(0,0,0),5,1500,(1,.68,.56)); kit.look(c_,(3.0,-18.4,.4),(0,0,-1.35),(0,0,1))
# breaths: start frame, length, depth
BT=[(i*40,40,1.) for i in range(-1,5)] if MD else [(-40,40,1.),(0,40,1.),(40,44,.9),(92,46,.55),(162,44,.30)]
def vol(f): return max([0]+[d*float(np.sin(np.pi*np.clip((f-a)/n,0,1))**2) for a,n,d in BT])
def frame(f):
    v=vol(f); 
    for o,V,c in LG: cx=V[:,0].mean()*.35; setv(o,A_([cx,V[:,1].mean(),V[:,2].max()])+(V-A_([cx,V[:,1].mean(),V[:,2].max()]))*A_([1+.075*v,1+.10*v,1+.085*v]))
    setv(DI,W3(dome(v)))
    for a,n,d in BT:
        pass
    fire=max([0]+[d*ss(f,a-3,a+2)*(1-ss(f,a+n*.34,a+n*.52)) for a,n,d in BT]); [put(o,s=.035+.075*fire*(.8+.2*math.sin(f*1.3+i))) for i,o in enumerate(P0)]
    for P,S_ in NV:
        for j,o in enumerate(S_):
            h=True
            for a,n,d in BT:
                u=(f-a-3-4*j)/16.
                if 0<=u<=1: put(o,P[int(u*119)]+A_([0,-.03,0]),s=.055*(.5+.5*d)*math.sin(np.pi*u)**.6+1e-4); h=False
            put(o,hide=h)
    for i,(o,u,w,sd) in enumerate(AIR):   # air: in from the mouth side, down the trachea, back out
        # position along the path follows the breathed volume, so it stops when breathing stops
        s=np.clip(v*1.15-.75*u,0,1) if v>0 else 0; top=A_([.16*w[0]*(.4+u),-1.75-1.3*u-.15*abs(w[1]),1.32+.22*w[2]*(.3+u)]); K_=[(0,*top),(.12,.04*w[0],-1.0,1.15),(.28,.03*w[0],-.62,.60),(.6,.03*w[0],.02-.25,-1.05),(.8,(.55 if sd else -.55)+.1*w[0],-.55,-1.8),(1,(1.35 if sd else -1.35)+.28*w[0],-1.45,-2.9+.5*w[2])]; K_=A_(K_); put(o,_PI(K_[:,0],K_[:,1:])(s)+.03*A_([math.sin(f*2*np.pi/40+i),0,math.cos(f*2*np.pi/40+i)]),(f*2*np.pi/60+i,i,0))
