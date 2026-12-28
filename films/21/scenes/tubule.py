# a kidney tubule cut across. The blood slows, some cells die, fall in and block the channel; blood returns, the plug leaves, survivors spread, divide and cover the floor. 0..240
r=R3(12); view=std((1.6,-13.8,2.6),(0,0,.15),fs=2.); N=12; RO=2.55; bmm=F_('bmz',(.93,.76,.58),rough=.35,coat=.4); me_=F_('tcm',(.66,.36,.34),bump=.35); cy_=F_('tcy',(.88,.62,.56),rough=.55,coat=.1); nk=F_('tnu',(.36,.13,.36),bump=.35); dm=F_('dcm',(.40,.26,.20),bump=.7,rough=.8,coat=0); dc=F_('dcy',(.56,.42,.34),bump=.6,rough=.8,coat=0); gm=F_('mig',(.72,.32,.16),coat=.3)
a=np.linspace(0,2*np.pi,160); Yb=np.linspace(-.65,5.5,24); ring=lambda R,y:np.column_stack([R*np.cos(a),0*a+y,R*np.sin(a)]); obj(np.concatenate([ring(RO+.10,y) for y in Yb]),grid(24,160),bmm); tube(ring(RO+.10,-.65),.075,bmm,10)
def wedge(seed,live=True): c=Cell(.60,seed,mem=me_ if live else dm,cyt=cy_ if live else dc,nuc=((0,-.18,.34,.34,seed),) if live else ((0,-.1,.18,.18,0),),nucm=nk if live else F_('dnu',(.14,.05,.12)),gran=((gm,16,.05,.075),) if live else (),l=4,rough=.05 if live else .11,cut=-.45); return c
DIE=[1,2,4,5,7,10]; LV=[i for i in range(N) if i not in DIE]; W=[wedge(20+i) for i in range(N)]; DD={i:wedge(50+i,False) for i in DIE}; NC={i:wedge(80+i) for i in range(6)}
# deeper rows of cells give the tube its length
bl=ball(F_('deep',(.62,.36,.34),bump=.3),3,(.62,.55,.52),b=.05); DP=[inst(bl,((RO-.55)*math.cos(q),y,(RO-.55)*math.sin(q)),(0,-q+math.pi/2,0)) for j,y in enumerate((1.1,2.2,3.3)) for q in (np.arange(12)+.5*(j%2))*2*np.pi/12]
bv=tubed([[0,0,0],[.01,0,.15],[0,0,.32]],.022,F_('brush',(.94,.76,.68),coat=.2),5); BR=[(i,inst(bv),d) for i in range(N) for d in np.linspace(-.40,.40,9)]
cast=[(inst(ball(F_('cast',(.62,.48,.38),rough=.75,bump=.6,coat=0),3,b=.15,fr=4,seed=i%4)),A_([r.normal(0,.40),r.uniform(-.4,.5),r.normal(0,.40)]),r.uniform(.14,.30),r.uniform(0,6,3),r.uniform()) for i in range(46)]
CV=[Tube(x=(-8,8),z=z,y=.2,n=11,Rc=.27,sp=1.8,q=.6,wall=.12,seed=3+k) for k,z in enumerate((3.65,-3.65))]; collagen(70,(-8,8),(2.8,5.5),(-6.8,6.8),4); ur=ball(see('ur',(.92,.80,.40),.55,rough=.1,coat=1.),2); UR=[(inst(ur),r.uniform(0,2*np.pi),r.uniform(0,.75),r.uniform()) for _ in range(40)]
ph=2*np.pi/N; A0=[i*ph+.2 for i in range(N)]
def tr(f): return float(sum(1-.97*ss(q,14,56)*(1-ss(q,116,150)) for q in range(int(f))))
def frame(f):
    sw=ss(f,40,86)*(1-ss(f,128,160)); T=tr(f); hyp=ss(f,14,56)*(1-ss(f,116,150))
    for t,s_ in zip(CV,(1,-1)): t.set(lambda x:.62*(1-.42*hyp)+.03*np.sin(x*1.5),T*1.0,cz=lambda x,s_=s_:.18*s_*np.sin(x*.5+1),T=20)
    spread=ss(f,146,186); split=ss(f,184,216); H={}
    # target angles after repair: 6 survivors cover the ring, then each divides
    for n_,i in enumerate(LV):
        an1=n_*2*np.pi/6+.35; d=(an1-A0[i]+np.pi)%(2*np.pi)-np.pi; an=A0[i]+d*spread; wide=1+.95*spread*(1-split); th=1-.52*spread*(1-ss(f,196,232)); H[i]=(an,wide,th)
        for k,c in ((0,W[i]),(1,NC[n_])):
            q=an+(k-.5)*split*ph*(1 if True else 0); hgt=1.06*(1+.10*sw)*th; R_=RO-.60*hgt; c.at((R_*math.cos(q),-.35+.03*k,R_*math.sin(q)),(0,-q-math.pi/2,0)); c.e.scale=(1.05*wide*(1+.10*sw),1.,hgt); hide(c.e,k==1 and split<=0)
    for i in DIE:
        c=W[i]; q=A0[i]; dy=ss(f,84+3*(i%4),104+3*(i%4)); R_=RO-.60; c.at((R_*math.cos(q),-.35,R_*math.sin(q)),(0,-q-math.pi/2,0)); c.e.scale=(1.05*(1+.12*sw),1.,1.06*(1+.12*sw)); hide(c.e,dy>=.5)
        fa=ss(f,102+4*(i%5),134+4*(i%5)); go=ss(f,150+3*(i%4),192+3*(i%4)); pt=A_([.55*math.cos(i*1.1),-.1,.55*math.sin(i*1.1)]); p=A_([R_*math.cos(q),-.35,R_*math.sin(q)]); p=p+(pt-p)*fa+A_([0,7.5,0])*go**1.6; d=DD[i]; d.at(p,(0,-q-math.pi/2+1.2*fa*(1 if i%2 else -1),0)); z=(1-.26*fa); d.e.scale=(1.05*z*(1+.12*sw),z,1.06*z*(1+.12*sw)); hide(d.e,dy<.5 or go>=.99)
    for i,o,d in BR:
        q=A0[i]; w,h,al=1.,1.,1.
        if i in DIE: al=1-ss(f,70,90)
        else: q,w,h=H[i]; al=(1-.8*ss(f,60,90)*(1-ss(f,205,236))) 
        q2=q+(np.sign(d) or 1)*split*ph*.5*0; R_=RO-1.17*(1.06*h)*(1+.10*sw)-.0; e=A_([-math.sin(q),0,math.cos(q)])*d*1.0*w; rr=A_([math.cos(q),0,math.sin(q)]); put(o,rr*(R_+.10-.25*d*d*1.0)+e+A_([0,-.62,0]),(0,-q-math.pi/2,0),s=max(1e-3,al),hide=al<=.02)
    for o,p,s,rt,u in cast: k=ss(f,106+26*u,130+26*u); go=ss(f,150+16*u,190+16*u); put(o,p*A_([1.35,1,1.35])+A_([0,7.5*go**1.6,0]),rt,s=max(1e-3,s*k*1.2),hide=k<=0 or go>=.99)
    for o,q,w,u in UR: al=(1-ss(f,60,96)) if f<120 else ss(f,188,212); k=(f/60.+u)%1; put(o,(w*math.cos(q),-1.2+5.5*k,w*math.sin(q)),s=.055*al*min(1,8*k,4*(1-k))+1e-3,hide=al<=0)
