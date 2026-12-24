# the wound bed: neutrophils and bacteria, then a macrophage swallows germs and dead cells and calls the builders. 0..200
r=R3(8); collagen(70,(-8,8),(1.6,5),(-6.5,6.5),4); fm=F_('fibn',(.88,.72,.50),coat=.1); view=std((.5,-13.0,.9),(0,0,0))
for i in range(46): w=np.linspace(0,1,24)[:,None]; q0,q1=[A_([r.uniform(-5,5),r.uniform(.9,1.8),r.uniform(-6,6)]) for _ in (0,1)]; tube(q0*(1-w)+q1*w+np.sin(np.pi*w)*r.normal(0,.5,3),r.uniform(.012,.028),fm,5)
M=macrophage(1.55,3,feet=(((.8,-.1,.6),.4,.06),((-.9,0,.1),.45,.05),((.5,0,-.9),.32,.05),((-.5,0,.8),.30,.05)))
NP=[(-2.0,2.7),(1.9,3.3),(-1.9,-1.4),(1.8,-2.9),(2.4,.6)]; N=[neutrophil(.72,20+i,l=4) for i in range(5)]
MP=lambda f:A_([5.4-4.9*ss(f,28,84)-.9*ss(f,100,140),0,-.5+.35*math.sin(f*.03)*ss(f,28,84)+.5*ss(f,100,140)])
B=[]
for i in range(26): B.append((cocci(R=.105),A_([r.uniform(-2.9,2.9),r.uniform(-.9,-.5),r.uniform(-3.4,3.7)]),r.uniform(0,6,3),i%5,r.uniform()))
DB=[(inst(ball(F_('deb',(.50,.30,.26),rough=.7,coat=0),3,(1,.8,.7),b=.25,fr=4,seed=i%4)),A_([r.uniform(-2.6,2.6),r.uniform(-.6,.4),r.uniform(-3.2,3.2)]),r.uniform(.07,.15),r.uniform()) for i in range(30)]
sg=[ball(glow('vegf',(.25,.85,.55),1.1),2),ball(glow('tgf',(1.,.66,.18),1.1),2)]; SG=[(inst(sg[i%2]),r.normal(0,1,3),r.uniform()) for i in range(120)]
fb=F_('fbl',(.74,.42,.46),bump=.3); FI=[]
for x,z,a,sd in ((-1,4.3,.15,-1),(1.0,-4.4,-.12,1),(-2.9,-3.6,.9,-1)): e=empty(); t=np.linspace(-1,1,40); inst(tubedr(np.column_stack([t*2.0,0*t,.12*np.sin(t*4)]),.02+.27*(1-t**2)**1.5,fb,12),par=e); inst(ball(F_('nu',(.34,.12,.30)),3,(.38,.2,.16)),(0,-.16,0),par=e); FI.append((e,A_([x,.2,z]),a,sd))
def frame(f):
    m=MP(f); M.at(m,(0,.12*math.sin(f*.05),0))
    for i,(c,(x,z)) in enumerate(zip(N,NP)):   # each neutrophil hunts, dies (shrinks), and is taken into the macrophage
        dy=ss(f,62+i*8,84+i*8); go=ss(f,92+i*13,116+i*13); p=A_([x*1.55-(x*.55)*ss(f,0,24)+.10*math.sin(f*.09+i),-.1,z+.10*math.cos(f*.08+i)]); en=m+A_([.55*math.cos(i*1.3),-.62,.55*math.sin(i*1.3)]); p=p+(en-p)*go; ds=ss(f,118+i*13,140+i*13); c.at(p,(0,.4*math.sin(f*.04+i),0),sc=max(1e-3,(1-.38*dy)*(1-.45*go)*(1-ds))); hide(c.e,ds>=.99)
        for o,q in c.nuc: ce=q.mean(0); setv(o,ce*A_([1-.8*dy,1.04,1-.8*dy])+(q-ce)*(1-.1*dy))
    for e,p,rt,k,u in B:   # germs near a neutrophil are eaten, the rest go to the macrophage
        n=A_([NP[k][0],-.5,NP[k][1]]); near=u<.62; t0=14+44*u if near else 78+36*(u-.62)/.38; g=ss(f,t0,t0+16); tg=(A_([n[0]+.1*math.sin(f*.09+k)+.25*math.cos(u*40),-.42,n[2]+.25*math.sin(u*40)]) if near else m+A_([.7*math.cos(u*50),-.62,.7*math.sin(u*50)])); d=ss(f,t0+18,t0+38); q=p+.05*np.sin(f*.12+rt); put(e,q+(tg-q)*g,rt+f*.02*(1-g),s=max(1e-3,1-d)); hide(e,d>=.99)
    for i,(o,p,s,u) in enumerate(DB): g=ss(f,74+60*u,92+60*u); d=ss(f,92+60*u,112+60*u); q=p+(m+A_([.8*math.cos(i),-.60,.8*math.sin(i)])-p)*g; put(o,q,(i,i*2,0),s=max(1e-3,s*(1-d)),hide=d>=.99)
    for o,v,u in SG: k=((f-112)/60.-u*1.0); k=k%1 if k>0 else -1; d=v/np.linalg.norm(v); put(o,m+d*A_([1,.5,1])*(1.3+2.8*k)+A_([0,-.55,0]),s=.055*min(1,8*max(k,0),5*(1-k))+1e-3,hide=k<0)
    for e,p,a,sd in FI: u=ss(f,122,186); put(e,p+A_([sd*4.6*(1-u),0,0]),(0,a+.05*math.sin(f*.05),0))
