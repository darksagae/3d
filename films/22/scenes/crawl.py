# one neutrophil: rolls on selectins (0-70), sticks (70-95), squeezes through (95-165), crawls to bacteria (165-240)
E_=Endo(); rb=Drift(15,(-7,7),(2.6,7),(1.9,4.8),1.0,.07); n=neutrophil(1.05,3,rough=.05,l=5)
collagen(140,(-8,8),(1.2,5),(-6.5,-.45),4); r=R3(3); B=[(cocci(),A_([r.normal(2.3,.55),r.uniform(-1.0,.5),r.normal(-3.4,.45)]),r.uniform(0,6,3)) for _ in range(15)]
sel=F_('sel',(.20,.62,.50)); ig=F_('ig',(.90,.58,.10)); sm1=tubed(np.column_stack([0*np.arange(6),0*np.arange(6),np.arange(6)*.09]),.028,sel); im=beads([[0,0,0],[0,0,.12],[0,0,.24],[.07,0,.34],[-.07,0,.34]],[.04,.04,.05,.06,.06],ig,l=2)
S=[(inst(sm1),r.uniform(-6,6),r.uniform(-1.8,0)) for _ in range(120)]; I=[(inst(im),r.uniform(-.9,2.0),r.uniform(-1.8,-.1)) for _ in range(26)]
ch=ball(F_('chem',(.96,.80,.35),coat=.4),2); C=[(inst(ch,s=.045),r.normal(0,1,3),r.uniform()) for _ in range(90)]; GX=1.02; view=std((.8,-12.4,1.0),(.2,0,-1.0))
def frame(f):
    roll=min(f,72)/72; x=-4.2+5.2*(roll-.10*np.sin(roll*18)/6); z=1.17; a=-roll*4.6; g=ss(f,92,112)*(1-ss(f,160,178)); E_.gap(.16*g,only=((0,0),(1,0)))
    q=ss(f,98,168); cz=z-2.75*q; w=ss(f,168,238); px=x+1.15*w; pz=cz-1.45*w
    n.e.location=(0,0,0); n.e.rotation_euler=(0,0,0); R=rot((0,-a,0)); neck=.30
    def fn(V):
        V=V@R.T; V=V*A_([1+.12*ss(f,72,92)*(1-q),1,1-.18*ss(f,72,92)*(1-q)]); P=V+A_([px,-.75,pz])
        d=(P[:,2]-.02)/.42; k=np.exp(-d**2)*(1 if 0<q<1 else 0)*min(1,6*q)*min(1,6*(1-q)); P[:,0]=GX+(P[:,0]-GX)*(1-k*(1-neck)); P[:,1]=-.75+(P[:,1]+.75)*(1-k*.55)
        if w>0: t=np.clip((P-A_([px,-.75,pz]))@A_([.55,0,-.83]),0,None); P=P+A_([.55,0,-.83])*(t**2*.28*np.sin(np.pi*w))[:,None]
        return P
    n.deform(fn)
    for o,X,Y in S: put(o,(X,Y,.14),hide=X>1.6 and f>400)
    for o,X,Y in I: put(o,(X,Y,.10),s=ss(f,60,80)*1.1+1e-4)
    for e,p,rt in B: put(e,p+.05*np.sin(f*.12+rt),rt+f*.01)
    for o,v,u in C: k=((f/90+u)%1); put(o,A_([2.3,-.6,-3.4])+(v*A_([.6,.4,.5])+A_([-.8,0,2.0])*k)*(.4+1.2*k),hide=k>.93)
    rb.go(f)
