# weeks later: macrophage and T cells wake each other, plasma cells, new vessels, fibroblasts laying collagen. 0..160
r=R3(3); mc_=macrophage(1.35,3); mc_.at((-.9,0,.4)); T=[lymphocyte(.62,2),lymphocyte(.58,7)]; T[0].at((1.35,-.1,.9)); T[1].at((.9,-.1,-1.55)); PL=[plasma(.62,4),plasma(.55,6)]; PL[0].at((-2.0,.1,-2.6),(0,.4,0)); PL[1].at((2.4,.2,-3.2),(0,-.5,0)); LY=[lymphocyte(.45,9+i) for i in range(3)]; [c.at(p) for c,p in zip(LY,((-2.5,.3,3.0),(.3,.3,3.4),(2.7,.4,3.1)))]
fb=F_('fbl',(.74,.42,.46),bump=.3); fn=F_('nu'); 
for z,x,a in ((-4.4,-.6,.1),(4.9,.8,-.1),(-.6,3.1,1.3)): t=np.linspace(-1,1,40); inst(tubedr(np.column_stack([t*2.3,0*t,.12*np.sin(t*4)]),.02+.30*(1-t**2)**1.5,fb,12),(x,.5,z),(0,a,0)); inst(ball(fn,3,(.42,.2,.17)),(x,.30,z),(0,a,0))
CL=[tube(P,.03,F_('co',(.86,.68,.58)),6) for P in (np.column_stack([np.linspace(-7,7,50),np.full(50,r.uniform(.9,4)),r.uniform(-6,6)+.3*np.sin(np.linspace(0,9,50)+r.uniform(0,6))]) for _ in range(150))]
vs=F_('vs',(.74,.10,.08),coat=.4); s=np.linspace(0,1,60); PV=np.column_stack([-4+3.0*s+1.2*np.sin(s*5),.9+0*s,-6+12*s]); V1=tubedr(PV,.20,vs,12); VO=inst(V1); sp=[tubed(np.column_stack([s*2.6*d,0*s+.0,.7*np.sin(s*3)*1.]),.09,vs) for d in (1,-1)]; SP=[inst(sp[i%2],PV[12+i*11]) for i in range(4)]
ig=ball(glow('ifg',(.25,.75,1.),.9),2); tn=ball(glow('tnf',(1.,.62,.15),1.),2); M=[(inst(ig if i%2 else tn),i%2,r.uniform(),r.normal(0,1,3),i%4<2) for i in range(60)]
ab=beads([[0,0,-.12],[0,0,0],[.09,0,.11],[-.09,0,.11]],[.05,.05,.05,.05],F_('igg',(.92,.74,.20)),l=2); AB=[(inst(ab),r.uniform(),r.normal(0,1,3),r.uniform(0,6,3),i%2) for i in range(26)]; view=std((.4,-13,.8),(0,0,0))
def frame(f):
    for i,o in enumerate(CL): k=ss(f,i*.8,i*.8+40); put(o,s=(max(k,.01),1,1))
    for i,o in enumerate(SP): put(o,s=ss(f,10+i*14,70+i*14)+1e-3)
    for o,k,u,v,w in M: a=A_([-.1,-.7,.6]); b=A_([1.0,-.6,.85]) if w else A_([.65,-.6,-1.3]); q=(f/46+u)%1; p,qv=(b,a) if k else (a,b); put(o,p+(qv-p)*q+v*.22*math.sin(np.pi*q),s=.05)
    for o,u,v,rt,k in AB: q=(f/80+u)%1; b=A_([-2.,-.3,-2.6]) if k else A_([2.4,-.2,-3.2]); put(o,b+v*q*1.7,rt+f*.02,s=.8*min(1,5*q,5*(1-q))+1e-3)
    for c,p in zip(T,((1.35,-.1,.9),(.9,-.1,-1.55))): c.at(A_(p)+[.05*math.sin(f*.08),0,.05*math.cos(f*.07)])
