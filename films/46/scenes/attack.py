# infected liver cell among its neighbours; a killer T cell comes out of the blood (0-54), holds it (54-90), the cell shrinks (86-136) and breaks up (130-200); enzymes leak to the blood
exec(open(HERE+'/lib.py').read()); r=R3(3); view=std((.3,-13.4,1.0),(0,0,-.35),fs=2.)
CP=[(-3.75,.05),(3.75,-.1),(-1.95,-3.35),(1.95,-3.45),(-5.7,-3.2),(5.7,-3.3),(0,-6.6),(-3.8,-6.7),(3.8,-6.6)]; C=[]
for i,(x,z) in enumerate(CP): c=hepatocyte(1.93,30+i); c.at((x,0,z)); C.append(c)
im,ic,iu=F_('im',(.62,.26,.16),bump=.35),F_('ic',(.80,.46,.32),rough=.6,bump=.5,nscale=7,mottled=.35),F_('iu',(.34,.12,.30),bump=.35,nscale=6,mottled=.3); D=Cell(1.9,30,mem=im,cyt=ic,nucm=iu,nuc=((.03,.02,.31,.31,0),),gran=((MI(),40,.03,.055),(GL(),20,.025,.05)),rough=.035,squash=(1,.8,1),l=5)
rg=empty((.06,-.33*1.9*.8-.62,.04)); loopdna(.22,rg,0,6.283,r=.024,tw=10); rg.parent=D.e; vm=closed(.085,SAG(),n=30,l=2); VP=[(inst(vm,par=D.e),b,q) for b,q in ((.5,.72),(1.4,.66),(2.3,.74),(3.3,.7),(4.1,.75),(5.2,.7),(5.8,.55),(2.9,.5))]
for o,b,q in VP: put(o,(1.9*q*math.cos(b),-.75,1.9*q*math.sin(b)))
pep=beads([[0,0,0],[0,0,.10],[-.05,0,.19],[.05,0,.19]],[.05,.05,.06,.06],F_('hla',(.46,.70,.58),coat=.35)); fl=ball(SAG(),2); PP=[]
for i,b in enumerate(np.linspace(0,2*np.pi,15)[:-1]): k=np.argmin(np.abs(np.arctan2(np.sin(np.arctan2(D.bd[:,2],D.bd[:,0])-b),np.cos(np.arctan2(D.bd[:,2],D.bd[:,0])-b)))); o=inst(pep,par=D.e); inst(fl,(0,0,.235),s=.055,par=o); PP.append((o,D.bd[k].copy(),b))
# sinusoid above: thin lining and red cells
X=np.linspace(-7,7,140); ln=F_('lin',(.86,.50,.42),bump=.3); W=lambda x:2.50+.10*np.sin(x*.9); W2=lambda x:5.35+.10*np.sin(x*.8+1)
for w_ in (W,W2):
    Y=np.linspace(-1.1,3.2,30); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); Z=w_(Xg)+.05*np.sin(Yg*2); obj(np.vstack([np.stack([Xg,Yg,Z],-1).reshape(-1,3),np.stack([Xg,Yg,Z-.10],-1).reshape(-1,3)]),np.vstack([grid(140,30)[:,::-1],grid(140,30)+4200]),ln); tube(np.column_stack([X,0*X-1.1,w_(X)-.05]),.055,ln,8)
rb=LoopRed(11,(-9,9),(.3,2.4),(3.35,4.65),.62,200,6,turns=1); Tm=F_('tk',(.44,.60,.80),bump=.3); T=[lymphocyte(.68,s,gran=((F_('lyt',(.70,.16,.28),coat=.4),13,.05,.075),)) for s in (3,5)]; G=[(inst(ball(F_('lyt',(.70,.16,.28)),2)),u,r.normal(0,.12)) for u in np.linspace(0,1,9)]
en=ball(glow('alt',(.98,.84,.28),.25),2); EN=[(inst(en),r.uniform(0,2*np.pi),r.uniform(.2,1)**.5,r.uniform(),r.uniform(-2.8,2.8),r.uniform(0,6)) for _ in range(90)]
FR=[]; 
for i,(x,z,s) in enumerate(((-.45,.35,.48),(.42,.42,.40),(.05,-.35,.52),(-.62,-.42,.34),(.66,-.30,.36),(.0,.85,.28),(.35,-.85,.26),(-.95,.05,.22))): FR.append((inst(ball(F_('cou',(.66,.24,.20),bump=.4,coat=.35),4,(1,.85,1),b=.08,seed=i)),x,z,s,inst(ball(F_('pyk',(.20,.05,.20)),3,b=.1))if i in(0,2,4) else None,r.normal(0,1,3)))
def col(m,c,mot): R_=[n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements; R_[1].color=(*c,1); R_[0].color=(*[q*(1-mot) for q in c],1)
lerp=lambda a,b,u:tuple(float(q) for q in A_(a)*(1-u)+A_(b)*u)
def frame(f):
    rb.go(f); a=ss(f,0,30); b=ss(f,22,54); hold=ss(f,54,66); aw=ss(f,120,176); p0=A_([-4.6,-.9,3.9]); p1=A_([-.95,-1.0,3.15]); p2=A_([-.42,-1.0,2.02]); p=p0*(1-a)+p1*a; p=p*(1-b)+p2*b; p=p*(1-aw)+A_([1.35,-1.05,2.42])*aw
    sq=.30*math.sin(np.pi*b); T[0].deform(lambda V:np.column_stack([V[:,0]*(1-sq)*(1+.16*hold*(1-aw)),V[:,1],V[:,2]*(1+sq)-.10*hold*(1-aw)*np.where(V[:,2]<0,V[:,2]*-1,0)])); T[0].at(p,(0,.9*(1-b)+.10*math.sin(f*.1)*(1-hold)+1.2*aw,0))
    a2=ss(f,96,136); b2=ss(f,128,164); q=(A_([5.2,-.9,3.9])*(1-a2)+A_([3.3,-1.,3.15])*a2)*(1-b2)+A_([3.25,-1.0,2.12])*b2; T[1].deform(lambda V:V*A_([1-.25*math.sin(np.pi*b2),1,1+.25*math.sin(np.pi*b2)])); T[1].at(q,(0,-.8+.8*b2,0))
    for o,u,x in G: k=(f-62-u*26)/16.; k=min(max(k,0),1); put(o,A_([-.40+x,-1.62,1.75-1.0*k]),s=.055*math.sin(np.pi*k)+1e-4,hide=k<=0 or k>=1)
    sh=ss(f,86,136); br=ss(f,130,150); bl=.10*sh; s=1-.42*sh; c1=lerp((.62,.26,.16),(.60,.16,.13),sh); col(im,c1,.2); col(ic,lerp((.80,.46,.32),(.72,.26,.22),sh),.35); col(iu,lerp((.34,.12,.30),(.16,.03,.16),sh),.3)
    fn=lambda V:V*s*(1+bl*nz(V/1.9,5,3)+.02*nz(V/1.9,9,int(4)))[:,None]
    D.deform(fn); D.at((0,0,0),sc=max(1-br,1e-3)); hide(D.e,br>=.98); Z0=D.nuc[0]
    for o,p_,b_ in PP: o.location=tuple(fn(p_[None])[0]+A_([0,-.02,0])); o.rotation_euler=(0,np.pi/2-b_,0)
    for o,b_,q_ in VP: k=1-.45*sh; put(o,(1.9*q_*k*math.cos(b_),-.75*k,1.9*q_*k*math.sin(b_)),s=k)
    rg.location=(.06*s,(-.33*1.9*.8-.62)*(1-.36*sh),.04*s); rg.scale=(1-.42*sh,)*3
    for i,(o,x,z,sz,nu,v) in enumerate(FR):
        g=ss(f,128,148); d=ss(f,142,200); q=A_([x*.8+x*.75*d,-.6,z*.8+z*.65*d-.10*d]); k=sz*(g)*(1-.12*d); put(o,q,(.3*d*v[0],.5*d*v[1],0),s=k+1e-3,hide=g<=0)
        if nu: put(nu,q+A_([.05,-.42*sz*1.7,.02]),s=sz*.42*g+1e-3,hide=g<=0)
    for o,b_,q,u,x,ph in EN:
        k=(f-92-60*u)/62.; m=min(max(k,0),1); st=A_([math.cos(b_)*1.0*q,-1.35,math.sin(b_)*1.0*q]); md=A_([x*.55,-1.35,2.3]); e_=A_([x+1.6,-.7,3.9+.5*math.sin(ph)]); P=(1-m)**2*st+2*m*(1-m)*md+m*m*e_; put(o,P+.04*A_([math.sin(f*.2+ph),0,math.cos(f*.17+ph)]),s=.040*ss(m,0,.12)*(1-ss(m,.9,1.))+1e-4,hide=k<=0 or m>=1)
