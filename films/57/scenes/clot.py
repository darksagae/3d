# inside a brain artery that narrows and forks. MODE: arrive (0-110 a clot from the heart lodges), lyse (0-120 dissolves), pull (0-150 a mesh catches it and draws it out)
MD=os.environ.get('MODE','arrive'); RF=lambda x:1.75-.95*sm((x+1.5)/6.5)+.03*np.sin(x*2); TU=Tube(x=(-8,8),n=26,Rc=.34,sp=2.4,q=.9,wall=.20); r=R3(3); dk=F_('dk',(.22,.010,.014),rough=.55,bump=.3,nscale=8,coat=.05); dme=rbcd(.33,dk); fb=F_('fibn',(.92,.82,.66),coat=.1); pl_=ball(F_('plt',(.90,.80,.68),bump=.3),3,(1,1,.6),b=.2); CL=[]; collagen(100,(-9,9),(2.4,5),(-6,6),4)
for i in range(330): x=r.uniform(-1.9,1.9); R=1.12*math.sqrt(max(0,1-(x/2.)**2))*(1-.08*x); a=r.uniform(0,2*np.pi); q=r.uniform()**.5; CL.append((inst(dme if i%7 else pl_,s=1 if i%7 else .19),A_([x,R*q*math.sin(a),R*q*math.cos(a)]),r.uniform(0,6,3),1 if i%7 else .19,r.uniform()))
FB=[]
for i in range(60): P=[]; u=np.linspace(0,1,14)[:,None]; p,q=[(lambda x,a:A_([x,1.15*math.sqrt(1-(x/2.05)**2)*math.sin(a),1.15*math.sqrt(1-(x/2.05)**2)*math.cos(a)]))(r.uniform(-1.9,1.9),r.uniform(0,2*np.pi)) for _ in (0,1)]; FB.append((tube(p*(1-u)+q*u+np.sin(np.pi*u)*r.normal(0,.25,3),.016,fb,5),r.uniform()))
mt=F_('mt',(.62,.66,.70),rough=.22,bump=.02,coat=.3); mt.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=1.; ST=[]
if MD=='pull':
    tz=np.linspace(0,2*np.pi,121)
    for g in range(9): ST.append((np.full(121,-2.+g*.5)+.25*np.sin(tz*8+(np.pi if g%2 else 0)),tz))
    SO=[obj(np.zeros((121*7,3)),grid(121,7),mt) for _ in ST]; wr=inst(tubed([[-12,0,0],[-6,0,0],[0,0,0]],.05,mt,8)); cat=inst(tubed([[-12,0,0],[-6,0,0],[0,0,0]],.34,F_('cat',(.24,.34,.52),coat=.4),16))
view=std((.8,-13.0,2.2),(0,0,0)); th7=np.linspace(0,2*np.pi,7)
def frame(f):
    cx=2.0; blk=lambda x:x>cx-1.8
    if MD=='arrive': D=0.; u=ss(f,0,60); cx=-9+11*u; TU.set(RF,(11*u+.10*math.sin(f*.16)*ss(f,60,75))/2.4*40,stop=lambda x:abs(x-cx)<2.0);   # the clot rides with the blood, then holds it back
    elif MD=='lyse': D=ss(f,10,112); TU.set(RF,max(0,f-52),stop=(lambda x:x>.1) if f<56 else None)
    else: D=0.; mv=ss(f,82,148); cx=2.0-11.5*mv; TU.set(RF,0,mp=(lambda x,q:(x+cx-2.,x>-.1)) if f<118 else (lambda x,q:(x-14.*(1-ss(f,118,150)),False)))   # held blood follows the clot out, then fresh blood streams in
    for o,p,rt,s,u in CL: k=1-ss(D,u*.8,u*.8+.2); sq=float(np.clip(RF(A_([cx+p[0]]))[0]/1.25,.6,1)); put(o,(cx+p[0]+1.2*D*(1-k),.12+abs(p[1])*sq*.75-.3,p[2]*sq),rt,s=max(s*k,1e-3),hide=k<=.03)
    for o,u in FB: put(o,(cx,.0,0),s=.92,hide=D>u*.6+.05)
    if MD=='pull':
        op=ss(f,30,66); inn=ss(f,0,30); xs=cx if f>82 else 2.0-(1-inn)*9.
        for o,(X_,T_) in zip(SO,ST): R=.20+.92*op*min(1,float(RF(A_([xs]))[0])/1.0); R=min(R,1.35); c0=np.column_stack([X_+xs,R*np.sin(T_),R*np.cos(T_)]); n=np.column_stack([0*T_,np.sin(T_),np.cos(T_)]); V=c0[:,None]+.035*(np.cos(th7)[None,:,None]*n[:,None]+np.sin(th7)[None,:,None]*A_([1,0,0])[None,None]); setv(o,V.reshape(-1,3)-A_([0,.05,0]))
        put(wr,(xs-2.0,0,0)); put(cat,(min(xs-2.3,-3.4),0,0))
