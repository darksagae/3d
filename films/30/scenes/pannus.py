# inside the thick lining, above bone: T cells wake macrophages, TNF pours out, osteoclasts open and dissolve the bone. MODE=tnf: factory antibodies catch TNF and all grows quiet. 0..200
exec(open(HERE+'/lib.py').read()); DR=os.environ.get('MODE','')=='tnf'; r=R3(5); Y0=-1.2; ZB=-2.35; PX=[(-1.55,1.05,.62),(1.65,1.05,.70)]     # pits: place, half width, depth
def pit(x,y,k): return sum(-d*(.55+.45*k)*np.clip(1-((x-c)/w)**4,0,1)**.8*np.exp(-np.maximum(0,(y-Y0-1.2))**2/.8) for c,w,d in PX)
zt=lambda x,y:ZB+.05*np.sin(x*2.1)+.04*np.sin(x*4+y*3)+pit(x,y,0.)
def col(x,z,d):
    n=nz(np.column_stack([x,z]),3,3); c=np.tile(A_([.97,.91,.78]),(len(x),1))*(1+.04*n[:,None]); c=paint(c,(np.sin((z+.10*np.sin(x*1.3)+.05*n)*21)>.55)*.40,(.84,.74,.56)); c=paint(c,(d<.07),(1.,.97,.90)); q=R3(3)
    for _ in range(46): a,b=q.uniform(-5,5),q.uniform(-6.2,-3.3); e=((x-a)/.12)**2+((z-b)/.045)**2; c=paint(c,e<1,(.62,.40,.40)); c=paint(c,(np.abs(np.sin(8*np.arctan2(z-b,x-a)))<.16)*(e>1)*(e<7),(.80,.66,.52))
    return c
S1,S2=section((-5.4,5.6),zt,-6.4,col,topcol=(.98,.92,.80),nx=700,nz_=320,ny=110,back=3.6)
def base(o): V=np.empty(len(o.data.vertices)*3); o.data.vertices.foreach_get('co',V); return V.reshape(-1,3)
B1,B2=base(S1),base(S2); dep=lambda x,y,k:pit(x,y,k)-pit(x,y,0.)
# osteoclasts: broad cells with many nuclei and a ruffled foot in the pit
OC=[]
for i,(cx,w,d) in enumerate(PX): 
    c=Cell(.98,20+i,mem=F_('ocm',(.74,.40,.36),bump=.35),cyt=F_('occ',(.94,.70,.62),rough=.55,coat=.1),nuc=((-.42,.18,.20,.17,.3),(-.05,.34,.20,.17,-.2),(.36,.22,.20,.17,.5),(.10,-.02,.18,.15,0),(-.34,-.14,.17,.15,.6)),gran=((F_('ocv',(.98,.86,.50),coat=.4),16,.04,.07),),squash=(1.22,1.,.72),rough=.05,nuccol=(.40,.14,.34)); OC.append((c,cx,d))
ac=ball(glow('acd',(1.,.78,.22),.6),2); AC=[(inst(ac),i%2,r.uniform(),r.normal(0,1,3)) for i in range(60)]
M=[(macrophage(.98,3),A_([1.45,0,2.55])),(macrophage(.92,9),A_([-1.75,.1,.55]))]; Tc=[(lymphocyte(.66,21,col=(.40,.58,.80)),A_([-.62,-.05,3.15])),(lymphocyte(.62,24,col=(.40,.58,.80)),A_([.15,.05,1.0])),(lymphocyte(.55,27,col=(.40,.58,.80),l=4),A_([-2.75,.6,3.6]))]; rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2)
for (c,p),R in zip(Tc,(.66,.62,.55)): [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*R,(0,np.pi/2-a,0),.8,par=c.e) for a in np.arange(11)*2*np.pi/11+.1]
FB=[]; fbm=F_('fbm',(.80,.56,.62),bump=.3,coat=.2)      # long lining cells
for x,z,t in ((2.7,.35,-.5),(-2.9,2.0,.9),(.45,4.55,.12),(2.9,4.2,-.3),(-2.4,4.75,.1),(.3,-.55,.12)): u=np.linspace(-1,1,40); o=inst(tubedr(np.column_stack([u*1.15,0*u+.3,.10*np.sin(u*3)]),.24*np.exp(-(u/.42)**2)+.045,fbm,12),(x,.55,z),(0,t,0)); inst(ball(F_('nu'),3,(.20,.12,.11)),(0,.18,0),par=o)
collagen(40,(-8,8),(1.4,4.6),(-1.9,6.6),4); tnf=beads([[0,.055,.03],[.055,-.03,.03],[-.055,-.03,.03],[0,0,-.05]],.062,glow('tnf',(.98,.24,.18),.55),l=2); TN=[]
for i in range(96): k=i%2; s0=M[k][1]; j=(i//2)%3; tg=[(OC[0][1],ZB-.05),(OC[1][1],ZB-.05),(r.uniform(-3.2,3.2),r.uniform(-1.4,4.6))][j]; TN.append((inst(tnf),s0,A_([tg[0]+r.normal(0,.35),-.75,tg[1]+r.uniform(0,.3)]),r.uniform(),r.normal(0,1,3),r.uniform(0,2*np.pi),i/96.))
Y=igY(F_('dab',(.40,.80,.95),coat=.45),1.15); AB=[(inst(Y),A_([r.uniform(-3.3,3.3),-.95+r.uniform(-.2,.2),r.uniform(-1.6,4.5)]),r.uniform(0,6,3),r.uniform(),inst(tnf)) for _ in range(44)] if DR else []
gi=ball(glow('ifn',(1.,.62,.16),.7),2); GI=[(inst(gi),i%2,r.uniform(),r.normal(0,1,3)) for i in range(30)]
view=std((.4,-13.0,1.1),(0,0,-.05))
def frame(f):
    a=2*np.pi*f/120; q=ss(f,46,140) if DR else 0.; act=(1-q) if DR else ss(f,10,60); k=1. if DR else ss(f,70,195)
    for o,B in ((S1,B1),(S2,B2)): Q=B.copy(); Q[:,2]+=dep(B[:,0],B[:,1],k)*np.clip((B[:,2]+6.4)/(ZB+6.4),0,1)**2; setv(o,Q)
    for (c,p),i in zip(M,(0,1)): c.at(p+.04*A_([math.sin(a+i),0,math.cos(a+i)]),(0,.05*math.sin(a+i),0),sc=1+.05*act*math.sin(f*.3+i)**2)
    for i,(c,p) in enumerate(Tc): c.at(p+.04*A_([math.cos(a+i),0,math.sin(a+i)]),(0,.10*math.sin(a+i),0))
    for i,(c,cx,d) in enumerate(OC):
        z0=ZB+.42-d*(.55+.45*k)*.95; up=.95*(ss(f,110,190) if DR else 1-ss(f,30,86)); c.at((cx+.03*math.sin(a+i),Y0+.55,z0+up),(0,.03*math.sin(a+i),0)); w=act*(1-.0*up); c.deform(lambda V:V+np.column_stack([0*V[:,0],0*V[:,0],-.05*w*np.sin(V[:,0]*22+f*.25)*(V[:,2]<-.35)]))
    for o,i,u,v in AC: g=(f/36.+u)%1; c,cx,d=OC[i]; on=(1-ss(f,70,120)) if DR else ss(f,86,110); put(o,(cx+v[0]*.34*(1+.2*g),Y0-.10,ZB-d*(.55+.45*k)+.12-.22*g),s=.045*min(1,8*g,5*(1-g))*on+1e-4,hide=on<.02)
    for o,s0,tg,u,v,an,w in TN:
        T_=70.; ph=f/T_+u; g=ph%1; em=(ph-g-u)*T_; on=1. if DR else float(em>=8); 
        if DR: on=float(np.clip((1-q-.06-w)*14+ .5,0,1))
        b=s0+A_([math.cos(an),-.35,math.sin(an)])*A_([1.02,1,1.02]); m=(b+tg)/2+A_([.6*v[0],-.2,.5*v[2]]); p=b*(1-g)**2+2*m*g*(1-g)+tg*g*g; put(o,p,v+f*.03,s=min(1,9*g,5*(1-g))*on+1e-4,hide=on<.02)
    for o,p,rt,u,tt in AB:
        g=ss(f,8+34*u,52+40*u); st=p+A_([7.*(1 if p[0]>0 else -1),-.2,.6]); x=st*(1-g)+p*g+.10*A_([math.sin(f*.04+rt[0]),0,math.cos(f*.035+rt[1])]); ry=rt[1]*.15+.12*math.sin(f*.05+rt[2]); put(o,x,(0,ry,0)); h=ss(f,50+50*u,66+50*u); put(tt,x+A_([.27*math.sin(ry)+.17*math.cos(ry),-.02,.27*math.cos(ry)-.17*math.sin(ry)]),s=h*1.0+1e-4,hide=h<.02)
    for o,i,u,v in GI: g=(f/40.+u)%1; s0=Tc[i][1]; e_=M[i][1]; on=(1-q) if DR else ss(f,4,24); d=e_-s0; L=np.linalg.norm(d); d=d/L; b=s0+d*.62; e2=e_-d*.98; put(o,b*(1-g)+e2*g+A_([.06*v[0],-.42,.10*v[2]]),s=.05*min(1,8*g,5*(1-g))*on+1e-4,hide=on<.02)
