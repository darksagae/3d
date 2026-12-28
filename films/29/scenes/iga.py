# how the paired antibody crosses the gut wall. Plasma cells come home from a vessel (0-70), make pairs; carriers take them through the lining cells in bubbles; on top they are let go with a violet piece of the carrier. 0..230
exec(open(HERE+'/lib.py').read()); r=R3(5); W=2.05; H=3.7; Z0=-1.15; Y0=-1.05; cx=[-W,0,W]
for i,x in enumerate((-2*W,-W,0,W,2*W)): e=epcell(W,H,'ent',i+3); e.location=(x,Y0,Z0)
for i in range(-3,4): e=epcell(W,H,'ent',i+30); e.location=(i*W+W/2,Y0+1.0,Z0)
bm=F_('bmm',(.90,.80,.62),rough=.5); [tube(np.column_stack([np.linspace(-6,6,40),0*np.linspace(0,1,40)+y,Z0-.42+.02*np.sin(np.linspace(0,20,40)+y)]),.05,bm,7) for y in np.arange(-1.1,1.6,.12)]
collagen(40,(-7,7),(.2,3.5),(-6.6,-1.9),3); TV=Tube(x=(-6,6),z=-4.75,y=.05,wall=.09,n=12,Rc=.34,sp=2.4,q=.6)
PL=[(plasma(.55,4+i),x,z,t) for i,(x,z,t) in enumerate(((-1.75,-2.75,0),(.75,-2.9,14),(2.6,-2.55,28)))]
sc=F_('scp',(.66,.40,.84),bump=.2,coat=.35); ig=igA(s=1.25); cr=beads([[0,0,-.18],[0,0,-.06],[0,0,.06],[.07,0,.17],[-.07,0,.17]],[.05,.045,.05,.055,.055],sc,l=2); spc=beads([[-.12,-.06,0],[0,-.07,.05],[.12,-.06,0]],[.05,.055,.05],sc,l=2)
CR=[(x+d) for x in cx for d in (-.72,-.36,0,.36,.72)]; [inst(cr,(x,Y0-.06,Z0-.12),(0,np.pi,0),1.15) for x in CR]
bub=ball(see('ves',(.98,.92,.80),.30,rough=.12,coat=.7),3)
# one traveller: from plasma cell to carrier, through the cell, out on top
T=[]
for i in range(30):
    x0=CR[(i*7)%15]; c=min(cx,key=lambda q:abs(q-x0)); sd=1 if x0>c+.01 or (x0==c and i%2) else -1; p=PL[int(np.argmin([abs(x0-q[1]) for q in PL]))]; T.append((inst(ig),inst(bub),inst(spc),x0,c+sd*.60,p,i/30.,r.uniform(0,6),r.normal(0,1,3)))
gm=[(germ(SALM() if i%2 else ECOL(),L=.26,R=.10,fl=5,seed=i),r.uniform(-3.6,3.6),r.uniform(4.2,5.4),r.uniform(0,6)) for i in range(7)]
view=std((.4,-13.0,1.1),(0,0,.05)); PER=150.
def frame(f):
    a=2*np.pi*f/120; TV.set(lambda x:.52+.02*np.sin(x*1.3),f,T=42)
    for c,x,z,t in PL: k=ss(f,t,t+48); c.at(A_([x-1.4*(1-k),-.95,-4.6*(1-k)+z*k+.03*math.sin(a+x)]),(0,1.4*(1-k)+.1*math.sin(a+x),0),sc=max(ss(f,t-1,t+14),.35 if t==0 else .001))
    for o,b,s_,x0,xs,p,u,ph,v in T:
        g=(f-40)/PER+.0-u*.95; q=g%1 if g>0 else 0; on=g>0; a0=A_([p[1]+.35*v[0],-1.45,p[2]+.45]); K=[a0,A_([x0,Y0-.25,Z0-.42]),A_([x0,Y0-.12,Z0+.15]),A_([xs,Y0-.16,Z0+1.0]),A_([xs*.75+x0*.25,Y0-.16,Z0+2.5]),A_([x0,Y0-.12,Z0+H-.12]),A_([x0+.3*v[0],Y0-.25,Z0+H+.75]),A_([x0+.8*v[0],Y0-.25,Z0+H+2.1+.4*v[2]])]
        U_=[0,.20,.27,.42,.58,.70,.80,1.]; pos=A_([np.interp(q,U_,[k_[j] for k_ in K]) for j in range(3)]); sz=min(1,14*q)*(1-ss(q,.95,1)); put(o,pos,(.2*math.sin(ph+q*4),ph*(1-ss(q,.12,.2))*.6+.25*math.sin(q*9),0),max(sz,.001),hide=not on or sz<.01)
        bs=ss(q,.22,.28)*(1-ss(q,.695,.74)); put(b,pos+A_([0,.02,0]),s=.36*max(bs,.001),hide=not on or bs<.02); w=ss(q,.21,.25); put(s_,pos+A_([0,-.05,0]),(0,.25*math.sin(q*9),0),max(1.1*w*sz,.001),hide=not on or w<.02)
    for i,(e,x,z,t) in enumerate(gm): put(e,((x+4.6+9.2*f/360.)%9.2-4.6,-.6,z+.10*math.sin(a+t)),(0,np.pi+.3*math.sin(a+t),0))
