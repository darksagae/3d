# the guards: neutrophil, macrophage, B cell, killer T, helper T. GONE=n,b,t dims the missing one. loop 0..119
exec(open(HERE+'/lib.py').read()); GO=os.environ.get('GONE',''); r=R3(4); C=[]
def add(c,p,k): c.at(p); C.append((c,A_(p,float),k))
add(neutrophil(1.15,3),(-1.75,0,3.1),'n'); add(macrophage(1.35,3),(1.75,.1,3.0),'n'); add(lymphocyte(.95,6,col=(.80,.70,.42)),(-2.0,0,-3.2),'b'); add(lymphocyte(.95,8,col=(.74,.46,.46)),(1.95,0,-3.3),'t'); add(Tcell(1.25,2),(0,-.3,-.25),'t')
yb=beads([[0,0,-.14],[0,0,0],[.09,0,.12],[-.09,0,.12]],.05,F_('igg',(.92,.74,.20)),l=2); cd=cd4(); 
for i in range(12): b=i/12*2*np.pi; o=inst(yb,(.99*math.cos(b),-.25,.99*math.sin(b)),(0,-b+np.pi/2,0),1.1,C[2][0].e)
for i in range(11): b=(i+.5)/11*2*np.pi; o=inst(cd,(1.27*math.cos(b),-.35,1.27*math.sin(b)),(0,-b+np.pi/2,0),.42,C[4][0].e)
sg=ball(glow('ord',(.35,.85,1.),1.),2,(.05,)*3); S=[(inst(sg),i%4,r.uniform(),r.normal(0,1,3)) for i in range(48)]; B=[(cocci(R=.10),A_([r.uniform(-3,3),1.4,r.uniform(-5.4,5.4)]),r.uniform(0,6,3)) for _ in range(12 if not GO else 34)]; rb=Drift(12,(-7,7),(3,7),(-6,6),.9,.1167,3); view=std((.3,-14.5,.6),(0,0,0)); ALL=[c for c in C]
for c,p,k in C:
    if k in GO or ('t' in GO and k=='b'): hide(c.e,True) if k in GO else None
def frame(f):
    a=2*np.pi*f/120; rb.go(f)
    for i,(c,p,k) in enumerate(C): c.at(p+A_([.08*math.sin(a+i),0,.09*math.cos(a+i*2)]),(0,.10*math.sin(a+i),0))
    for o,i,u,v in S: q=(f/40.+u)%1; b=C[i][1]; put(o,A_([0,-.7,-.25])+(b-A_([0,0,-.25]))*q*.9+v*.2*math.sin(np.pi*q),hide='t' in GO or C[i][2] in GO)
    for e,p,rt in B: put(e,p+A_([.2*math.sin(a+rt[0]),-2.2 if GO else 0,.2*math.cos(a+rt[1])]),rt+.3*math.sin(a))
