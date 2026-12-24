# Film 43 kit: food links, enzymes, gut parts
fib=lambda n:(lambda i:(lambda ph,th:np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]))(np.arccos(1-2*i/n),np.pi*(1+5**.5)*i))(np.arange(n)+.5)
def aim(o,d,up='Y'): o.rotation_euler=Vector(d).to_track_quat('Z',up).to_euler(); return o
GLUm=lambda:F_('glu',(.93,.88,.76),bump=.15,coat=.4); GALm=lambda:F_('gal',(.72,.80,.90),bump=.15,coat=.4); NAm=lambda:F_('na',(.58,.34,.80),coat=.5); FATm=lambda:F_('fat',(.95,.76,.28),rough=.2,coat=.7,bump=.05,mottled=.06); BSm=lambda:F_('bsg',(.38,.62,.24),coat=.4,bump=.2); LIP=lambda:F_('lipase',(.30,.52,.74),bump=.3,nscale=7,coat=.35)
AAC=[(.84,.36,.30),(.36,.62,.80),(.92,.70,.26),(.46,.70,.42),(.70,.48,.76),(.90,.56,.40),(.62,.64,.70)]
AAm=lambda i:F_('aa%d'%(i%7),AAC[i%7],bump=.15,coat=.45)
def hexring(R=.16,m=None):   # one sugar: a six-sided ring of soft beads
    a=np.arange(6)*np.pi/3; return beads(np.column_stack([np.cos(a)*R,0*a,np.sin(a)*R]),R*.62,m or GLUm(),j=.03,l=2)
def bilesalt(s=1.):   # green flat head, two-sided
    return beads(A_([[-.10,0,0],[0,0,0],[.10,0,0],[.17,0,.05]])*s,A_([.062,.066,.062,.045])*s,BSm(),l=2)
def water(s=.055): 
    v,f=ico(2); a=1.82/2; P=[(v*s,F_('wo',(.62,.80,.94),coat=.5)),]; return data(np.vstack([v*s,v*s*.62+[s*.95*math.sin(a),0,s*.95*math.cos(a)],v*s*.62+[-s*.95*math.sin(a),0,s*.95*math.cos(a)]]),np.vstack([f,f+len(v),f+2*len(v)]),F_('wat',(.55,.80,.96),rough=.15,coat=.6,mottled=.03))
class LoopRed:
    def __init__(s,n,x,y,z,R=1.,T=120,seed=1,turns=1):
        r=R3(seed); s.T=T; s.x=x; s.o=[]; me=rbcd(R); P=[]
        for _ in range(n*80):
            if len(P)>=n: break
            p=A_([r.uniform(*x),r.uniform(*y),r.uniform(*z)])
            if all(np.linalg.norm(p-q)>1.75*R for q in P): P.append(p); s.o.append((inst(me),p,r.uniform(0,6,3),r.choice((-1,1))))
        s.k=turns
    def go(s,f):
        L=s.x[1]-s.x[0]
        for o,p,rt,k in s.o: put(o,((p[0]-s.x[0]+L*s.k*f/s.T)%L+s.x[0],p[1],p[2]),rt+A_([0,k*2*np.pi*f/s.T,0]))
class Jaw:   # an enzyme: two soft lobes around a cleft; shut(k)
    def __init__(s,m,R=.55,seed=1):
        s.e=empty(); s.R=R; s.h=[]
        for sg in (1,-1):
            q=R3(seed+sg); th=np.linspace(.35,2.5,7); P=np.column_stack([-np.cos(th)*0+np.sin(th)*-.0+(-.62*np.sin(th*.95)+.35),q.normal(0,.10,7),sg*(.30+.30*np.sin(th))]); P=np.vstack([P,[[-.45,.05,sg*.20],[-.62,-.05,sg*.42],[-.10,.10,sg*.72],[.28,.0,sg*.62],[-.40,.1,sg*.70]]]); h=empty((-.45*R,0,0)); h.parent=s.e; inst(beads(P*R+A_([.45*R,0,0]),q.uniform(.26,.36,len(P))*R,m,l=3),par=h); s.h.append(h)
    def at(s,p,r=(0,0,0),k=0,sc=1.): put(s.e,p,r,sc); s.h[0].rotation_euler=(0,-.42*(1-k),0); s.h[1].rotation_euler=(0,.42*(1-k),0)
