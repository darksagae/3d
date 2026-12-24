# film 50 shared molecules. glucose = white six-bead ring; insulin = amber; glucagon not shown
def glucd(s=.055): a=np.arange(6)/6*2*np.pi; return beads(np.column_stack([np.cos(a)*s*1.7,0*a,np.sin(a)*s*1.7]),s,F_('glu',(.95,.93,.88),rough=.3,coat=.4,mottled=.05),l=2)
def insd(s=.13): return beads(A_([[0,0,0],[.9,.1,.2],[-.8,0,.4],[.2,.2,-.9],[.1,-.3,.9]])*s,s*.8,glow('ins',(.98,.62,.10),.35),l=2)
class Dots:   # many small things, each with a start place and a phase
    def __init__(s,me,n,x,y,z,seed=1): r=R3(seed); s.o=[(inst(me),A_([r.uniform(*x),r.uniform(*y),r.uniform(*z)]),r.uniform(0,6,3),r.uniform()) for _ in range(n)]
    def go(s,f,k=1.,a=.16):
        for i,(o,p,ph,u) in enumerate(s.o): put(o,p+a*np.sin(2*np.pi*f/120*(1+i%2)+ph),ph+[0,2*np.pi*f/120,0],s=max(1e-3,min(1,k*len(s.o)-i)))
def fattyd(s=.06): x=np.arange(9)-4; return data(np.vstack([ico(2)[0]*s*(1 if i<8 else 1.35)+A_([k*s*1.35,0,s*.55*(-1)**i]) for i,k in enumerate(x)]),np.vstack([ico(2)[1]+i*len(ico(2)[0]) for i in range(9)]),F_('fa',(.98,.80,.22),coat=.35,rough=.3))
def ketd(s=.07): return beads(A_([[-1.5,0,0],[-.5,0,.7],[.5,0,0],[1.5,0,.6]])*s*1.1,s,glow('ket',(.96,.24,.12),.35),l=2)
def mito(L=.75,R=.34,seed=1):   # cut mitochondrion with folds
    v,f=ico(4); V=v*A_([L,R,R])*(1+.03*nz(v,4,seed))[:,None]; k=v[:,1]>-.25; e=empty(); inst(data(V,f[k[f].all(1)],F_('mo',(.70,.28,.20),bump=.35)),par=e); a=np.linspace(0,2*np.pi,90); q=np.linspace(0,1,20); X=(q[:,None]*np.cos(a)*L*.955).ravel(); Z=(q[:,None]*np.sin(a)*R*.955).ravel(); w=np.sin(X/L*17+2.2*np.sign(Z)*0+.5*np.sin(Z/R*3)); D=q.repeat(90); c=mix((.96,.66,.46),(.62,.20,.16),np.clip((w-.1)*3,0,1)*(np.abs(Z)/R<.78+.1*np.sin(X*30))*(D<.93)); _n[0]+=1; o=cmesh(f'mi{_n[0]}',np.column_stack([X,-.25*R+0*X-.02*w,Z]),grid(20,90),c,vmat('mitf',rough=.5,bump=.1)); o.parent=e; return e
