# film 50 shared molecules. glucose = white six-bead ring; insulin = amber; glucagon not shown
def glucd(s=.055): a=np.arange(6)/6*2*np.pi; return beads(np.column_stack([np.cos(a)*s*1.7,0*a,np.sin(a)*s*1.7]),s,F_('glu',(.95,.93,.88),rough=.3,coat=.4,mottled=.05),l=2)
def insd(s=.13): return beads(A_([[0,0,0],[.9,.1,.2],[-.8,0,.4],[.2,.2,-.9],[.1,-.3,.9]])*s,s*.8,glow('ins',(.98,.62,.10),.35),l=2)
class Dots:   # many small things, each with a start place and a phase
    def __init__(s,me,n,x,y,z,seed=1): r=R3(seed); s.o=[(inst(me),A_([r.uniform(*x),r.uniform(*y),r.uniform(*z)]),r.uniform(0,6,3),r.uniform()) for _ in range(n)]
    def go(s,f,k=1.,a=.16):
        for i,(o,p,ph,u) in enumerate(s.o): put(o,p+a*np.sin(2*np.pi*f/120*(1+i%2)+ph),ph+[0,2*np.pi*f/120,0],s=max(1e-3,min(1,k*len(s.o)-i)))
