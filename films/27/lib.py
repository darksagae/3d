# smooth body shapes: copied from agent 9, films/64/lib.py
from skimage.measure import marching_cubes as _mc
def _cap(P,a,b,ra,rb):   # tapering capsule
    a,b=A_(a,float),A_(b,float); d=b-a; t=((P-a)@d/(d@d+1e-12)).clip(0,1); return np.linalg.norm(P-a-t[...,None]*d,axis=-1)-(ra+(rb-ra)*t)
def _ell(P,c,r): q=(P-A_(c,float))/A_(r,float); k=np.linalg.norm(q,axis=-1); return (k-1)*min(r)
def smin(a,b,k): h=np.clip(.5+.5*(b-a)/k,0,1); return b*(1-h)+a*h-k*h*(1-h)
def sdfmesh(fn,lo,hi,h):
    """mesh of fn(P)<0 inside a box; a coarse pass finds the shell, so the fine grid is only computed near the surface"""
    n=[int(np.ceil((b-a)/h/4))*4+1 for a,b in zip(lo,hi)]; ax=[a+h*np.arange(m) for a,m in zip(lo,n)]; H=4; C=np.stack(np.meshgrid(*[x[::H] for x in ax],indexing='ij'),-1); D=fn(C.reshape(-1,3)).reshape(C.shape[:3])
    from scipy.ndimage import zoom,map_coordinates
    I=np.stack(np.meshgrid(*[np.arange(m)/H for m in n],indexing='ij'),0); F=map_coordinates(D,I.reshape(3,-1),order=1).reshape(n); near=np.abs(F)<h*H*1.5; G=np.stack(np.meshgrid(*ax,indexing='ij'),-1); F[near]=fn(G[near]); V,T,_,_=_mc(F,0.); return V*h+A_(lo),T
# enzyme with a pocket that closes, substrate in two halves
E1=F_('ea',(.36,.54,.62),bump=.35,nscale=5,coat=.35); E2=F_('eb',(.28,.44,.56),bump=.35,nscale=5,coat=.35); sA=F_('sa',(.94,.62,.20),bump=.1,coat=.5); sB=F_('sb',(.88,.30,.34),bump=.1,coat=.5); dr=F_('drg',(.60,.28,.72),bump=.1,coat=.5); al=F_('alo',(.80,.18,.16),bump=.15,coat=.5); hot=ball(glow('hot',(1.,.85,.45),1.6),2)
def jaw_(sd,m,seed):   # one half of the enzyme with half of the pocket at the top
    q=R3(seed); P=[]; R_=[]
    for a in np.linspace(-1.45,1.35,9): P.append([sd*(.62+.52*math.cos(a*.75)),.15,.95*math.sin(a)-.35]); R_.append(.44+.06*q.normal())
    for a in np.linspace(-1.2,1.1,7): P.append([sd*(.40+.40*math.cos(a*.7)),.75,.85*math.sin(a)-.35]); R_.append(.46)
    for a in np.linspace(-1.3,.2,5): P.append([sd*(.42+.3*math.cos(a)),-.10,.85*math.sin(a)-.55]); R_.append(.36)
    P+= [[sd*.30,.1,-1.15],[sd*.35,.5,-1.05]]; R_+=[.46,.46]; return beads(P,np.abs(R_),m,j=.09,l=4)
JL,JR=jaw_(-1,E1,3),jaw_(1,E2,4); sub=beads([[-.24,0,0],[-.10,0,.10],[-.36,0,.12],[-.30,-.05,-.15]],[.17,.14,.12,.12],sA,l=3); suB=beads([[.24,0,0],[.10,0,.10],[.36,0,.12],[.30,-.05,-.15]],[.17,.14,.12,.12],sB,l=3)
drug=beads([[-.24,0,0],[-.10,0,.10],[-.36,0,.12],[-.30,-.05,-.15],[.24,0,0],[.10,0,.10],[.36,0,.12],[.34,-.03,-.16],[.52,0,.02]],[.17,.14,.12,.12,.17,.14,.12,.13,.12],dr,l=3); allo=beads([[0,0,0],[.20,0,.12],[-.18,0,.10],[.05,-.05,-.18]],[.19,.14,.14,.13],al,l=3)
class Enz:
    def __init__(s,p,sc=1.): s.e=empty(p); s.p=A_(p,float); s.k=sc; s.e.scale=(sc,)*3; s.l,s.r=inst(JL,par=s.e),inst(JR,par=s.e)
    def pose(s,c,bend=0,f=0): a=.16-.24*c; put(s.l,(-.05-.10*(1-c),0,0),(0,-a-.55*bend,0)); put(s.r,(.05+.10*(1-c),0,0),(0,a-.25*bend,0)); s.e.rotation_euler=(0,.03*math.sin(f*.04+s.p[0]*3),0)
class Sub:   # substrate made of two halves
    def __init__(s): s.a,s.b=inst(sub),inst(suB)
    def at(s,p,rt,k,gap=0,hid=False,ga=None):
        R_=rot(rt)
        for o,sd in ((s.a,-1),(s.b,1)): d=(A_([sd*gap,0,0]) if ga is None else ga[0 if sd<0 else 1]); put(o,p+(R_@A_([sd*gap,0,0]) if ga is None else d),rt,s=k,hide=hid)
PK=A_([0,-.62,.16])   # middle of the pocket
def cycle(E,S,u,f,frm,to1,to2,k=1.,spin=0.):   # u 0..1: come, close, break, leave
    q=E.p+PK*E.k; c=ss(u,.26,.38)*(1-ss(u,.58,.70)); E.pose(c,0,f); come=ss(u,0,.26); lv=ss(u,.66,1.); br=ss(u,.46,.54); rt=A_([0,spin*(1-come)+.35*math.sin(u*40)*(ss(u,.38,.44)-ss(u,.50,.56))*.25,0]); p=frm+(q-frm)*come; g=.10*br; g1=A_([-g*E.k,0,0])+(to1-q)*lv; g2=A_([g*E.k,0,0])+(to2-q)*lv; al_=min(1,ss(u,0,.05),1-ss(u,.94,1.)); S.at(p,rt,max(1e-3,k*E.k*al_),ga=(g1,g2),hid=al_<=0); return c,q,br
