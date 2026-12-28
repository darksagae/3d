# Film 41 kit: the oesophagus, opened from the front, and small helpers
fib=lambda n:(lambda i:(lambda ph,th:np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]))(np.arccos(1-2*i/n),np.pi*(1+5**.5)*i))(np.arange(n)+.5)
def spread(n,box,dmin,seed,tries=80):
    r=R3(seed); P=[]
    for _ in range(n*tries):
        if len(P)>=n: break
        p=A_([r.uniform(*b) for b in box])
        if all(np.linalg.norm(p-q)>dmin for q in P): P.append(p)
    return A_(P)
def rebuild(o,P,rr,n):   # give a tube a new path
    me=tubed(np.asarray(P,float),rr,o.data.materials[0],n); V=np.empty(len(me.vertices)*3); me.vertices.foreach_get('co',V); setv(o,V.reshape(-1,3)); bpy.data.meshes.remove(me)
def ramp(m,c,mot=.25): R_=[n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements; R_[1].color=(*[float(q) for q in c],1); R_[0].color=(*[float(q)*(1-mot) for q in c],1)
mixc=lambda a,b,u:tuple(float(q) for q in A_(a)*(1-u)+A_(b)*u)
lerp=lambda a,b,u:A_(a)*(1-u)+A_(b)*u
PINK=(.86,.55,.48); STOM=(.72,.25,.20)
class Eso:   # go(q,col): q = inner radius on the grid (U across, Z down), col = colour of each point
    def __init__(s,zr=(-7,7),NU=260,NZ=560,L=((.10,(.90,.62,.54)),(.13,(.93,.80,.68)),(.24,(.62,.21,.18))),ns=6,bump=.10):
        s.u=np.linspace(-1.62,1.62,NU); s.z=np.linspace(*zr,NZ); s.U,s.Z=np.meshgrid(s.u,s.z,indexing='ij'); s.n=(NU,NZ); s.ET=sm((1.62-np.abs(s.U))/.20); s.N1=nz(np.stack([s.U*2,s.Z],-1).reshape(-1,2),1.6,3).reshape(s.U.shape); s.N2=nz(np.stack([s.U*2,s.Z],-1).reshape(-1,2),7,5).reshape(s.U.shape)
        s.i=obj(np.zeros((NU*NZ,3)),grid(NU,NZ),vmat('eso',rough=.33,bump=bump,ns=ns,coat=.5,mott=.08)); s.i.data.color_attributes.new('c','FLOAT_COLOR','POINT'); s.o=obj(np.zeros((NU*NZ,3)),grid(NU,NZ)[:,::-1],F_('mus',(.60,.20,.17),bump=.5,nscale=6,mottled=.2)); s.w=sum(a for a,_ in L); s.iz=np.arange(0,NZ,4); s.E=[]
        for k in (0,-1):
            a=0
            for j,(w,c) in enumerate(L): s.E.append((k,a+w/2,w/2*1.1,tube(np.c_[0*s.iz,0*s.iz,s.iz*.01],.1,F_('lay%d'%j,c,bump=.35,coat=.3),10))); a+=w
    def base(s): return np.broadcast_to(A_(PINK),(s.U.size,3))*(1+.05*s.N1.ravel()+.02*s.N2.ravel())[:,None]
    def folds(s,k=.10,f=10): return s.ET*k*np.sin(s.U*f+.5*np.sin(s.Z*.8)+.3*s.N1)   # long folds of the empty tube
    def go(s,q,col,out=None,cx=0.):
        q=np.broadcast_to(np.asarray(q,float),s.U.shape) if np.ndim(q)==2 else np.broadcast_to(np.asarray(q,float)[None],s.U.shape); q0=.5*(q[0]+q[-1]); ro=q0+s.w if out is None else out; ro=np.broadcast_to(np.asarray(ro,float),s.z.shape)
        cx=np.broadcast_to(np.asarray(cx,float),s.z.shape); setv(s.i,np.stack([cx+q*np.sin(s.U),q*np.cos(s.U),s.Z],-1).reshape(-1,3)); setv(s.o,np.stack([cx+ro*np.sin(s.U),ro*np.cos(s.U),s.Z],-1).reshape(-1,3)); setc(s.i,np.clip(col,0,1))
        for k,a,r_,o in s.E: e=q[k][s.iz]; f=(ro[s.iz]-e)/s.w; rr=e+a*f; sg=1 if k else -1; rebuild(o,np.c_[cx[s.iz]+sg*rr*math.sin(1.62),rr*math.cos(1.62)-.01,s.z[s.iz]],r_*np.maximum(f,.3),10)
def backwall(c=(.36,.12,.11),y=5.): obj(A_([[-13,y,12],[13,y,12],[13,y,-14],[-13,y,-14]]),A_([[0,1,2],[0,2,3]]),F_('bwl',c,rough=.75,bump=.3,nscale=1.6,mottled=.35,coat=0.))
def lump(seed,R,m,b=.16,l=4,s=(1,1,1),fr=2.2): v,f=ico(l); return data(v*A_(s)*R*(1+b*nz(v,fr,seed)+.05*nz(v,7,seed+1))[:,None],f,m)
def eosino(R=.5,seed=1): return Cell(R,seed,mem=F_('eom',(.86,.58,.60),bump=.3),cyt=F_('eoc',(.94,.76,.74),rough=.5),nuc=((-.32,.10,.30,.27,0),(.30,.12,.30,.27,0)),nuccol=(.36,.16,.46),gran=((F_('eog',(.90,.28,.14),coat=.6),46,.055,.085),),l=4)
