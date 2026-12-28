# film 16 kit: loops that close, packing, a dark veil, platelets that wake up
def pack(n,rad,x,z,seed,avoid=None,it=400):   # soft circles pushed apart until they lie side by side
    r=R3(seed); R=A_(rad); P=np.column_stack([r.uniform(*x,n),r.uniform(*z,n)])
    for _ in range(it):
        D=P[:,None]-P[None]; d=np.linalg.norm(D,axis=2)+np.eye(n)*9; o=np.clip((R[:,None]+R[None])*1.0-d,0,None); P+=(D/d[...,None]*o[...,None]).sum(1)*.32
        if avoid: P+=avoid(P,R)
        P[:,0]=np.clip(P[:,0],*x); P[:,1]=np.clip(P[:,1],*z)
    D=np.linalg.norm(P[:,None]-P[None],axis=2)+np.eye(n)*9; ks=[]
    for i in np.argsort(-R):
        if all(D[i,j]>(R[i]+R[j])*.86 for j in ks): ks.append(i)
    return P,sorted(ks)
def closeloop(TV,m=3):   # cell i and cell i+m look the same, so moving m spacings closes the loop exactly
    n=round(TV.per/TV.sp); assert n%m==0,n; out=[]
    for k in range(0,len(TV.c),n):
        ch=TV.c[k:k+n]
        for i,c in enumerate(ch): q=ch[i%m]; out.append((c[0],q[1],q[2],q[3],q[4],c[5]))
    TV.c=out
def fog(y,a=.5,col=(.030,.010,.013)):   # dark veil that pushes the crowd behind it back
    m=see(f'fog{y}',col,a,rough=1.,coat=0); m.node_tree.nodes['Principled BSDF'].inputs['Specular IOR Level'].default_value=0; return obj([[-14,y,-16],[14,y,-16],[14,y,16],[-14,y,16]],[[0,1,2,3]],m)

PCOL=(.88,.66,.74); PM=lambda:F_('plt',PCOL,bump=.35,nscale=8,coat=.2); v3_,f3_=ico(4)
class Plt:   # platelet: k=0 smooth disc, k=1 awake with arms. Same points, so it changes without a jump
    def __init__(s,seed=1,R=.26,m=None,arms=9,l=1.0):
        q=R3(seed+50); d=q.normal(0,1,(arms,3)); d/=np.linalg.norm(d,axis=1)[:,None]; a=q.uniform(.5,1.1,arms)*l; c=v3_@d.T; s.A=v3_*A_([.92,.92,.62])*(1+.10*nz(v3_,2.6,seed)+(a*np.exp((c-1)/.010)).sum(1)+(.35*np.exp((c-1)/.05)).sum(1)*.5)[:,None]*R; s.D=v3_*A_([1.05,1.05,.36])*(1+.03*nz(v3_,2.,seed))[:,None]*R; s.o=obj(s.D,f3_,m or PM()); s.k=0
    def set(s,p,r=(0,0,0),k=0,sc=1.,hide=False):
        if abs(k-s.k)>1e-4: setv(s.o,s.D*(1-k)+s.A*k); s.k=k
        put(s.o,p,r,sc,hide=hide)
ST=lambda t:t*t*(3-2*t)
