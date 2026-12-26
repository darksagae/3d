# lower leg and foot, and a thumb: smooth shapes built from tapered capsules (own model). Skin is dark brown
from skimage.measure import marching_cubes
def caps_sdf(P,L,k=.28):
    d=None
    for a,b,ra,rb,sy in L:
        a,b=A_(a,float),A_(b,float); q=P-a; v=b-a; t=np.clip((q@v)/(v@v+1e-9),0,1); e=q-t[...,None]*v; e=e*A_([1,1/sy,1]); g=np.linalg.norm(e,axis=-1)-(ra+(rb-ra)*t)
        if d is None: d=g
        else: h=np.clip(.5+.5*(d-g)/k,0,1); d=d*(1-h)+g*h-k*h*(1-h)
    return d
def relax(v,f,n=8):  # evens out the tiny triangles, keeps the volume
    from scipy.sparse import coo_matrix,diags
    e=np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]); A=coo_matrix((np.ones(len(e)*2),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(v),)*2).tocsr(); A.data[:]=1; L=diags(1/np.asarray(A.sum(1)).ravel())@A
    for i in range(n): v=v+.55*(L@v-v); v=v-.57*(L@v-v)
    return v
def solid(L,lo,hi,st,k=.28,sub=None):
    ax=[np.arange(a,b,st) for a,b in zip(lo,hi)]; P=np.stack(np.meshgrid(*ax,indexing='ij'),-1); d=caps_sdf(P,L,k)
    if sub is not None: d=sub(P,d)
    v,f,n,_=marching_cubes(d.astype(np.float32),0.,spacing=(st,)*3); v=v+A_(lo); v=relax(v,f)
    q=v[f]; vol=np.einsum('ij,ij->',q[:,0]-v.mean(0),np.cross(q[:,1]-v.mean(0),q[:,2]-v.mean(0))); f=f if vol>0 else f[:,::-1]; N=np.zeros_like(v); c=np.cross(v[f][:,1]-v[f][:,0],v[f][:,2]-v[f][:,0])
    for i in range(3): np.add.at(N,f[:,i],c)
    N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; i=cKDTree(v).query(v,k=24)[1]; N=N[i].mean(1); N=N[i].mean(1); N/=np.linalg.norm(N,axis=1)[:,None]; return v.astype(float),f,N
LEG=[((.30,0,12.),(.10,0,9.4),1.25,.98,1),((.10,0,9.4),(.55,.02,7.2),.98,1.12,1),((.55,.02,7.2),(.42,0,5.6),1.14,.96,1),((.42,0,5.6),(.12,0,2.9),.94,.60,1),((-.22,0,9.0),(-.10,0,3.),.72,.42,1),((.12,0,2.9),(.05,0,1.5),.60,.60,1),((.55,0,3.0),(.80,0,1.1),.20,.32,.8),((.62,0,.62),(.66,0,.75),.58,.60,.92),((.05,0,1.30),(-1.5,-.12,.84),.62,.50,1.0),((.3,.18,.50),(-2.2,.42,.36),.44,.34,1.1),((-1.4,-.10,.78),(-2.45,-.10,.50),.50,.36,1.5),((-2.3,-.45,.44),(-2.6,-.50,.42),.40,.38,1),((.10,-.58,1.42),(.02,-.56,1.36),.25,.23,1),((.22,.56,1.22),(.18,.55,1.15),.24,.23,1)]
TOE=[(-.62,.27,-3.55,.31),(-.16,.19,-3.62,.23),(.18,.18,-3.46,.22),(.48,.17,-3.24,.21),(.76,.17,-2.98,.21)]
def legsub(P,d):      # toes are joined with a sharp crease between them
    for y,r_,x,_ in TOE: d=np.minimum(d,caps_sdf(P,[((-2.45,y*.80,.40),(x+.42,y,r_+.16),r_*1.12,r_*.86,1),((x+.40,y,r_+.15),(x+.06,y,r_+.03),r_*.88,r_*1.02,1.05)],.10))
    return d
SKIN=A_([.185,.088,.052])
def legmesh(st=.06): return solid(LEG,(-4.6,-1.75,-.25),(2.2,1.75,11.),st,.22,legsub)
def legcol(V,seed=1): n=nz(V,1.1,seed); m=nz(V,5.,seed+2); c=np.tile(SKIN,(len(V),1))*(1+.10*n+.05*m)[:,None]; so=1-sm((V[:,2]-.10)/.32); c=paint(c,so*.8,(.62,.36,.25)); return c
def swellf(V): z=V[:,2]; return (.30*np.exp(-((z-1.9)/1.5)**2)+.20*np.exp(-((z-4.3)/2.0)**2)+.17*np.exp(-((V[:,0]+1.5)/1.0)**2)*(z>.35)*(z<1.8)*sm((V[:,0]+2.75)/.7)*np.clip((z-.35)/.5,0,1))*np.clip((z-.12)/.4,0,1)*sm((V[:,0]+2.85)/.8)
def nails(par=None):
    nm=F_('nail',(.40,.23,.17),bump=.05,mottled=.05,coat=.7,rough=.22); v,f=ico(3); return [inst(data(v*A_([.62*r_,.60*r_,.16*r_]),f,nm),(x+.02,y,.03+r_+r_*.88),(0,-.42,0),par=par) for y,r_,x,_ in TOE]
