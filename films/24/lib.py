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
