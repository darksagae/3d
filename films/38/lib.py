# film 38 helpers
from scipy.interpolate import splprep,splev
def curve(P,n=300,s=0): P=A_(P,float); t,_=splprep(P.T,s=s,k=min(3,len(P)-1)); return A_(splev(np.linspace(0,1,n),t)).T
def arcl(P,n): d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; q=np.linspace(0,d[-1],n); return np.column_stack([np.interp(q,d,P[:,i]) for i in range(3)])
def on(P,u): x=float(np.clip(u,0,1))*(len(P)-1); i=min(int(x),len(P)-2); return P[i]*(1-(x-i))+P[i+1]*(x-i)
def lerp(f,K): t,v=zip(*K); i=int(np.clip(np.searchsorted(t,f)-1,0,len(t)-2)); return v[i]+(v[i+1]-v[i])*float(sm((f-t[i])/(t[i+1]-t[i]+1e-9)))
def cen(me): V=A_([v.co for v in me.vertices]); me.vertices.foreach_set('co',(V-(V.max(0)+V.min(0))/2).astype(np.float32).ravel()); return me
