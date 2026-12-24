# film 34 helpers: smooth curves, golden fluid
from scipy.interpolate import splprep,splev
def curve(P,n=300,s=0): P=A_(P,float); t,_=splprep(P.T,s=s,k=3); return A_(splev(np.linspace(0,1,n),t)).T
def arcl(P,n): d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; q=np.linspace(0,d[-1],n); return np.column_stack([np.interp(q,d,P[:,i]) for i in range(3)])
GOLD=lambda:glow('gold',(1.,.62,.10),.55); DROPL=lambda:ball(GOLD(),3,b=.04)
def on(P,u): x=float(np.clip(u,0,1))*(len(P)-1); i=min(int(x),len(P)-2); return P[i]*(1-(x-i))+P[i+1]*(x-i)
