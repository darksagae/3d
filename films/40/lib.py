# film 40 helpers
from scipy.interpolate import splprep,splev
def curve(P,n=300,s=0): P=A_(P,float); t,_=splprep(P.T,s=s,k=min(3,len(P)-1)); return A_(splev(np.linspace(0,1,n),t)).T
def arcl(P,n): d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; q=np.linspace(0,d[-1],n); return np.column_stack([np.interp(q,d,P[:,i]) for i in range(3)])
def on(P,u): x=float(np.clip(u,0,1))*(len(P)-1); i=min(int(x),len(P)-2); return P[i]*(1-(x-i))+P[i+1]*(x-i)
TBM=lambda:F_('tb',(.78,.12,.30),bump=.25,nscale=8,coat=.5)   # the rods are pink-red, as in the Ziehl-Neelsen stain
def tbrod(L=.34,R=.055,bend=.05,m=None): return rodd(L,R,m or TBM(),bend)
