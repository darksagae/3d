# chest X ray from the front, computed from the real lungs and heart. 0-30 normal, 30-90 heart widens, 80-130 upper vessels fill, 120-180 haze from the middle, 170-225 fluid hides the corners
exec(open(HERE+'/emlib.py').read()); from scipy.ndimage import gaussian_filter as GF_,map_coordinates as MC_
Q=np.load(HERE+'/xray.npz'); LU=GF_(Q['lung'].astype(float),1.0); BR=Q['bro'].astype(float); TR_=GF_(Q['tra'].astype(float),1.); HE=Q['heart'].astype(float); x0,z0,h=Q['meta']; nx,NZ=LU.shape; o,_,_=screen(nx,NZ,-192*.0262,192*.0262,-256*.0262,288*.0262); X,Z=np.meshgrid(x0+h*np.arange(nx),z0+h*np.arange(NZ),indexing='ij')
LM=sm(GF_((LU>4).astype(float),1.5)*1.6-.3); ax=np.abs(X); lat=np.interp(Z,z0+h*np.arange(NZ),GF_(np.array([ax[:,j][LU[:,j]>4].max() if (LU[:,j]>4).any() else 0 for j in range(NZ)]),6)+16)
lat=172+0*Z-125*sm((Z-1398-.0*ax)/34); lat=GF_(lat,(0,6)); body=np.clip(1-(ax/(lat+10))**6,0,1)**.5
rib=0*X
for k in range(10):       # back part runs almost level, front part slopes down to the middle
    zt=1405-26.*k; w=118*np.sin(np.pi*(.22+.36*min(1,k/6.)))**1.0+8; t=np.clip(ax/w,0,1); zb=zt+13*np.sin(np.pi*t*.8)-34*t**3; d=np.abs(Z-zb)/5.6; b=(ax>16)&(ax<w); rib+=b*(np.clip(1-d**6,0,1)*.45+.55*np.exp(-((d-.88)/.16)**2))*(1-.3*t)
    if k<8: zf=zt-36-62*(1-t)-10*k*.6; d=np.abs(Z-zf)/6.5; b=sm((ax-46)/22)*(ax<w); rib+=.55*b*(np.clip(1-d**6,0,1)*.5+.5*np.exp(-((d-.88)/.18)**2))
cl=np.zeros_like(X); zc=1408+.16*(ax-20)+9*np.sin((ax-20)/38.); d=np.abs(Z-zc)/6.; cl=((ax>14)&(ax<150))*(np.clip(1-d**6,0,1)*.6+.5*np.exp(-((d-.85)/.18)**2))
sp=np.exp(-(ax/17.)**8)*(.72+.28*np.cos((Z-1400)/22.*2*np.pi)**2); rib=GF_(rib,.8); cl=GF_(cl,.8)
VS=GF_(np.clip(BR,0,9)**.8,.9); hil=np.exp(-(((ax-34)/30)**2+((Z-1262)/46)**2)); up=sm((Z-1262)/60); n1=nz(np.stack([X.ravel(),Z.ravel()],1),.09,3).reshape(X.shape); n2=nz(np.stack([X.ravel(),Z.ravel()],1),.35,5).reshape(X.shape); hx,hz=8.,1235.
r_=np.random.default_rng(4); TB=np.zeros_like(X)       # fine vessels that fan out from the root of each lung
for s_ in (-1,1):
    for j in range(46):
        a=r_.uniform(-1.35,1.45); L_=r_.uniform(60,120); t=np.linspace(0,1,150); px=s_*(26+np.cos(a)*L_*t*.85); pz=1262+np.sin(a)*L_*1.15*t+6*np.sin(t*3+j)*t; i=((px-x0)/h).astype(int); q=((pz-z0)/h).astype(int); ok=(i>1)&(i<nx-2)&(q>1)&(q<NZ-2)
        for i_,q_,w_ in zip(i[ok],q[ok],(1.6*(1-t)+.25)[ok]): TB[i_-1:i_+2,q_-1:q_+2]=np.maximum(TB[i_-1:i_+2,q_-1:q_+2],w_)
TB=GF_(TB,1.)*LM; hs0=GF_(HE,1.2)
view=std((0,-20,0),(0,0,-.35),lens=52,fs=60,bg=(0,0,0))
def frame(f):
    g=1+.42*ss(f,30,90); v=ss(f,80,130); w=ss(f,120,182); c=ss(f,168,228)
    u=(X-hx)/np.where(X>hx,1+(g-1)*1.12,1+(g-1)*.62)+hx; w_=(Z-hz)/(1+(g-1)*.40)+hz+ (g-1)*9; hs=MC_(HE,[(u-x0)/h,(w_-z0)/h],order=1); hs=GF_(hs,1.2)
    air=LM*np.clip(LU/150.,0,1)**.55*(1-.82*hs)*(1-.25*(hs0>.5)*(hs<.5)*0)
    ves=(.018*VS+.105*TB)*(1+v*(1.15*up+.25))
    ed=w*np.clip(1.05*np.exp(-(((ax-44)/44)**2+((Z-1258)/62)**2))*(1+.28*n1+.14*n2),0,1)
    lev=1128+66*c+26*c*sm((ax-60)/70); fl=c*sm((lev-Z)/16)*sm((ax-30)/40)
    A_ir=air*(1-.72*ed)*(1-.93*fl)
    I=body*(.72-.56*A_ir)+ves*air*.8+(.27*rib*(.22+.78*air))*body+.13*cl*body+.11*sp*body-.10*np.clip(TR_/16.,0,1)*(Z>1290)+.02*n2*0
    I=I*sm((170-ax)/3)*sm((Z-1078)/3)*sm((1440-Z)/3); I=np.clip(I,0,1)**2.0; setc(o,np.stack([I*.86,I*.95,I*1.02],-1).reshape(-1,3))
