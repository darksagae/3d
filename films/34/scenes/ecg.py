# the heart's trace on a dark screen. MODE low: 0..59 normal loop, 60..100 potassium falls, 100..159 loop. MODE high: 0..59 normal loop, 60..95 tall T, 105..150 first wave gone and spike wide, 150..209 loop, 210..250 calcium: normal again
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','low'); scr=F_('scr',(.010,.030,.034),bump=.03,rough=.95,coat=0,mottled=.1); obj(A_([[-14,.5,-14],[14,.5,-14],[14,.5,14],[-14,.5,14]],float),A_([[0,1,2,3]]),scr)
gm=F_('grd',(.03,.12,.12),bump=0,mottled=0); [tube(A_([[x,.42,-9],[x,.42,9]],float),.010 if i%5 else .022,gm,6) for i,x in enumerate(np.arange(-6,6.1,.4))]; [tube(A_([[-7,.42,z],[7,.42,z]],float),.010 if i%5 else .022,gm,6) for i,z in enumerate(np.arange(-6.,6.1,.4))]
g=lambda x,c,w:np.exp(-((x-c)/w)**2)
def beat(x,lo,hi1,hi2):   # x 0..1 inside one beat
    w=1+1.9*hi2; q=.02+.06*hi2; y=.17*(1-hi2)*(1-.35*hi1)*g(x,.17,.032)-.14*g(x,.335-.02*hi2,.011*w)+1.75*(1-.42*hi2)*g(x,.36,.014*w)-.42*(1+.3*hi2)*g(x,.392+q*.55,.014*w)
    T=.36*(1-.62*lo)*(1-hi1)*(g(x,.63,.062)+0)+1.35*hi1*(1-.35*hi2)*g(x,.60+.02*hi2,.036*(1+.9*hi2)); return y+T+.30*lo*g(x,.82,.040)-.07*lo*g(x,.50,.05)
XS=np.linspace(-4.2,4.2,2600); PB=2.75; tm=glow('trace',(.18,1.,.62),3.0); tm2=glow('trace2',(.10,.9,.55),.5); Z0=.55; O=None; BM=None
view=std((.0,-12,.6),(0,0,.55),fs=60,bg=(.01,.02,.02)); th=np.linspace(0,2*np.pi,9)
def ribbon(z,rad): P=np.column_stack([XS,0*XS,z]); T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.column_stack([-T[:,2],0*z,T[:,0]]); return (P[:,None]+rad*(np.cos(th)[None,:,None]*N[:,None]+np.sin(th)[None,:,None]*A_([0,1,0]))).reshape(-1,3)
LN=obj(ribbon(0*XS,.05),grid(len(XS),9),tm)
def frame(f):
    lo=ss(f,60,100) if MD=='low' else 0; back=ss(f,212,248); h1=ss(f,60,95)*(1-back) if MD=='high' else 0; h2=ss(f,105,150)*(1-back) if MD=='high' else 0
    u=(XS/PB+f/30.)%1; z=beat(u,lo,h1,h2); setv(LN,ribbon(Z0-.3+z*1.25,.042))
