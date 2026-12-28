# mucus of the cervix. 0-110 fertile days: thin mucus, channels, sperm go up; 110-150 progestogen: strands multiply and close; 150-200 sperm are stuck
exec(open(HERE+'/lib.py').read()); r=R3(8); from scipy.interpolate import CubicSpline as CS
def wl(s): return lambda x,z:s*(2.75+.16*np.sin(z*1.3+s)+.10*np.sin(z*3.1))
def col(x,z,d): q=np.column_stack([x,z]); m=nz(q,2,3); c=mix((.90,.54,.52),(.98,.72,.66),np.clip(.5+.5*m,0,1)); e=np.abs(np.abs(x)-np.abs(wl(1)(x,z))); c=paint(c,(np.abs(x)<np.abs(wl(1)(x,z))+.55),(.95,.62,.62)); c=paint(c,(np.abs(x)<np.abs(wl(1)(x,z))+.55)*(np.abs(((z*3.1)%1)-.5)>.44),(.74,.34,.40)); return paint(c,(np.abs(((z*3.1)%1)-.5)<.22)*(np.abs(e-.36)<.13)*(np.abs(x)<np.abs(wl(1)(x,z))+.55),(.34,.12,.32))
section((-4.6,4.6),lambda x,y:0*x+8.5,-8.5,col,y=-.5,nx=460,nz_=700,back=3.,hole=lambda x,z:np.abs(x)<np.abs(wl(1)(x,z)))
zz=np.linspace(-8.5,8.5,120)
for s in (-1,1): Z_,Y_=np.meshgrid(zz,np.linspace(-.5,3,30),indexing='ij'); x_=wl(s)(0,Z_.ravel()); V=np.column_stack([x_+s*.10*np.sin(Y_.ravel()*4+Z_.ravel()*2),Y_.ravel(),Z_.ravel()]); obj(V,grid(120,30) if s>0 else grid(120,30)[:,::-1],F_('epi',(.95,.58,.56),bump=.45,nscale=5,coat=.5))
bk=cmesh('bk',A_([[-4,2.6,-9],[4,2.6,-9],[-4,2.6,9],[4,2.6,9]],float),A_([[0,1,3,2]]),np.tile(A_([.40,.15,.17]),(4,1)),vmat('bkm',rough=.6,bump=.1))
ma=see('mua',(.80,.90,.97),.34,rough=.12,coat=.8); mb=F_('mub',(.90,.86,.70),rough=.22,bump=.05,coat=.6,mottled=.1); T=[]; t=np.linspace(-8,8,150)
for i in range(64):
    thick=i>=22; x0=r.uniform(-2.6,2.6); y0=r.uniform(-.5,1.7) if thick else r.uniform(.1,2.); a,b,p,q=r.uniform(.12,.30),r.uniform(.5,1.1),r.uniform(0,6),r.uniform(0,6); wv=(.75 if thick else .0); P=np.column_stack([x0+a*np.sin(t*b+p)+wv*np.sin(t*(1.1+.5*r.uniform())+q),y0+.2*np.sin(t*.8+q)+wv*.4*np.cos(t*1.3+p),t]); P[:,0]=np.clip(P[:,0],-2.7,2.7); T.append((inst(tubedr(P,r.uniform(.022,.045) if not thick else r.uniform(.035,.075),mb if thick else ma,7)),thick,r.uniform(),r.uniform(0,6)))
XL=A_([-1.9,-.95,.0,.95,1.9]); ME=spermd(.95); SP=[(inst(ME[0]),i%5,r.uniform(),r.uniform(-1,1,4),r.uniform(.85,1.2)) for i in range(34)]
view=std((.5,-13.0,.9),(0,0,.45),fs=2.6)
def frame(f):
    g=ss(f,104,150)
    for o,th,u,p in T:
        if th: k=ss(f,102+30*u,122+30*u); put(o,(.0,0,.10*math.sin(f*.03+p)),s=(1,1,1)); o.scale=(1,1,1); o.location=(0,3.2*(1-k),0); hide(o,k<=.0)
        else: put(o,(.05*math.sin(f*.04+p),0,.0))
    for i,(o,l,u,v,sp) in enumerate(SP):
        tm=lambda f_:np.interp(f_,[0,112,152,400],[0,112,126,128]); s_=tm(f)*.062*sp; L=13.5; z=((u*L+s_)%L)-6.9; ph=z*1.15+v[1]*3; x=XL[l]+.30*v[0]+.20*np.sin(ph); an=math.atan2(1,.20*1.15*math.cos(ph)); act=1-.86*g; stuck=g*(.75*v[2]); beat(o,ME,(f if f<112 else 112+(f-112)*act),u*5,1.35*sp); put(o,(x+.03*g*math.sin(f*.5+i),.0+.55*v[3]*(1-.6*g)-.3-.35*g,z),(0,-an+stuck+.10*g*math.sin(f*.35+i),.5*v[2]*0))
