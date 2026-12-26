# a finger of the placenta in the mother's blood. germs cross its skin and enter the child's vessel. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(5); from scipy.interpolate import CubicSpline as CS
def cap(p,a,b,ra,rb): p=p-A_(a); d=A_(b)-A_(a); t=np.clip((p@d)/(d@d),0,1); return np.linalg.norm(p-t[:,None]*d,axis=1)-(ra+(rb-ra)*t)
VL=[((-.15,9),(-.1,-.55),1.25,1.42),((-3.9,8),(-3.3,2.9),.75,.80),((3.4,9),(3.55,1.0),.62,.70),((-3.8,-7),(-3.2,-2.5),.8,.72),((3.4,-7),(2.7,-3.7),.8,.70)]
def sd(p): return np.min(np.stack([cap(p,*v) for v in VL]),0)+.035*np.sin(p[:,0]*7)+.035*np.sin(p[:,1]*6.3+p[:,0]*2)
UP=CS(np.linspace(0,1,7),A_([[-.78,9],[-.80,5],[-.78,1.2],[-.12,-1.02],[.62,1.2],[.55,5],[.52,9]],float)); up=UP(np.linspace(0,1,700)); ut=cKDTree(up); s_up=np.r_[0,np.cumsum(np.linalg.norm(np.diff(up,axis=0),axis=1))]; HW=.33
X=np.linspace(-4.3,4.3,520); Z=np.linspace(-7,8,900); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); P=np.column_stack([Xg.ravel(),Zg.ravel()]); d=sd(P); dc=ut.query(P)[0]-HW; dc=np.where(cap(P,*VL[0])<0,dc,9); n=nz(P,1.5,3); n2=nz(P,7,4); th=np.arctan2(P[:,1],P[:,0])
c=mix((.93,.70,.66),(.99,.84,.78),np.clip(.5+.5*n,0,1))*(1+.05*n2)[:,None]; c=paint(c,(n2>1.15),(.44,.22,.42)); sy=d>-.24; c=paint(c,sy,(.86,.48,.54)); w=np.sin(P[:,0]*9.5+P[:,1]*8.7+2*n); c=paint(c,(np.abs(d+.12)<.062)*(w>.15),(.34,.12,.32)); c=paint(c,d>-.035,(.98,.80,.80)); c=paint(c,(np.abs(d+.24)<.02),(.97,.88,.84)); c=paint(c,dc<.10,(.90,.46,.40)); c=paint(c,(np.abs(dc-.05)<.03)*(np.sin(P[:,1]*6+P[:,0]*5)>.55),(.40,.14,.30)); c=paint(c,dc<0,(.50,.11,.12))
Y=np.where(dc<0,.26*np.sqrt(np.clip(-dc/HW,0,1)),0.)-.10*np.sqrt(np.clip(1-(1-np.clip(-d,0,.3)/.3)**2,0,1))*(dc>0); g=grid(520,900); f_=g[(d<0)[g].all(1)]; cmesh('vil',np.column_stack([P[:,0],Y,P[:,1]]),f_,c,vmat('vim',rough=.36,bump=.18,ns=6,coat=.35)); Yb=.02+1.1*np.sqrt(np.clip(1-(1-np.clip(-d,0,1.1)/1.1)**2,0,1)); cmesh('vib',np.column_stack([P[:,0],Yb,P[:,1]]),f_[:,::-1],np.tile(A_([.84,.48,.52]),(len(P),1)),vmat('vic',rough=.4,bump=.3))
me=rbcd(.34); MB=[]; Q=[]
for _ in range(4000):   # mother's red cells flow slowly downward around the fingers
    p=A_([r.uniform(-3.9,3.9),r.uniform(-1.0,2.6),r.uniform(-6.5,7.5)])
    if len(MB)>=64: break
    if (p[1]<.9 and sd(A_([[p[0],p[2]]]))[0]<.45) or any(np.linalg.norm(p-w)<.75 for w in Q): continue
    Q.append(p); MB.append((inst(me),p,r.uniform(0,6,3),r.uniform(0,6)))
fb=rbcd(.20,F_('rbf',(.60,.03,.05),bump=.2,nscale=9,mottled=.2,coat=.2)); LT=s_up[-1]; FB=[(inst(fb),i/46.,r.uniform(-1,1,2),r.uniform(0,6,3)) for i in range(46)]
def onU(s): s=s%LT; return A_([np.interp(s,s_up,up[:,0]),np.interp(s,s_up,up[:,1])])
ME=trepd(.92,.050,8,.020); GR=[]
for i in range(22): sd_=1 if i%3 else -1; z=[1.6,.55,2.6,-.5,1.1][i%5]+.25*r.normal(); x=sd_*(1.33+.0*z); GR.append((inst(ME[0]),sd_,z,r.uniform(),r.normal(0,1,3)))
view=std((.5,-13.0,1.2),(0,0,.45),fs=2.6)
def frame(f):
    for o,p,rt,a in MB: k=f*.05; put(o,p+A_([.22*math.sin(k+a),.10*math.cos(k*.8+a),.25*math.sin(k*.7+a*2)]),rt+f*.013)
    for o,u,v,rt in FB: q=onU((u+f/230.)*LT); put(o,(q[0]+.10*v[0],.02+.05*v[1],q[1]+.05*v[1]),rt+f*.05)
    for o,sg,z,u,v in GR:
        t0=-20+120*u; k=min(max((f-t0)/66.,0),1); a=A_([sg*(2.35+.35*abs(v[0])),-.75,z+1.9*v[2]*.6+.9]); e=np.abs(P[:,1]-z)<.01; xw=sg*(1.38 if z<4 else 1.3); b=A_([xw+sg*.25,-.42,z+.12]); s0=float(s_up[ut.query([sg*.7,z])[1]]); m=onU(s0); cpt=A_([m[0],-.18,m[1]]); q=ss(k,0,.42); w=ss(k,.42,1.); p=a*(1-q)+b*q if k<.42 else b*(1-w)+cpt*w; ride=max(0,f-t0-66); 
        if ride>0: s1=s0+ride*LT/230.*min(1,ride/16.); m=onU(min(s1,LT-.01)); p=A_([m[0]+.07*v[0],-.18,m[1]]); m2=onU(min(s1+.1,LT-.001)); an=math.atan2(-(m2[1]-m[1]),m2[0]-m[0]); a0=(0 if sg<0 else math.pi)+.15*v[2]; dl=(an-a0+np.pi)%(2*np.pi)-np.pi; an=a0+dl*ss(ride,0,14); hd=s1>LT-.3
        else: an=(0 if sg<0 else math.pi)+.15*v[2]+(1-ss(k,.1,.4))*.8*v[1]; hd=f<t0-14
        turn(o,ME,f,u); put(o,p+(.03*np.sin(f*.1+v*3) if ride<=0 else 0),(0,an,0),s=float(ss(f,t0-14,t0-2))+1e-3 if t0>-6 else 1.,hide=hd)
