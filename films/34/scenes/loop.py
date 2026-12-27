# two streams in the salty medulla: the loop of Henle (left) and the straight vessels (right). 0..119 loop
exec(open(HERE+'/lib.py').read()); r=R3(8)
X=np.linspace(-8,8,160); Z=np.linspace(-12,10,300); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); n1=nz(q,.8,3,20); d=sm((3.6-q[:,1])/7.); c=A_([.56,.24,.18])*(1-d)[:,None]+A_([.60,.30,.05])*d[:,None]; cmesh('bed',np.column_stack([q[:,0],2.6+0*n1,q[:,1]]),grid(160,300)[:,::-1],np.clip(c*(1+.14*n1)[:,None],0,1),vmat('bed',rough=.9,bump=.4,ns=1.8,coat=0,mott=.3))
def hair(x0,x1,zb,top=7.): R=(x1-x0)/2; a=np.linspace(np.pi,2*np.pi,60); dn=np.column_stack([np.full(120,x0),np.zeros(120),np.linspace(top,zb+R,120)]); up=np.column_stack([np.full(120,x1),np.zeros(120),np.linspace(zb+R,top,120)]); arc=np.column_stack([(x0+x1)/2+R*np.cos(a),0*a,zb+R+R*np.sin(a)]); return arcl(np.vstack([dn[:-1],arc,up[1:]]),600)
P=hair(-2.05,-.55,-2.35); Q=hair(.95,2.25,-2.1); zt=1.2   # above zt the way up is the thick limb
def half(P,rad,m,edge):   # tube cut open towards us: back wall plus two cut edges
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.column_stack([-T[:,2],0*T[:,0],T[:,0]]); a=np.linspace(0,np.pi,24); rad=np.broadcast_to(rad,len(P)); V=(P[:,None]+rad[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+np.sin(a)[None,:,None]*A_([0,1,0]))).reshape(-1,3); obj(V,grid(len(P),24),m)
    [inst(tubedr(P+s_*N*(rad+edge[0])[:,None],edge[1],edge[2],12)) for s_ in (1,-1)]
i_=np.arange(600); thick=sm((P[:,2]-zt)/.5)*(i_>330)
thm,tkm=F_('thin',(.92,.66,.48),bump=.3,nscale=6),F_('thk',(.80,.34,.32),bump=.4,nscale=7); half(P,np.full(600,.34),F_('lin',(.90,.60,.36),bump=.3),(.05,.055,thm)); k0=int(np.argmax(thick>.5)); PT=P[k0:]; [inst(tubedr(PT+A_([s_*.50,0,0]),np.clip(np.linspace(0,1,len(PT))*9,.02,1)*.17,tkm,14)) for s_ in (1,-1)]
half(Q,np.full(600,.30),F_('ves',(.62,.10,.09),bump=.3),(.035,.045,F_('vee',(.86,.36,.32),bump=.25)))
SP=lambda n,c,s,**k:ball(F_(n,c,**{**dict(rough=.28,coat=.4,mottled=.04,bump=.08),**k}),3,(s,)*3)
NA,CL=SP('na',(.98,.80,.10),.072),SP('cl',(.30,.76,.40),.088); WA=data(np.vstack([ico(2)[0]*.085,ico(2)[0]*.050+[.075,0,.055],ico(2)[0]*.050+[-.075,0,.055]]),np.vstack([ico(2)[1]+k*len(ico(2)[0]) for k in range(3)]),F_('wat',(.36,.66,.98),rough=.12,coat=.8,mottled=.03))
gd=ball(glow('gold2',(1.,.50,.03),.7),3); rb=rbcd(.20); up_=lambda k:on(P,k)
FL=[(inst(gd),i/30.,r.normal(0,1,3)) for i in range(30)]; RB=[(inst(rb),i/22.,r.normal(0,1,3)) for i in range(22)]
SALT=[]   # still salt in the tissue: few at the top, crowded at the bottom
while len(SALT)<230:
    x,z,y=r.uniform(-3.6,3.6),r.uniform(-4.2,4.6),r.uniform(-.3,1.8)
    if r.uniform()>.06+.94*sm((3.8-z)/7.)**1.6: continue
    if y<.7 and (min(abs(x+2.05),abs(x+.55))<.62 or min(abs(x-.95),abs(x-2.25))<.55 or (z<-1.4 and -2.6<x<2.8 and z>-2.9)): continue
    SALT.append((inst([NA,CL][len(SALT)%2]),A_([x,y,z]),r.uniform(0,6,3)))
zc=lambda z,x,lo=1:int(np.argmin(np.abs(P[:,2]-z)+99*(np.abs(P[:,0]-x)>.1)))
W_=[(inst(WA),r.uniform(-1.4,3.4),r.uniform(),r.normal(0,1,3)) for _ in range(34)]; N_=[(inst([NA,CL][i%2]),r.uniform(-1.2,3.8),r.uniform(),r.normal(0,1,3)) for i in range(40)]; V_=[(inst([NA,CL][i%2]),r.uniform(-1.2,3.),r.uniform(),r.normal(0,1,3),i%2) for i in range(26)]
view=std((.5,-12.0,1.4),(0,0,.35),fs=30)
def frame(f):
    cy=2*np.pi*f/120.
    for o,a,v in FL: k=(a+f/120.*8/30.)%1; p=up_(k); dn=1-.45*sm(k/.5); put(o,p+A_([.10*v[0]*.8,-.02+.06*v[1],0]),s=.17*dn)
    for o,a,v in RB:
        k=(a+f/120.*4/22.)%1; j=int(round((a+f/120.*4/22.-k)*0)); put(o,on(Q,k)+A_([.05*math.sin(6*np.pi*k*2),-.03,0]),(1.2+k*30,.6+k*22,k*17))
    for o,p,ph in SALT: put(o,p+.05*np.sin(cy+ph),ph)
    e=lambda k:sm(k/.12)*(1-sm((k-.86)/.14))
    for o,z,a,v in W_:   # water leaves the way down and is taken up by the rising blood
        k=(a+f/120.)%1; x0=-2.05; y=-.05+.2*v[1]
        if v[2]>-.2: p=A_([x0+.1,y,z])*(1-k)+A_([-1.35+.12*v[0],y-.3,z-.5])*k     # into the space between the limbs
        else: p=A_([1.55+.15*v[0],y-.2,z-.2])*(1-k)+A_([2.25,y-.1,z+.7])*k
        put(o,p,(k*5,v[0],0),s=1.15*e(k)+1e-4)
    for o,z,a,v in N_:   # salt leaves the way up
        k=(a+f/120.)%1; hi=z>zt; x1=-.55; to=-1.30 if v[2]<.1 else .25; put(o,A_([x1+(.1 if to>0 else -.1),-.15,z+.3])*(1-k)+A_([to+.1*v[0],-.35,z-.35])*k,ph if False else (k*4,0,0),s=1.05*e(k)+1e-4)
    for o,z,a,v,s_ in V_:  # salt goes into the blood on the way down and leaves it on the way up
        k=(a+f/120.)%1; A,B=(A_([.38,-.3,z+.3]),A_([.95,-.2,z-.3])) if s_ else (A_([2.25,-.2,z-.2]),A_([1.62,-.35,z+.1])); put(o,A*(1-k)+B*k,(k*4,0,0),s=1.0*e(k)+1e-4)
