# under the skin of the forearm: a knife goes through skin and fat and cuts a tendon (white) and nicks the nerve (yellow); the tendon ends pull apart; the artery (red) beats on. 0..200
r=R3(6); view=std((1.6,-14.0,3.2),(.05,0,-.1),fs=2.); BR=A_([.155,.070,.040]); W=[0.]; S0=lambda x,y=0:2.9+.06*np.sin(2.2*x+.3*y)+.03*np.sin(5*x); H=lambda d:W[0]*np.clip(1-d/3.35,0,1)**.6
def zt(x,y): w=max(W[0],1e-3); u=np.clip(np.abs(x)/w,0,1); return S0(x,y)-(3.35*(1-u**(1/.6)) if W[0]>.01 else 0*x)
def tis(x,z,top):
    d=S0(x)-z; ax=np.abs(x); X=x-np.sign(x)*H(np.clip(d,0,9))*np.exp(-ax/2.5); n=nz(np.column_stack([X,z]),4,3); n2=nz(np.column_stack([X,z]),12,5); c=np.tile(A_([.80,.50,.40]),(len(x),1))*(1+.05*n[:,None]); wv=np.sin(d*14+2*np.sin(X*1.7)+n); c=paint(c,(wv>.5)*.5,(.92,.68,.56)); c=paint(c,(d<.42+.08*np.sin(4*X)),(.62,.34,.26)); c=paint(c,(d<.42+.08*np.sin(4*X))*(d>.33+.08*np.sin(4*X)),(.24,.10,.07)); c=paint(c,d<.12,BR)
    f=sm((d-1.15-.05*np.sin(3*X))/.1); g=np.sin(X*4+np.floor(d*2.4)*1.6)*np.sin(d*7.5); c=paint(c,f,(.94,.76,.36)); c=paint(c,f*(np.abs(g)<.10),(.80,.52,.24)); fa=np.exp(-((d-2.95)/.05)**2); mu=sm((d-2.98)/.05); m=np.tile(A_([.58,.13,.11]),(len(x),1))*(1+.08*n2[:,None]); st=np.sin(d*17+.6*np.sin(X*1.1)); m=paint(m,(st>.6)*.6,(.80,.40,.34)); c=paint(c,mu,m); c=paint(c,fa,(.93,.88,.80))
    if top: c=paint(c,(d>.25)*.30*(W[0]>.02),(.72,.08,.06)); 
    return c
S=[None,None]; T=[]; tn=F_('ten',(.90,.88,.82),rough=.28,bump=.35,nscale=3,mottled=.08,coat=.5); tc=F_('tenc',(.94,.80,.74),bump=.5,nscale=9); nv=F_('ner',(.93,.80,.42),bump=.3,coat=.35); ar=F_('art',(.74,.09,.08),bump=.25,coat=.5); gr=F_('groove',(.34,.06,.06),bump=.3)
for z,q in ((-.62,.50),(-1.95,.36),(-3.05,.38)): tube([[-7,-1.12,z],[0,-1.12,z],[7,-1.12,z]],q,gr,16)
fz=[(a,.13*math.cos(a),.13*math.sin(a)) for a in (0,2.1,4.2)]
mt=F_('blade',(.62,.65,.70),rough=.28,bump=.01,mottled=.02,coat=.3); mt.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.35; ys=np.linspace(-3.6,7,30); pf=A_([[0,0],[.045,.5],[.10,1.6],[.11,4.2],[-.11,4.2],[-.10,1.6],[-.045,.5],[0,0]]); BL=obj(np.array([[p[0],y,p[1]] for y in ys for p in pf]),np.vstack([grid(30,8),[[i,i+1,6-i,7-i] for i in range(3)]]),mt)
BD=[(inst(ball(F_('bd',(.52,.02,.02),rough=.15,coat=1.),3,(1,.7,1.1))),r.uniform(-.5,.5),r.uniform(),r.uniform(.06,.12)) for _ in range(26)]
def frame(f):
    dn=ss(f,6,34); up=ss(f,40,60); W[0]=.62*ss(f,14,36)+.16*ss(f,40,70); put(BL,(0,0,5.2-6.35*dn+6.6*up),hide=f>=60)
    for o in S:
        if o: bpy.data.objects.remove(o)
    S[:]=section((-5.6,5.6),zt,-4.6,lambda x,z,d:tis(x,z,False),topf=lambda x,y,z:tis(x,z-1e-3,True),nx=560,nz_=360,ny=60,back=6.5)
    for o in T: bpy.data.objects.remove(o)
    T.clear(); cut=ss(f,33,36); pull=1.05*ss(f,38,104)+.10*ss(f,104,190); g=.02*cut+pull; sl=.10*math.sin(f*.10)*(1-cut)
    for sg in (-1,1):
        x=np.linspace(g if cut>0 else -.02,7,60); R=.42*np.ones(60); fr=np.clip((x-g)/.35,0,1); R=R*(1-.18*(1-fr)*cut); T.append(inst(tubedr(np.column_stack([sg*x,-1.38+0*x,-.62+.015*np.sin(x*2+sl*9)]),R,tn,22)))
        if cut>0:
            for k in range(9): a=k*.70; L=.16+.12*((k*7)%5)/5; T.append(tube([[sg*(g+.06),-1.38+.24*math.cos(a),-.62+.26*math.sin(a)],[sg*(g-L*.5),-1.40+.27*math.cos(a),-.62+.30*math.sin(a)],[sg*(g-L),-1.42+.25*math.cos(a),-.64+.31*math.sin(a)]],.045,tc,6))
    ng=.14*ss(f,34,60); 
    for i,(a,dy,dz) in enumerate(fz):
        if i==1 and f>33:   # one bundle of the nerve is cut
            for sg in (-1,1): T.append(tube(np.column_stack([sg*np.linspace(ng,7,30),np.full(30,-1.42+dy),np.full(30,-1.95+dz)]),.12,nv,10))
        else: T.append(tube([[-7,-1.42+dy,-1.95+dz],[0,-1.42+dy,-1.95+dz],[7,-1.42+dy,-1.95+dz]],.12,nv,10))
    x=np.linspace(-7,7,120); T.append(inst(tubedr(np.column_stack([x,0*x-1.40,-3.05+.03*np.sin(x)]),.29*(1+.10*np.exp(-(((x+7-(f*.55)%22)/1.2)**2))),ar,20)))
    for o,x,u,s in BD: k=ss(f,38+60*u,60+70*u); put(o,(x*1.1,-1.55-.1*u,-.15-1.0*u*k),s=s*k+1e-3,hide=k<=0)
