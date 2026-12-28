# film 67: shared shapes. Film 64's hand, body and soft-shape tools are reused.
exec(open(ROOT+'/films/64/lib.py').read())
def bullet(R=.10,L=.36,spk=70,seed=1,col=(.80,.62,.30),sc=(.62,.12,.16),open_=False):
    """rabies: one round end, one flat end, spikes; long axis = x, flat end at -x"""
    e=empty(); t=np.linspace(0,1,30); x=-L/2+L*t; rr=np.where(x>L/2-R,np.sqrt(np.clip(R*R-(x-(L/2-R))**2,0,None)),R); X=np.r_[-L/2,x]; Q=np.r_[1e-4,rr]; m=F_(f'bul{col}',col,rough=.4,bump=.25,nscale=14,mottled=.15,coat=.3); inst(tubedr(np.column_stack([X,0*X,0*X]),Q,m,18),par=e)
    q=R3(seed); st=tubed([[0,0,0],[0,0,R*.30]],R*.05,F_(f'spk{sc}',sc),5); hd=ball(F_(f'spk{sc}'),1,(R*.12,)*3)
    for _ in range(spk):
        u=q.uniform(-L/2+.02,L/2); a=q.uniform(0,6.283); r_=R if u<L/2-R else math.sqrt(max(R*R-(u-L/2+R)**2,1e-6)); n=A_([max(0,(u-L/2+R)/R),r_/R*math.cos(a),r_/R*math.sin(a)]); p=A_([u,r_*math.cos(a),r_*math.sin(a)]); inst(st,p,Vector(n).to_track_quat('Z','Y').to_euler(),par=e); inst(hd,p+n*R*.32,par=e)
    return e
def bullet_me(R=.10,L=.36,seed=1,n=60):
    """the same virus as one mesh with vertex colours, cheap to repeat hundreds of times"""
    t=np.linspace(0,1,16); x=-L/2+L*t; rr=np.where(x>L/2-R,np.sqrt(np.clip(R*R-(x-(L/2-R))**2,0,None)),R); X=np.r_[-L/2,x]; Q=np.r_[1e-4,rr]; a=np.linspace(0,2*np.pi,13); V=[np.stack([np.repeat(X[:,None],13,1),Q[:,None]*np.cos(a),Q[:,None]*np.sin(a)],-1).reshape(-1,3)]; F=[grid(len(X),13)]; F=[np.vstack([f[:,[0,1,2]],f[:,[0,2,3]]]) for f in F]; C=[np.tile([.80,.60,.28],(len(V[0]),1))]; v,f=ico(1); q=R3(seed); o=len(V[0])
    for _ in range(n):
        u=q.uniform(-L/2+.02,L/2); b=q.uniform(0,6.283); r_=R if u<L/2-R else math.sqrt(max(R*R-(u-L/2+R)**2,1e-6)); n_=A_([max(0,(u-L/2+R)/R),r_/R*math.cos(b),r_/R*math.sin(b)]); V.append(v*R*.13+A_([u,r_*math.cos(b),r_*math.sin(b)])+n_*R*.13); F.append(f+o); C.append(np.tile([.62,.10,.14],(len(v),1))); o+=len(v)
    ob=cmesh('bul_',np.vstack(V),np.vstack(F),np.vstack(C),vmat('bulm',rough=.4,bump=.1,ns=10,coat=.3,mott=.05)); me=ob.data; bpy.data.objects.remove(ob); return me
def polio_me(R=.12,seed=2):
    """poliovirus: bare shell, star-shaped plateaus at the twelve corners and a canyon round each"""
    v,f=ico(4); d=v/np.linalg.norm(v,axis=1)[:,None]; g=(1+5**.5)/2; K=A_([[s*a,t*b,0] for a,b in ((1,g),) for s in (1,-1) for t in (1,-1)]+[[0,s,t*g] for s in (1,-1) for t in (1,-1)]+[[s*g,0,t] for s in (1,-1) for t in (1,-1)]); K/=np.linalg.norm(K,axis=1)[:,None]; q=(d@K.T).max(1); an=np.arccos(q.clip(-1,1)); T=A_([a+b+c for i,a in enumerate(K) for j,b in enumerate(K) for k,c in enumerate(K) if i<j<k and a@b>.4 and b@c>.4 and a@c>.4]); T/=np.linalg.norm(T,axis=1)[:,None]; tt=np.arccos((d@T.T).max(1).clip(-1,1)); h=.10*np.exp(-(an/.20)**4)-.07*np.exp(-((an-.30)/.07)**2)+.06*np.exp(-(tt/.16)**2); V=d*(R*(1+h))[:,None]; c=mix((.30,.46,.72),(.86,.84,.60),np.clip((h+.05)/.13,0,1)); ob=cmesh('pol_',V,f,c,vmat('polm',rough=.45,bump=.15,ns=14,coat=.3,mott=.08)); me=ob.data; bpy.data.objects.remove(ob); return me
def starcell(seed=1,n=6,h=.05,ax=(0,0,-1),R=.62):
    """a motor nerve cell: soft many-armed body, returns V,F at size ~1"""
    q=R3(seed); B=[]
    for k in range(n):
        a=2*np.pi*k/n+q.uniform(-.25,.25)+.5; v=A_([math.cos(a),q.uniform(-.25,.25),math.sin(a)]); p=v*.35; ra=.24
        for j in range(3): p1=p+v*.42*(1-.12*j); B.append((p,p1,ra,ra*.62)); p=p1; ra*=.62; v=v+q.normal(0,.28,3); v/=np.linalg.norm(v)
    def fn(P):
        d=_ell(P,(0,0,0),(R,R*.8,R))
        for a in B: d=smin(d,_cap(P,*a),.16)
        return d+.02*nz(P,3,seed)
    return sdfmesh(fn,[-2.1]*3,[2.1]*3,h)
