# film 68: shared shapes. Film 64's and 70's tools are reused.
exec(open(ROOT+'/films/70/lib.py').read())
def flavi_me(R=.12,cols=((.78,.62,.34),(.52,.30,.20)),seed=1,spike=0.):
    """yellow fever or dengue virus: a smooth ball of ninety flat pairs; spike 0..1 = pairs standing up in acid"""
    v,f=ico(4); d=v/np.linalg.norm(v,axis=1)[:,None]; n=90; i=np.arange(n)+.5; ph=np.arccos(1-2*i/n); th=np.pi*(1+5**.5)*i; K=np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]); up=np.cross(K,[.3,.2,1.]); up/=np.linalg.norm(up,axis=1)[:,None]; a=np.where(i.astype(int)%3==0,.0,np.where(i.astype(int)%3==1,1.05,2.1)); s=np.cross(K,up); ax_=up*np.cos(a)[:,None]+s*np.sin(a)[:,None]; D=d[:,None]-K[None]; al=(D*ax_[None]).sum(2); r2=(D**2).sum(2); m=np.sqrt(al**2*.35+(r2-al**2)*1.9); q=np.sort(m,1); e=np.clip((q[:,1]-q[:,0])/.05,0,1); h=.035*e+spike*.30*np.exp(-(q[:,0]/.085)**2); V=d*(R*(1-spike*.12+h))[:,None]; c=mix(cols[1],cols[0],e); c=paint(c,spike*np.exp(-(q[:,0]/.085)**2),(.95,.42,.20)); o=cmesh('fl_',V,f,c,vmat('flm',rough=.40,bump=.12,ns=14,coat=.35,mott=.05)); me=o.data; bpy.data.objects.remove(o); return me
def ab_me(col,sc=1.,m=7):
    V=[];F=[];o=0; mt=F_(f'abm{col}',col,coat=.4)
    for q in ([[0,0,-.17],[0,0,0]],[[0,0,0],[.12,0,.13]],[[0,0,0],[-.12,0,.13]]):
        me=tubed(A_(q)*sc,.030*sc,mt,m); v=A_([w.co[:] for w in me.vertices]); V.append(v)
        for p in me.polygons: l=list(p.vertices); F+=[[l[0]+o,l[i]+o,l[i+1]+o] for i in range(1,len(l)-1)]
        o+=len(v)
    v,f=ico(2)
    for p in ((.125,0,.135),(-.125,0,.135)): V.append(v*.045*sc+A_(p)*sc); F+=(f+o).tolist(); o+=len(v)
    return data(np.vstack(V),A_(F),mt)
def thread_me(L=1.6,R=.045,seed=1,col=(.62,.30,.42),sc=(.88,.70,.34),bend=.35,hook=True):
    """Ebola virus: a long thread, one end curled, short spikes all round"""
    q=R3(seed); t=np.linspace(0,1,70); w=q.uniform(0,6); P=np.column_stack([L*(t-.5),0*t,bend*L*.22*np.sin(t*5.5+w)]); 
    if hook: k=t>.80; u=(t[k]-.80)/.20; e=P[k][0]; P[k]=e+np.column_stack([.16*L*np.sin(u*3.6)*.7,0*u,.16*L*(1-np.cos(u*3.6))*.55*(1 if q.uniform()<.5 else -1)])
    a=np.linspace(0,2*np.pi,11); T,S,N=frames(P,(0,1,0)); r=R*np.sqrt(np.clip(1-(2*t-1)**24,.02,1)); V=[(P[:,None]+r[:,None,None]*(np.cos(a)[None,:,None]*S[:,None]+np.sin(a)[None,:,None]*N[:,None])).reshape(-1,3)]; g=grid(70,11); F=[np.vstack([g[:,[0,1,2]],g[:,[0,2,3]]])]; C=[np.tile(A_(col),(len(V[0]),1))*(1+.10*np.sin(np.repeat(t,11)*160))[:,None]]; o=len(V[0]); v,f=ico(1)
    for _ in range(int(150*L/1.6)): i=q.integers(1,69); b=q.uniform(0,6.283); n=np.cos(b)*S[i]+np.sin(b)*N[i]; V.append(v*R*.30+P[i]+n*R*1.32); F.append(f+o); C.append(np.tile(sc,(len(v),1))); o+=len(v)
    ob=cmesh('th_',np.vstack(V),np.vstack(F),np.vstack(C),vmat('thm',rough=.40,bump=.1,ns=10,coat=.35,mott=.05)); me=ob.data; me['P']=P.ravel().tolist(); bpy.data.objects.remove(ob); return me
def plate_me(R=.10): return ball(F_('plt',(.86,.76,.62),bump=.3,nscale=8,coat=.3),3,(R,R*.42,R),b=.10,fr=3)
