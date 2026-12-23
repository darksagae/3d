# the real stomach and duodenum, turned slowly; WIN=1 shows the germ's place. 0..119
O=organ('gut'); C0=A_([30,-135,1112.]); K=1/17.; r=R3(2); sm_=F_('sto',(.84,.46,.40),bump=.4,nscale=2.2,coat=.45,mottled=.2); du=F_('duo',(.80,.52,.42),bump=.4,nscale=2.2,coat=.4); lv=F_('liv',(.46,.14,.10),bump=.2,nscale=1.2,coat=.45); sp=F_('spl',(.40,.12,.20),bump=.25,coat=.4); e=empty()
for k,m in (('sto',sm_),('duo',du),('spl',sp)): V,F=O[k]; o=obj((V-C0)*K,F,m); o.parent=e
vs=F_('vs',(.72,.07,.06),coat=.4); S=O['sto'][0]; T=cKDTree(S); 
for s_ in range(26):   # small vessels lying on the stomach surface
    P=[S[r.integers(len(S))]]; d=r.normal(0,1,3)
    for _ in range(26): d=d*.86+r.normal(0,.35,3); d/=np.linalg.norm(d); P.append(S[T.query(P[-1]+d*3.2)[1]])
    P=A_(P); P=np.apply_along_axis(lambda c:np.convolve(np.r_[[c[0]]*3,c,[c[-1]]*3],np.ones(7)/7,'valid'),0,P); n=P-S.mean(0); n/=np.linalg.norm(n,axis=1)[:,None]; tube((P+n*.8-C0)*K,.030,vs,7,e)
view=std((-1.5,-21,1.5),(-1.0,0,-.6),fs=30)
def frame(f): e.rotation_euler=(0,0,.38*math.sin(2*np.pi*f/120)); q=1+.012*math.sin(2*np.pi*f/60); e.scale=(q,1,1/q)
