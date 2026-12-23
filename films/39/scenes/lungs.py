# real lungs with the bronchial tree. MODE: tree (breathing), lobar, broncho, inter. 0..119 is one loop of two breaths
MD=os.environ.get('MODE','tree'); O=organ('lungs'); C0=A_([0,-105,1262.]); K=1/33.; tr=F_('trm',(.90,.78,.70),bump=.3,nscale=3); D=[]; r=R3(3)
lm=vmat('lungv',rough=.42,bump=.35,ns=3.2,coat=.35,mott=.14); lm2=lm; AL=1. if MD!='tree' else .30
P_=lm.node_tree.nodes['Principled BSDF']; P_.inputs['Alpha'].default_value=AL
def base(V): return np.tile(A_([.86,.50,.46]),(len(V),1))*(1+.06*nz(V,.10,3)-.10*np.clip(nz(V,.22,4),0,9))[:,None]
_L=np.vstack([O[k][0] for k in('ll','rl','rm','lu')]); _L=_L[(_L[:,1]<-120)&(_L[:,2]<1245)]; SP=list(_L[r.integers(0,len(_L),16)])
for k,(V,F) in O.items():
    if k in('tra','bro'): D.append((obj((V-C0)*K,F,tr),V,k)); continue
    c=base(V)
    if MD=='lobar' and k in('rl','rm'): c=paint(c,.92+.06*nz(V,.15,5),(.46,.12,.10))
    if MD=='broncho': d=np.min([np.linalg.norm(V-s,axis=1)/(13+5*(i%3)) for i,s in enumerate(SP)],0)+.18*nz(V,.16,6); c=paint(c,1-sm((d-.8)/.5),(.46,.13,.10))
    if MD=='inter': c=paint(c,np.clip(.42+.35*nz(V,.30,6)+.2*nz(V,.6,8),0,.85),(.60,.26,.30))
    D.append((cmesh(k,(V-C0)*K,F,c,lm),V,k))
view=std((0,-19.5,.6),(0,0,.35),fs=30); cyc.area('b',(0,9,6),(0,0,0),7,1500,(1,.7,.6)); am=O2(.045) ; TP=[]
bv=O['bro'][0]; tv=O['tra'][0]; T=cKDTree(bv); mk=ball(glow('mist',(.62,.84,1.),.55),2); sel=bv[r.integers(0,len(bv),150)]
for p in sel: s_=1 if p[0]>0 else -1; mid=A_([s_*24,-92,1290.]); TP.append((inst(mk),[A_([0,-100,1425.]),A_([0,-98,1318.]),mid,(mid+p)/2,p],r.uniform(),r.normal(0,1,3)))
if MD!='tree': [put(o,hide=True) for o,*_ in TP]
def frame(f):
    br=.5-.5*math.cos(2*np.pi*f/60.)
    for o,V,k in D:
        W=V.copy(); 
        if k not in('tra','bro'): zc=1290.; W[:,2]=zc+(V[:,2]-zc)*(1+.060*br); W[:,:2]=(V[:,:2]-C0[:2])*(1+.030*br)+C0[:2]
        elif k=='bro': W[:,2]=1310+(V[:,2]-1310)*(1+.05*br)
        setv(o,(W-C0)*K)
    if MD=='tree':
        for o,Q,u,v in TP: q=float(np.clip(br*1.25-.25*u,0,1))*3.999; i=int(q); g=q-i; p=Q[i]*(1-g)+Q[i+1]*g+v*(1.5+1.2*(i>2)); put(o,(p-C0)*K,s=.034,hide=q<=.05)
