# real lungs with the bronchial tree and the diaphragm below. 0..119 loop: two calm breaths. 120..240: air is trapped, breath by breath the lungs get too full and press the diaphragm flat
exec(open(HERE+'/lib.py').read()); O=organ('lungs'); C0=A_([0,-105,1244.]); K=1/36.; tr=F_('trm',(.92,.80,.70),bump=.3,nscale=3); D=[]; r=R3(3)
lm=vmat('lungv',rough=.42,bump=.35,ns=3.2,coat=.35,mott=.14); lm.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=.34
for k,(V,F) in O.items():
    if k in('tra','bro'): D.append((obj((V-C0)*K,F,tr),V,k)); continue
    c=np.tile(A_([.86,.50,.46]),(len(V),1))*(1+.06*nz(V,.10,3)-.10*np.clip(nz(V,.22,4),0,9))[:,None]; D.append((cmesh(k,(V-C0)*K,F,c,lm),V,k))
# diaphragm: two domes, muscle fibres running up to a pale central tendon
nr,na=60,160; u=np.linspace(0,1,nr); a=np.linspace(0,2*np.pi,na); Ug,Ag=np.meshgrid(u,a,indexing='ij'); X=(Ug*np.cos(Ag)*138).ravel(); Y=(Ug*np.sin(Ag)*88).ravel(); uu,aa=Ug.ravel(),Ag.ravel()
edge=np.clip(1-uu**2.4,0,1); domes=edge*(1-.20*np.exp(-(X/24.)**2)*np.clip(1-Y/140.,.4,1)+.07*np.exp(-((X+62)/40.)**2))
n1=nz(np.column_stack([X,Y]),.05,4,24); c=np.tile(A_([.62,.16,.13]),(len(X),1))*(1+.07*n1)[:,None]; c*=(1+.16*np.sin(aa*95+n1*2)*(uu>.32))[:,None]; c=paint(c,1-sm((uu-.36-.05*np.cos(3*aa))/.10),(.90,.72,.62)); DI=cmesh('dia',np.zeros((nr*na,3)),grid(nr,na),np.clip(c,0,1),vmat('dia',rough=.42,bump=.4,ns=5,coat=.35))
view=std((0,-18.9,2.6),(0,0,-.1),fs=30); cyc.area('b',(0,9,6),(0,0,0),7,1500,(1,.7,.6))
bv=O['bro'][0]; mk=ball(glow('mist',(.62,.84,1.),.6),2); TP=[]
for p in bv[r.integers(0,len(bv),300)]: s_=1 if p[0]>0 else -1; mid=A_([s_*24,-92,1290.]); TP.append((inst(mk),[A_([0,-100,1450.]),A_([0,-98,1318.]),mid,(mid+p)/2,p],r.uniform(),r.normal(0,1,3)))
def dome(x,y):   # shape of the diaphragm, 0 at the rim, 1 at the top
    q=np.clip(np.hypot(x/138.,y/88.),0,1); return np.clip(1-q**2.4,0,1)*(1-.20*np.exp(-(x/24.)**2)*np.clip(1-y/140.,.4,1)+.07*np.exp(-((x+62)/40.)**2))
def state(f):
    br=.5-.5*math.cos(2*np.pi*f/60.); 
    if f<=120: return br,0.
    t=ss(f,120,150)*.34+ss(f,150,190)*.36+ss(f,190,232)*.30; return br*(1-.62*t),t
def frame(f):
    br,t=state(f); v=br+1.75*t   # how full the chest is
    H=74-10*br-50*t; ex=1+.040*v
    for o,V,k in D:
        W=V.copy()
        if k not in('tra','bro'): zc=1300.; W[:,2]=zc+(V[:,2]-zc)*(1+.055*v*np.where(V[:,2]<zc,1.25,.35)); W[:,:2]=(V[:,:2]-C0[:2])*(1+.042*v)+C0[:2]; W[:,2]=np.maximum(W[:,2],1106+H*dome(W[:,0]/ex,(W[:,1]+98)/ex)+2.5)
        elif k=='bro': W[:,2]=1310+(V[:,2]-1310)*(1+.045*v)
        setv(o,(W-C0)*K)
    setv(DI,(np.column_stack([X*ex,Y*ex-98,1106+H*dome(X,Y)])-C0)*K)
    for o,Q,u_,w in TP: q=float(np.clip(br*1.25*(1-.2*t)+.80*t*(.55+.45*u_)*1.3-.25*u_*(1-t),0,1))*3.999; i=int(q); g=q-i; p=Q[i]*(1-g)+Q[i+1]*g+w*(1.5+1.6*(i>2)); put(o,(p-C0)*K,s=.046,hide=q<=.05)
