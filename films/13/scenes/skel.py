# under the skin of a red cell (0-160): a net of spectrin tied to the membrane by anchors. where anchors are missing the membrane lifts and bubbles off
exec(open(HERE+'/lib.py').read()); r=R3(3); ZM=1.05; ZN=-.42; M_=Mem(h=.17,r=.088,col=(.80,.34,.28)); sp=F_('spc',(.86,.70,.36),bump=.25,nscale=8,coat=.3); ac=F_('act',(.48,.36,.70),bump=.3,nscale=7,coat=.35); an=F_('ank',(.22,.56,.60),bump=.3,nscale=7,coat=.35); b3=F_('bd3',(.28,.42,.74),bump=.3,nscale=7,coat=.35)
A=1.72; ND=[]; 
for j in range(5):
    for i in range(-4,5): ND.append((i*A+(j%2)*A/2,-1.02+j*A*.866,i,j))
acm=beads([[0,0,0],[.15,0,.02],[-.15,0,-.02],[0,.12,0],[0,-.12,.03]],[.15,.12,.12,.12,.12],ac,l=2); NO=[inst(acm) for _ in ND]; NW=44; SPR=[]; TH=np.arange(9)/8*2*np.pi
for a in range(len(ND)):
    for b in range(a+1,len(ND)):
        if abs(math.hypot(ND[a][0]-ND[b][0],ND[a][1]-ND[b][1])-A)<.05: SPR.append((a,b,obj(np.zeros((NW*9,3)),grid(NW,9)[:,::-1],sp),r.uniform(0,6)))
BUD=[(-.86,-.55),(2.0,-.70)]; bnd=beads([[-.16,0,.02],[.16,0,.02],[-.13,.05,-.26],[.13,-.05,-.26],[-.12,0,.26],[.12,0,.26]],[.16,.16,.15,.15,.13,.13],b3); ank=beads([[0,0,0],[.05,0,-.17],[-.03,0,-.34],[.04,0,-.51],[0,0,-.68],[0,0,-.84]],[.13,.12,.12,.12,.12,.13],an); AK=[]
for a,b,o,ph in SPR:
    x,y=(ND[a][0]+ND[b][0])/2,(ND[a][1]+ND[b][1])/2
    if abs(ND[a][1]-ND[b][1])<.1: miss=min(math.hypot((x-q[0]),(y-q[1])*.9) for q in BUD)<.98; e=empty(); inst(bnd,(0,0,-.17),par=e); AK.append((e,None if miss else inst(ank,(0,0,-.62),par=e),x,y,miss,r.uniform(0,6)))
hd=ball(F_('hd2',(.80,.34,.28),rough=.38,bump=.12,nscale=8,mottled=.12,coat=.25),2,(.066,.066,.066)); vv,_f=ico(3); VS=[[inst(hd) for _ in range(len(vv))] for _ in BUD]; vs=vv
hb=beads([[.09,.05,.05],[-.09,-.05,.05],[-.09,.05,-.05],[.09,-.05,-.05]],[.105]*4,F_('hbx',(.50,.03,.04),bump=.3,coat=.2),l=2); HB=[(inst(hb),r.uniform(-4.5,4.5),r.uniform(-1.1,3),r.uniform(-4.2,-.9),r.uniform(0,6,3)) for _ in range(120)]
view=std((.8,-12.2,2.2),(0,0,.15),fs=1.4)
def frame(f):
    g=[ss(f,14+k*16,66+k*16) for k in (0,1)]; cut=[ss(f,70+k*16,80+k*16) for k in (0,1)]; lw=-.10*ss(f,80,150)
    def zf(X,Y):
        Z=ZM+lw+.04*np.sin(X*.8+f*.035); D=np.zeros((len(X),2))
        for (bx,by),a,c in zip(BUD,g,cut):
            q=np.hypot(X-bx,(Y-by)); h=a*(1-c); Z=Z+1.05*h*np.exp(-(q/.62)**4); w=.26*h*np.exp(-((q-.72)/.30)**2); D[:,0]-=(X-bx)/(q+1e-6)*w; D[:,1]-=(Y-by)/(q+1e-6)*w
        return Z,D
    M_.go(zf); zz=lambda x,y:float(zf(A_([x]),A_([y]))[0][0])
    NP=[A_([x+.03*math.sin(f*.06+i*2+j),y,ZN+.04*math.sin(f*.05+i+j*2)]) for x,y,i,j in ND]
    for o,p in zip(NO,NP): put(o,p,(0,0,.1*math.sin(f*.04+p[0])))
    u=np.linspace(0,1,NW)
    for a,b,o,ph in SPR:
        p,q=NP[a],NP[b]; d=q-p; L_=np.linalg.norm(d); t=d/L_; n=np.cross(t,[0,0,1.]); C=p[None]+d[None]*u[:,None]+n[None]*(.085*np.sin(u*2*np.pi*5+ph)*np.sin(np.pi*u)**.4)[:,None]+A_([0,0,1])[None]*(.085*np.cos(u*2*np.pi*5+ph)*np.sin(np.pi*u)**.4-.10*np.sin(np.pi*u)+.03*np.sin(f*.07+ph)*np.sin(np.pi*u))[:,None]; T=np.gradient(C,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[0,.2,1.]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); setv(o,(C[:,None]+.060*(np.cos(TH)[None,:,None]*N[:,None]+np.sin(TH)[None,:,None]*B[:,None])).reshape(-1,3))
    for e,k,x,y,miss,ph in AK:
        if miss: bi=int(np.argmin([math.hypot(x-q[0],y-q[1]) for q in BUD])); lost=cut[bi]; up=max(0,f-(76+bi*16)); put(e,(x+.004*up,y,zz(x,y)*(1-lost)+(ZM+1.0+.024*up)*lost),(.1*math.sin(f*.05+ph),0,0),s=1.)
        else: put(e,(x+.02*math.sin(f*.05+ph),y,zz(x,y)))
    for (bx,by),VO,a,c,k in zip(BUD,VS,g,cut,(0,1)):   # the bubble that comes off
        up=max(0,f-(76+k*16)); cn=A_([bx+.004*up,by,ZM+.62+.10*a+.024*up]); s=ss(c,0,.5)
        for o,d in zip(VO,vs): put(o,cn+d*.46*(1+.02*math.sin(f*.1+d[0]*3)),s=s+1e-3,hide=s<.02)
    for o,x,y,z,ph in HB: put(o,(x+.2*math.sin(f*.035+ph[0]),y,z+.2*math.cos(f*.03+ph[1])),ph+f*.012)
