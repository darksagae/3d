# the liver and paracetamol. 0-239: 0-80 a safe dose, each poison molecule (red) is caught by glutathione (green); 80-160 too much, the green runs out, liver cells die; 160-239 acetylcysteine (white) refills the green
exec(open(HERE+'/lib.py').read()); q=R3(6); D=organ('gut')['liv']; V,F=D; C0=(V.min(0)+V.max(0))/2; K=1/34.; O_=(V-C0)*K
Bz=empty(); lv=cmesh('liv',O_,F,np.tile(A_([.50,.17,.11]),(len(V),1))*(1+.08*nz(V,.08,3))[:,None],vmat('lv',rough=.36,bump=.16,ns=6,coat=.5,mott=.18)); lv.parent=Bz; Bz.location=(0,1.2,2.0)
Bil(x=(-4.0,4.05),y=(-.9,2.2),top=-1.55,th=.62,h=.20,r=.10)   # inner membrane of the liver cell with its enzymes
e1,e2=F_('cyp',(.76,.34,.16),coat=.35),F_('cyh',(.92,.62,.18),coat=.4); me=beads([[0,0,.34],[-.24,0,.20],[.24,.02,.22],[0,-.05,.62],[-.20,.05,.55],[.22,.05,.56],[0,0,-.02],[0,0,-.30]],[.27,.24,.24,.22,.20,.20,.16,.12],e1)
EN=[(inst(me),x,y,0 if i<3 else 34+4*(i-3)) for i,(x,y) in enumerate(((-2.0,-.7),(.1,-.75),(2.1,-.7),(-1.0,-.35),(1.1,-.4),(-2.6,.4),(.2,.5),(2.8,.45),(-1.5,1.2),(1.6,1.2)))]
pm_=molecule('paracetamol',(.80,.84,.92),.085); nq=molecule('napqi',(.92,.16,.10),.085); gs=blob(F_('gsh',(.30,.72,.36),coat=.3),4,.115,3); ac=blob(F_('nac',(.95,.93,.84),coat=.4),3,.10,5)
EN=[e for e in EN]; [hide(e[0],True) for e in EN[3:]]; EN=EN[:3]; LVc=np.tile(A_([.50,.17,.11]),(len(V),1))*(1+.08*nz(V,.08,3))[:,None]; NV_=nz(V,.045,9)+.5*nz(V,.11,4)
PM=[]   # drug molecules: time, enzyme
ts=list(np.arange(-24,66,15))+list(np.arange(70,150,4.6))+list(np.arange(152,186,12))
for i,t in enumerate(ts): PM.append((inst(pm_),inst(nq),float(t),i%3,q.normal(0,1,3),q.uniform(0,6,3),i))
GS=[(inst(gs),A_([-2.9+5.8*((i*.618)%1),-1.25+.25*((i*.37)%1),.05+1.15*((i*.71)%1)]),i) for i in range(16)]; AC=[(inst(ac),i,q.uniform(0,6,3)) for i in range(12)]; view=std((.3,-13.2,1.2),(0,0,.15),fs=2.8)
GL=lambda f:float(np.interp(f,[0,70,100,128,166,215],[1,.92,.45,.0,.0,1.]))
HT=[(A_([(EN[j][1]*.8+1.6*h[0]*.6),-1.05,.35+.35*h[1]]),t+44,i) for _,_,t,j,h,_,i in PM if 100<t+44<190]
def frame(f):
    Bz.rotation_euler=(0,0,.30*math.sin(2*np.pi*f/240)); g=GL(f)
    dmg=ss(f,108,166); setc(lv,paint(LVc,.85*sm((NV_-(1.5-1.75*dmg))/.18)*dmg,(.30,.24,.12))); lv.data.update()
    for o,x,y,t in EN: put(o,(x,y,-1.45),(0,.10*math.sin(f*.12+x),0))
    for o,p,i in GS: k=np.clip(g*16-i,0,1); put(o,p+.08*A_([math.sin(f*.05+i),0,math.cos(f*.04+i)]),(f*.02,i,f*.013),s=max(k,.01),hide=k<.02)
    for o,n_,t,j,h,r,i in PM:
        en=EN[j]; tx=A_([en[1],en[2]-.35,-.62]); u=(f-t)/40.; a=ss(u,0,1); p=A_([-4.6,-1.2,-1.5+.5*h[0]*.6])*(1-a)+tx*a+A_([0,-.1,.5+.2*h[1]])*math.sin(np.pi*a); w=ss(u,.92,1.08); put(o,p,r+f*.03,s=max(1-w,.01),hide=u<0 or w>.98)
        v=(f-t-42)/34.; e=ss(v,0,1); ok=GL(t+60)>.12; tg=A_([en[1]*.8+.96*h[0],-1.18,.45+.35*h[1]]); p=tx*(1-e)+tg*e+.05*A_([math.sin(f*.07+i),0,math.cos(f*.06+i)]); gone=ss(v,1.,1.35) if ok else ss(f,196+2*(i%9),208+2*(i%9)); put(n_,p,r+f*.025,s=max(ss(v,0,.2)*(1-gone),.01),hide=v<=0 or gone>.98)
    for o,i,r in AC: a=ss(f,150+3.2*i,186+3.2*i); e=ss(f,184+3.2*i,196+3.2*i); put(o,A_([-4.8,-1.25,1.9-.1*(i%3)])*(1-a)+(GS[(i*4)%16][1]+A_([0,-.1,.12]))*a+A_([0,0,.5*math.sin(np.pi*a)]),r+f*.02,s=max(1-e,.01),hide=a<=0 or e>.98)