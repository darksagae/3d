# the road of typhoid: from a Peyer patch in the last loop of the small bowel to the lymph nodes, up the thoracic duct into the blood (0-90), then into liver, spleen and bone marrow (from 90), where the germs multiply; the gallbladder fills last (from 170). 0..230. Front view: the patient's right is on the left.
exec(open(HERE+'/lib.py').read()); r=R3(5); K=1/37.; C0=A_([0,-110,1096.]); G_=organ('gut'); BO=organ('bones'); tr=lambda V:(V-C0)*K; from_=lambda n,O:(tr(O[n][0]),O[n][1])
LV=F_('liv',(.56,.20,.16),bump=.22,nscale=3,coat=.4,mottled=.2); SPm=F_('spl',(.46,.15,.24),bump=.25,nscale=3,coat=.4); BNm=F_('bon',(.92,.85,.70),bump=.3,nscale=5,rough=.6,coat=.05); DSm=F_('dsc',(.70,.78,.84),bump=.1)
VL,FL=from_('liv',G_); VS_,FS=from_('spl',G_); obj(VL,FL,LV); obj(VS_,FS,SPm); V3,F3=from_('l3',BO); V4,F4=from_('l4',BO); obj(V3,F3,BNm); obj(V4,F4,BNm); obj(*from_('disc',BO),DSm)
yf=lambda V,x,z,d=.25:float(V[np.hypot(V[:,0]-x,V[:,2]-z)<d,1].min()) if (np.hypot(V[:,0]-x,V[:,2]-z)<d).any() else None
sp=lambda P,n=90:__import__('scipy.interpolate',fromlist=['x']).CubicSpline(np.linspace(0,1,len(P)),A_(P))(np.linspace(0,1,n))
# gallbladder: a green sac below the front edge of the liver
gb=F_('gbl',(.36,.56,.28),bump=.15,coat=.6); GP=sp([[-1.05,-3.0,-.55],[-1.20,-3.15,-.95],[-1.32,-3.15,-1.35],[-1.38,-3.10,-1.62]]); inst(tubedr(GP,.05+.27*np.sin(np.linspace(.12,np.pi-.03,90))**.8,gb,18)); inst(tubedr(sp([[-1.05,-3.0,-.55],[-.80,-2.7,-.35],[-.55,-2.3,-.10]]),.06,gb,10))
# last loops of the small bowel, with Peyer patches, in front at the lower right side of the patient
bw=F_('bow',(.90,.58,.52),bump=.35,nscale=4,coat=.35); BP=sp([[3.2,-1.6,-4.3],[2.0,-2.0,-3.7],[1.0,-2.2,-4.4],[.0,-2.1,-3.9],[-.9,-2.3,-4.7],[-1.9,-2.2,-4.1],[-2.7,-2.0,-3.6]],260); inst(tubedr(BP,.36*(1+.05*np.sin(np.linspace(0,120,260))),bw,20)); pt=ball(F_('ppa',(.70,.44,.68),bump=.4,nscale=8),3,(.26,.10,.17),b=.05); PAT=[BP[i]+A_([0,-.33,.06]) for i in (62,118,176,222)]; [inst(pt,p) for p in PAT]
# lymph: thin vessels from the patches to the nodes, then one duct upward on the left of the spine
lm=F_('lym',(.93,.88,.70),coat=.5); NP=[A_([.55,-2.5,-2.55]),A_([-.25,-2.55,-2.75]),A_([-1.0,-2.45,-2.95])]; nd=ball(F_('nod',(.78,.60,.74),bump=.3),4,(.26,.20,.20),b=.05); ND=[inst(nd,p) for p in NP]
WY=[]; DU=sp([[.35,-2.45,-2.2],[.62,-2.6,-1.2],[1.05,-3.35,.2],[1.25,-3.7,1.8],[1.30,-3.6,3.6],[1.35,-3.2,6.4]]); inst(tubedr(DU,.075,lm,10))
for i,p in enumerate(PAT): n=NP[min(i,2)]; P=sp([p,(p+n)/2+A_([.12,-.15,0]),n],40); inst(tubedr(P,.05,lm,8)); Q=sp([n,(n+DU[0])/2+A_([0,-.12,.08]),DU[0]],30); inst(tubedr(Q,.05,lm,8)); WY.append(np.vstack([P,Q[1:],DU[1:]]))
# blood vessels on the front: artery down to liver, spleen and spine
am=F_('vs',(.72,.07,.06),coat=.45); AO=sp([[.25,-3.4,6.4],[.22,-3.75,3.2],[.20,-3.6,.9],[.18,-2.9,-.3]]); inst(tubedr(AO,.15,am,14)); BR=[sp([AO[60],[-.5,-3.85,.95],[-1.5,-3.9,1.05],[-2.2,-3.5,.7]]),sp([AO[62],[.9,-3.5,.95],[1.7,-2.9,.75],[2.35,-2.2,.45]]),sp([AO[89],[.1,-2.6,-.9],[-.15,-2.2,-1.6],[-.1,-1.9,-2.15]])]; [inst(tubedr(b,np.linspace(.10,.05,90),am,10)) for b in BR]
BW=[np.vstack([AO[:k],b]) for k,b in ((60,BR[0]),(62,BR[1]),(89,BR[2]))]
# travellers: a macrophage with germs inside
mc=ball(F_('mcs',(.88,.64,.76),bump=.35,coat=.3),3,b=.06); gd=ball(glow('gd',(.42,.95,.45),.8),2); MA=[]
for i in range(26): e=empty(); inst(mc,s=.125,par=e); [inst(gd,A_([.06*math.cos(q),-.10,.06*math.sin(q)]),s=.036,par=e) for q in (.4,2.5,4.6)]; MA.append((e,i))
# germs that settle in the organs: points on the visible front surface
def pts(V,n,cx,cz,rx,rz,seed):
    q=R3(seed); O=[]
    for _ in range(4000):
        x=cx+rx*q.uniform(-1,1); z=cz+rz*q.uniform(-1,1); y=yf(V,x,z,.14)
        if y is not None and all(np.hypot(x-o[0],z-o[2])>.17 for o in O): O.append(A_([x,y-.03,z]))
        if len(O)>=n: break
    return O
ST=[(p,92+r.uniform(0,110)*(i/90.)**.7) for i,p in enumerate(pts(VL,90,-1.0,1.0,2.0,1.6,3))]+[(p,98+r.uniform(0,105)*(i/34.)**.7) for i,p in enumerate(pts(VS_,34,2.2,.5,.9,1.0,4))]+[(p,104+r.uniform(0,100)*(i/40.)**.7) for i,p in enumerate(pts(np.vstack([V3,V4]),40,0,-2.6,1.0,.95,5))]
ST=[(inst(gd),p,t) for p,t in ST]; GB=[(inst(gd),GP[int(20+60*r.uniform())]+A_([r.uniform(-.15,.15),-.27,0]),170+40*r.uniform()) for _ in range(16)]
al=lambda P:np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; WL=[(w,al(w)) for w in WY]; BL=[(w,al(w)) for w in BW]; at=lambda W,q:A_([np.interp(q*W[1][-1],W[1],W[0][:,j]) for j in range(3)])
view=std((.4,-17.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120
    for e,i in MA:
        if i<14: g=(f-4-7*i)/92.; g=(g%1.0 if g>1 else g); W=WL[i%4]
        else: g=(f-88-9*(i-14))/62.; W=BL[i%3]; g=g%1.0 if g>1 else g
        q=min(max(g,0),1); q_=1-(1-q)**1.6 if i>=14 else q; p=at(W,q_)+A_([0,-.16,0]); s=min(1,10*q)*(1-(ss(q,.88,1) if i>=14 else 0)); put(e,p,(0,q*6,0),max(s,.001)); hide(e,g<=0)
    for j,n in enumerate(ND): n.scale=(1+.30*ss(f,30,120),)*3
    for o,p,t in ST: k=ss(f,t,t+16); put(o,p,s=.062*k*(1+.12*math.sin(f*.2+p[0]*9))+1e-4,hide=k<=0)
    for o,p,t in GB: k=ss(f,t,t+18); put(o,p,s=.055*k+1e-4,hide=k<=0)
