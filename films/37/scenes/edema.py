# skin of the shin in section, with one small vessel. 0..120: albumin is lost from the blood, water walks out, the tissue swells; 150..240: a thumb presses and the pit stays
exec(open(HERE+'/lib.py').read()); r=R3(6); ZV,RV=-1.35,.86; YF=-1.3
def top(x,y): return 2.35+.035*np.sin(x*3.1)+.03*np.sin(x*7+y*3)
def colr(x,z,d):
    q=np.column_stack([x,z]); n1,n2=nz(q,1.3,3,24),nz(q,6,4,40); c=np.tile(A_([.86,.60,.52]),(len(x),1))*(1+.06*n1+.05*n2)[:,None]; w=np.sin(z*9+2.2*np.sin(x*1.1)+n1); c=paint(c,(w>.55)*.35,(.96,.80,.70))
    ep=.62+.16*np.sin(x*5.2)+.05*np.sin(x*11); c=paint(c,1-sm((d-ep)/.05),(.62,.33,.26)); cells=np.abs(np.sin(x*15+n2*.5))*np.abs(np.sin(d*17+x*2)); c=paint(c,(d<ep)*(cells>.80),(.38,.15,.24)); c=paint(c,(np.abs(d-ep)<.055),(.30,.12,.09)); c=paint(c,1-sm((d-.13)/.04),(.44,.26,.18)); fat=sm((-z-4.0+.25*n1)/.3); cb=np.abs(np.sin(x*2.1+z))*np.abs(np.sin(z*2.3-x)); c=paint(c,fat,mix((.95,.80,.45),(.80,.58,.28),(cb<.16)*1.)); return c
hol=lambda x,z:np.abs(z-ZV)<RV+.15
O1,O2=section((-6.2,6.2),lambda x,y:top(x,y),-7.2,colr,y=YF,nx=560,nz_=520,back=4.2,topcol=(.50,.30,.21),ny=70,hole=hol); VS=[]
for o in (O1,O2): V=np.zeros(len(o.data.vertices)*3,np.float32); o.data.vertices.foreach_get('co',V); VS.append((o,V.reshape(-1,3).astype(float)))
TB=Tube((-7,7),z=ZV,y=YF-.02,n=3,Rc=.40,sp=2.3,q=.6,seed=2)
al=beads([[-.15,0,.06],[.15,0,.06],[0,0,-.12],[0,.03,.08]],[.13,.13,.13,.10],F_('alb',(.96,.64,.20),bump=.35,nscale=8,coat=.35),j=.07); AL=[(inst(al),r.uniform(0,14),r.uniform(-.68,.68),r.uniform(0,.5),r.uniform(0,6,3),i/26.) for i in range(26)]
wa=ball(F_('wat',(.36,.66,.98),rough=.12,coat=.9,mottled=.03),2,(.062,)*3); WI=[(inst(wa),r.uniform(0,14),r.uniform(-.75,.75),r.uniform(0,.6)) for _ in range(120)]; WO=[]
for i in range(330): x=r.uniform(-4.2,4.2); up=r.uniform()<.80; z=r.uniform(-.25,1.35) if up else r.uniform(-4.8,-2.7); WO.append((inst(wa),x,z,r.uniform(6,118),up,r.normal(0,1,3),r.uniform(.8,1.5)))
CF=[(lambda zc,ph,am,rr:(obj(np.zeros((90*7,3)),grid(90,7),F_('cof',(.96,.82,.72),rough=.5,bump=.2)),zc,ph,am,rr))(r.uniform(-.3,1.45) if i<15 else r.uniform(-4.4,-2.7),r.uniform(0,6),r.uniform(.06,.16),r.uniform(.020,.045)) for i in range(24)]
a7=np.linspace(0,2*np.pi,7); xs=np.linspace(-6.3,6.3,90)
# thumb
v,f_=ico(5); tm=F_('thu',(.40,.22,.15),bump=.35,nscale=14,mottled=.15,coat=.15); t=v.copy(); zt=t[:,2]; V=np.column_stack([t[:,0]*.98,t[:,1]*.86,np.where(zt<0,zt*.95,zt*.95+np.clip(zt,0,1)*6.5)]); TH=empty(); o_=obj(V,f_,tm); o_.parent=TH
nm=F_('nail',(.80,.58,.50),rough=.25,coat=.7,bump=.05); u,w=np.meshgrid(np.linspace(-1,1,24),np.linspace(-1,1,24),indexing='ij'); X_=u*.50*np.sqrt(np.clip(1-.88*np.abs(w)**4.5,0,1)); NL=np.column_stack([X_.ravel(),(-.875+.40*X_**2).ravel(),(.72+w*.60-.12*(u**2)*(w<0)).ravel()]); n_=obj(NL,grid(24,24)[:,::-1],nm); n_.parent=TH
view=std((.3,-13.2,3.2),(0,0,-.25),fs=20.); cy=lambda f:2*np.pi*f/60.
def swell(x,y,z,S,P):
    k=np.clip((z-(ZV+RV+.15))/(2.35-ZV-RV-.15),0,1.05); kd=np.clip(((ZV-RV-.15)-z)/3.,0,1); pit=np.exp(-((x-.35)/1.05)**4-((y-YF-.0)/1.25)**2); return z+1.35*S*k-.45*S*kd-1.18*P*pit*k**1.2
def frame(f):
    S=ss(f,14,128); P=ss(f,166,186)*(1-.22*ss(f,196,222)); 
    for o,V in VS: W=V.copy(); W[:,2]=swell(V[:,0],V[:,1],V[:,2],S,P); setv(o,W)
    for o,zc,ph,am,rr in CF: z=swell(xs,YF+0*xs,zc+am*np.sin(xs*1.6+ph)+.06*np.sin(xs*4+ph),S,P); C=np.column_stack([xs,YF-.04+0*xs,z]); setv(o,(C[:,None]+rr*np.stack([0*a7,np.cos(a7),np.sin(a7)],-1)[None]).reshape(-1,3))
    TB.set(lambda x:RV+0*x,f,T=60)
    for o,x,z,y,rt,u in AL: k=1-ss(f,10+u*95,30+u*95) if u>.22 else 1; X_=(x+14*f/120.)%14-7; put(o,(X_,YF+.02+y*.4-.12,ZV+z*(.95-.1*S)),rt+X_*.5,s=max(k,1e-3),hide=k<.01)
    for i,(o,x,z,y) in enumerate(WI): X_=(x+14*f/120.)%14-7; put(o,(X_,YF-.05+y*.5,ZV+z*.95),hide=i/120.<.45*S)
    for o,x,z,t0,up,v_,s in WO:
        u=ss(f,t0-14,t0+16); a=ZV+(RV*.75 if up else -RV*.75); e=float(swell(A_([x]),A_([YF]),A_([z]),S,P)[0]); put(o,(x+.18*v_[0]*(1-u)+.05*math.sin(cy(f)+v_[1]*4),YF-.10-.03*abs(v_[2]),a*(1-u)+e*u+.04*math.cos(cy(f)+v_[2]*4)),s=s*min(1,max((f-t0+14)/6.,1e-3)),hide=f<t0-14)
    zt=2.35+1.35*S; d=ss(f,146,168); up=ss(f,196,222); zc=8.6*(1-d)+(zt+.93-0.*P)*d-1.18*ss(f,166,186)*(1)+0; zc=zc*(1-up)+9.6*up; put(TH,(.35,YF+.15,zc),(-.10,0,.12)); hide(TH,f<140 or f>232)
