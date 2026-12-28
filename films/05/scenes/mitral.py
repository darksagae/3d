# mitral valve seen from the left atrium. MODE rheum: 0-39 healthy beat, 40-180 the corners fuse, the leaflets thicken (each 40 frames one beat), 200-239 loop; balloon: 0-60 the balloon passes, 60-110 fills and splits the corners, 110-140 leaves, 160-199 opens better (loop)
# veg: 0-30 small clots on the edge, 30-130 bacteria and fibrin grow to a lump, 130-199 a piece breaks away ; mech: metal valve with two discs, loop 0-39
MD=os.environ.get('MODE','rheum'); r=R3(5); RX,RY=(2.35,1.75) if MD!='mech' else (2.08,1.90); NU,NV=150,44
def le(side,op,fuse,th,gap=0.,hole=0.):     # one leaflet: hinge ring to free edge. x along the line where they meet
    u=np.linspace(0,1,NU); v=np.linspace(0,1,NV); a=np.pi*u if side>0 else np.pi+np.pi*u; hx,hy=RX*np.cos(a),RY*(1. if side>0 else 1.12)*np.sin(a); s=np.sin(np.pi*u)
    ylin=-.34*RY+.10*np.sin(6*a)*1; scal=.045*np.sin(u*np.pi*7)*(1-fuse*.6)
    xe=RX*(.965*np.cos(a)); yc=np.where(side>0,ylin+gap*s,ylin-gap*s); zc=np.full(NU,-.62)
    w=np.clip((s-(.12+.62*fuse))/(1-(.12+.62*fuse)),0,1)**(.75); lift=(1.12-.72*fuse) if side>0 else (.62-.44*fuse); yo=yc+side*lift*w*op; zo=zc-(1.05-.30*fuse)*w*op-.10*op
    e=np.stack([xe*(1-.10*op*w),yo,zo],-1); h=np.stack([hx,hy,0*hx],-1); V=h[:,None]*(1-v)[None,:,None]+e[:,None]*v[None,:,None]
    bel=np.sin(np.pi*v)[None]*s[:,None]; V[...,2]-=(.10+.20*(1-op))*bel*(1-.6*fuse); V[...,2]+=(.05*np.sin(u*np.pi*8)[:,None]*np.sin(np.pi*v)[None]*(1-op)*(1-fuse)); V[...,1]+=side*.10*op*bel; V[...,2]+=scal[:,None]*(v**4)[None]
    return V.reshape(-1,3)
def shell(V,t):      # two sided leaflet with thickness t(per point)
    P=V.reshape(NU,NV,3); n=np.cross(np.gradient(P,axis=0),np.gradient(P,axis=1)); n/=np.linalg.norm(n,axis=-1)[...,None]+1e-9; n=np.where(n[...,2:]<0,-n,n); t=t.reshape(NU,NV,1); return np.vstack([(P+n*t).reshape(-1,3),(P-n*t).reshape(-1,3)])
g=grid(NU,NV); nn=NU*NV; ed=np.arange(NU)*NV+NV-1; rim=np.column_stack([ed[:-1],ed[1:],ed[1:]+nn,ed[:-1]+nn]); LV_=vmat('leaf',rough=.34,bump=.18,ns=4,coat=.45,mott=.08); LF={}
for s in (1,-1): LF[s]=cmesh(f'lf{s}',np.zeros((2*nn,3)),np.vstack([g if s>0 else g[:,::-1],(g+nn)[:,::-1] if s>0 else g+nn,rim]),np.ones((2*nn,3)),LV_)
us=np.repeat(np.linspace(0,1,NU),NV); vs=np.tile(np.linspace(0,1,NV),NU); ph1=np.column_stack([us*9,vs*3,0*us])
# muscular ring and atrial floor around the valve
flo=vmat('atr',rough=.38,bump=.30,ns=2.2,coat=.45,mott=.14); q=np.linspace(0,2*np.pi,200); k=np.linspace(0,1,60); Q,K_=np.meshgrid(q,k,indexing='ij'); sx=RX*np.cos(Q); sy=RY*np.where(np.sin(Q)>0,1.,1.12)*np.sin(Q); m_=1+1.9*K_; zf=.10*np.exp(-(K_/.05)**2)*0+.10*np.sin(np.pi*np.clip(K_*6,0,1))+3.4*K_**1.9; FP=np.stack([sx*m_,sy*m_,zf-.02],-1).reshape(-1,3); c=np.tile(A_([.36,.060,.050]),(len(FP),1))*(1+.07*nz(FP,.9,3)+.05*nz(FP,3,5))[:,None]; c=c*(1-.55*sm((K_.ravel()-.25)/.5))[:,None]; c=paint(c,(1-sm((K_.ravel()-.02)/.07)),(.72,.42,.32)); cmesh('floor',FP,grid(200,60),c,flo)
# deeper: cords and the red chamber below
dp=F_('deep',(.34,.045,.04),bump=.4,nscale=2,coat=.35); z_=np.linspace(0,1,30); Q2,Z2=np.meshgrid(q,z_,indexing='ij'); obj(np.stack([1.02*RX*np.cos(Q2)*(1+.25*np.sin(np.pi*Z2)),1.08*RY*np.sin(Q2)*(1+.25*np.sin(np.pi*Z2)),-5.6*Z2-.05],-1).reshape(-1,3),grid(200,30),dp); obj(np.stack([np.outer(z_,np.cos(q))*RX*1.1,np.outer(z_,np.sin(q))*RY*1.15,np.full((30,200),-5.4)],-1).reshape(-1,3),grid(30,200),dp)
cm=F_('cord',(.90,.80,.68),bump=.1,coat=.4); CO=[(s,int(i),obj(np.zeros((24*7,3)),grid(24,7),cm)) for s in (1,-1) for i in np.linspace(14,NU-15,9)]
def cord(a,b,rad):
    t=np.linspace(0,1,24)[:,None]; P=a*(1-t)+b*t+np.sin(np.pi*t)*A_([0,0,-.05]); d=(b-a)/np.linalg.norm(b-a); n=np.cross(d,[.3,1,.1]); n/=np.linalg.norm(n); bb=np.cross(d,n); w=np.linspace(0,2*np.pi,7); return (P[:,None]+rad*(np.cos(w)[None,:,None]*n+np.sin(w)[None,:,None]*bb)).reshape(-1,3)
# red cells on the way through
me=rbcd(.145); FL=[(inst(me),r.uniform(0,2*np.pi),math.sqrt(r.uniform()),r.uniform(),r.uniform(0,6,3)) for _ in range({'mech':170,'veg':46}.get(MD,120))]
view=std((0,-4.4,10.8),(0,-.45,-.75),lens=49,fs=11); cyc.area('fr',(-3,-3,9),(0,0,0),3,190,(1,.94,.88))
for o_ in scn.objects:
    if o_.type=='LIGHT' and o_.name!='fr' : o_.data.energy*=.62
cyc.area('in',(.6,-1.2,7),(0,0,-2),1.6,190,(1,.9,.85))
# a balloon on a thin tube, coming through the septum from one side
if MD=='balloon': bm=see('ball',(.70,.82,.92),.62,rough=.08,coat=1.) if 'see' in globals() else F_('ball',(.72,.82,.90),rough=.1,coat=1.,bump=0); tm=F_('cath',(.12,.22,.50),rough=.3,bump=0,coat=.6); BO=obj(np.zeros((60*40,3)),grid(60,40),bm); CT=obj(np.zeros((80*12,3)),grid(80,12),tm)
if MD=='veg':
    ba=ball(F_('cocc',(.42,.22,.62),rough=.35,coat=.4,bump=.1),3,(.055,)*3); pl=blob(F_('plt',(.90,.80,.62),bump=.3,coat=.3),5,.055,3); fb=F_('fib',(.90,.84,.66),bump=.2,coat=.3); lump=vmat('lmp',rough=.5,bump=.7,ns=6,coat=.3,mott=.2); VC=[]
    for j,(s,i,sz,t0) in enumerate(((1,66,.62,0),(-1,88,.46,14),(1,98,.40,26))):
        v,f=ico(5); sh=1+.30*nz(v,2.2,j)+.16*nz(v,5.5,j+4); cc=np.tile(A_([.62,.40,.24]),(len(v),1))*(1+.14*nz(v,4,j+9))[:,None]; cc=paint(cc,np.clip(nz(v,3.5,j+20)-.35,0,1)*1.4,(.40,.03,.03)); o=cmesh(f'vg{j}',v,f,cc,lump); e=empty(); o.parent=e; B=[]
        d=r.normal(0,1,(90,3)); d/=np.linalg.norm(d,axis=1)[:,None]; tr=cKDTree(v); ii=tr.query(d)[1]
        for n_ in range(90): B.append((inst(ba,par=e),v[ii[n_]]*sh[ii[n_]],r.uniform()))
        F2=[]
        for n_ in range(26): p=v[ii[n_]]*1.02; w_=np.cross(p,r.normal(0,1,3)); w_/=np.linalg.norm(w_); t=np.linspace(-.8,.8,24); P=np.cos(t)[:,None]*p+np.sin(t)[:,None]*w_; P/=np.linalg.norm(P,axis=1)[:,None]; P=P*(1.02+.22*nz(P,2.2,j))[:,None]; F2.append(tube(P,.018,fb,6,par=e))
        VC.append((e,o,v*sh[:,None],s,i,sz,t0,B,F2))
    PT=[(inst(pl),r.integers(0,3),r.normal(0,1,3),r.uniform(0,6,3)) for _ in range(46)]; FB=[(inst(ba),r.integers(0,3),r.uniform(),r.normal(0,1,3)) for _ in range(40)]
if MD=='mech':
    car=F_('carb',(.030,.032,.036),rough=.16,bump=.0,mottled=.03,coat=.9); cuf=F_('cuff',(.88,.86,.82),rough=.7,bump=.8,nscale=16,coat=0,mottled=.06); q3=np.linspace(0,2*np.pi,160); RM=1.62
    tube(np.column_stack([2.0*np.cos(q3),1.92*np.sin(q3),0*q3+.02]),.36,cuf,18); hz=np.array([-.38,-.30,.26,.34,.30,-.26,-.38]); hr=np.array([1.60,1.72,1.72,1.66,1.58,1.58,1.60]); obj(np.stack([np.outer(hr,np.cos(q3)),np.outer(hr,np.sin(q3)),np.outer(hz,np.ones(160))],-1).reshape(-1,3),grid(7,160)[:,::-1],car)
    hf=[]; 
    for s in (1,-1): t=np.linspace(0,np.pi,60); rr=np.linspace(0,1,16); X_=np.outer(rr,np.cos(t))*1.55; Y_=np.outer(rr,np.sin(t))*1.52+.03; top=np.stack([X_,s*Y_,0*X_+.05],-1).reshape(-1,3); bot=top-A_([0,0,.10]); G=grid(16,60) if s<0 else grid(16,60)[:,::-1]; e=empty((0,s*.16,0)); edge=np.r_[np.arange(60)+15*60]; rimf=np.column_stack([edge[:-1],edge[1:],edge[1:]+960,edge[:-1]+960]); st=np.r_[np.arange(16)*60]; en=st+59; fl_=np.vstack([np.column_stack([st[:-1],st[1:],st[1:]+960,st[:-1]+960]),np.column_stack([en[:-1],en[1:],en[1:]+960,en[:-1]+960])]); obj(np.vstack([top,bot]),np.vstack([G,G[:,::-1]+960,rimf,fl_]),car).parent=e; hf.append((e,s))
    sut=F_('sut',(.10,.32,.22),rough=.4,bump=0,coat=.3); [tube(np.array([[1.86*math.cos(a),1.86*math.sin(a),.33],[2.10*math.cos(a),2.10*math.sin(a),.34],[2.36*math.cos(a),2.36*math.sin(a),.10]]),.035,sut,8) for a in np.linspace(0,2*np.pi,17)[:-1]]
def openv(p):       # open while the ventricle fills
    return float(sm((p-.42)/.10)*(1-.35*sm((p-.60)/.10)+.30*sm((p-.80)/.08))*(1-sm((p-.93)/.07)))
def frame(f):
    p=(f%40)/40.; op=openv(p); fuse=0.; th=.022; dis=0.; sp=0.
    if MD=='rheum': fuse=ss(f,40,180); dis=ss(f,30,185)
    if MD=='balloon': sp=ss(f,72,104); fuse=1-.62*sp; dis=1.; fill=ss(f,58,100)*(1-ss(f,112,126)); 
    if MD=='veg': fuse=.30; dis=.45
    t_=th+.050*dis*(.35+.65*vs**1.5)*(1+.5*nz(ph1,1.2,4))+.045*dis*np.exp(-((vs-.96)/.07)**2)
    hold=0.
    if MD=='balloon': hold=ss(f,30,56)*(1-ss(f,118,138)); op=op*(1-hold)+hold*(.55+.9*fill)
    ED={}
    for s in (1,-1):
        V=le(s,min(op,1.35),fuse,th); 
        if MD=='mech': V=V*0+A_([0,0,-9.])
        setv(LF[s],shell(V,np.clip(t_,.012,.2))); c=np.tile(A_([.80,.60,.46]),(nn,1))*(1+.04*nz(ph1,1.5,7))[:,None]; c=paint(c,.55*dis*np.clip(.5+.8*nz(ph1,1.1,11),0,1),(.96,.90,.80)); c=paint(c,.55*dis*np.clip(nz(ph1,2.2,15)-.25,0,1),(.74,.24,.18)); cz=np.exp(-((np.abs(us-.5)-(.5-.5*(.10+.36*fuse)))/.03)**2)*(vs>.72)*fuse; c=paint(c,.6*cz*(1-sp),(.97,.93,.86)); 
        if sp>0: c=paint(c,np.exp(-((np.abs(us-.5)-.335)/.05)**2)*sm((vs-.75)/.2)*sp*.9,(.72,.07,.06))
        setc(LF[s],np.vstack([c,c])); ED[s]=V.reshape(NU,NV,3)
    for s,i,o in CO:
        a=ED[s][i,-1]; b=A_([1.25*np.sign(i-NU/2+.1)*(-1 if s>0 else 1)*1.,-.35+.15*s,-4.6]); b[0]=1.25*np.sign(a[0]+1e-3); setv(o,cord(a,b,.030+.028*dis)); hide(o,MD=='mech')
    # blood: cells gather above, pass while it is open
    wid=(1.25-.80*fuse)*(1. if MD!='mech' else 1.) ; hy=(.52-.30*fuse)
    for o,a,q_,u,rt in FL:
        k=(u+f/80.)%1.; z=3.4-7.6*k; near=math.exp(-((z+1.1)/1.0)**2); far_x=1.9*q_*math.cos(a); far_y=1.45*q_*math.sin(a); x=far_x*(1-near)+near*wid*q_*math.cos(a); y=far_y*(1-near)+near*(-.34*RY+.25+hy*q_*math.sin(a)); 
        if MD=='mech': x=far_x*.78; y=far_y*.95; x=x; 
        op_t=openv(((f+ (z+1.0)*0)%40)/40.); vis=(z>.55) or op_t>.35 or z<-2.0; put(o,(x,y,z),rt+k*7,s=max(1e-3,min(1.,8*k,8*(1-k)))*(1. if vis else .001)); hide(o,not vis or (MD=='balloon' and hold>.05) or (MD=='veg' and z>-.4 and False))
    if MD=='balloon':
        a=ss(f,0,34); out=ss(f,124,152); z0=3.6*(1-a)+3.8*out-.85; L=1.55; tt=np.linspace(-1,1,60); wa=np.linspace(0,2*np.pi,40); prof=(1-np.abs(tt)**6)**.5; waist=1-.42*np.exp(-((tt-.02)/.22)**2)*(1-ss(f,84,102)); R_=.10+(1.02*fill)*prof*waist; cx,cy=0.05,-.34*RY+.22; V=np.stack([cx+R_[:,None]*np.cos(wa)[None]*1.08,cy+R_[:,None]*np.sin(wa)[None],np.repeat((z0+L*tt)[:,None],40,1)],-1).reshape(-1,3); setv(BO,V); s_=np.linspace(0,1,80); P=np.column_stack([cx-4.6*s_**2.2,cy+.9*s_**2,z0-L-.35+(2*L+.4+2.4)*np.sin(s_*np.pi/2)]); T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[0,1,0]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); w=np.linspace(0,2*np.pi,12); setv(CT,(P[:,None]+.085*(np.cos(w)[None,:,None]*N[:,None]+np.sin(w)[None,:,None]*B[:,None])).reshape(-1,3)); hide(BO,out>.98); hide(CT,out>.98)
    if MD=='mech':
        for e,s in hf: a=np.radians(4+78*op); e.rotation_euler=(-s*a if s>0 else -s*a,0,0)
    if MD=='veg':
        CP=[]
        for j,(e,o,v,s,i,sz,t0,B,F2) in enumerate(VC):
            gr=.16*ss(f,2+t0*.3,30+t0*.3)+.84*ss(f,34+t0,130+t0*.4); p0=ED[s][i,-4]+A_([0,.05*s,.10+.55*sz*gr]); br=0.
            if j==0: br=ss(f,140,190); p0=p0+A_([.5*br,-.25*br,-4.6*br**1.6]) if br>0 else p0
            put(e,p0,(.12*math.sin(2*np.pi*p+j),.12*math.cos(2*np.pi*p+j),.6*j+2.5*br),s=max(.01,sz*gr)); hide(e,br>.97); CP.append((p0,sz*gr))
            for b,q_,u in B: hide(b,u>ss(f,34+t0,120+t0) or br>.97); b.location=tuple(q_*1.02); b.scale=(1/max(.2,sz*gr/ .42)*.42/.42*1.6*.42,)*3 if False else (min(4.,.85/max(.05,sz*gr)*.9),)*3
            for t in F2: hide(t,gr<.35 or br>.97)
        for n_,(o,j,d,rt) in enumerate(PT): a=ss(f,0+n_*.4,14+n_*.4); p0,g_=CP[j]; dd=d/np.linalg.norm(d); tgt=p0+dd*A_([1,1,.5])*(.10+.55*g_); put(o,tgt+A_([1.6*d[0],1.2*d[1],2.4])*(1-a),rt,s=1-ss(f,60,90)*.0,hide=(j==0 and f>140) or f>100 or a<=0)
        for n_,(o,j,u,d) in enumerate(FB): t1=28+u*70; a=ss(f,t1-22,t1); p0,g_=CP[j]; put(o,p0+A_([1.7*d[0],1.4*d[1],3.])*(1-a)+d/np.linalg.norm(d)*g_*.8*a,(0,0,0),hide=a<=0 or a>=1)
