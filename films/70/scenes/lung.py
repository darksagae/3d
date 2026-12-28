# lung tissue. A lung fluke comes (0-56), a second one (30-90); a wall grows round them, a cave (60-130); it opens into a small airway, brown sputum with eggs is coughed up (134-219)
exec(open(HERE+'/lib.py').read()); r=R3(12); xs=np.linspace(-4.4,4.4,500); zs=np.linspace(-7.2,5.6,680); X,Z=np.meshgrid(xs,zs,indexing='ij'); P2=np.column_stack([X.ravel(),Z.ravel()]); from scipy.spatial import cKDTree
q=[]
for i,x in enumerate(np.arange(-5.4,5.6,.80)):
    for z in np.arange(-8.2,6.8,.86): q.append((x+r.normal(0,.10),z+.43*(i%2)+r.normal(0,.10)))
q=A_(q); kd=cKDTree(q); dd,ii=kd.query(P2,k=2); edge=dd[:,1]-dd[:,0]; CC=A_([-.25,-.75]); CR_=1.75
AIR=lambda x:1.28+.10*np.sin(np.asarray(x)*1.1)     # centre line of the airway (z as function of x), rising to the right
AZ=lambda x:1.95+.22*(np.asarray(x)+4.4); RA=.62
da=np.abs(P2[:,1]-AZ(P2[:,0]))-RA; dome=np.sqrt(np.clip(edge/.62,0,1)); air0=edge>.085
C0=np.tile(A_([.86,.52,.48]),(len(P2),1))*(1+.06*nz(P2,6,3))[:,None]; C0=paint(C0,air0*1.,(.80,.44,.42)); C0=paint(C0,(edge<.085)*(nz(P2,16,5)>.9),(.52,.22,.34)); C0=paint(C0,(edge<.05)*(nz(P2,9,8)>.2),(.70,.12,.10)); Y0=-1.0+np.where(air0,.62*dome,0)
wall=1-sm((da-.26)/.05); C0=paint(C0,wall,(.90,.66,.58)); C0=paint(C0,wall*(np.abs(da-.16)<.045),(.66,.26,.24)); Y0=Y0*(1-wall)-1.0*wall
hole=da<-.03; G=grid(500,680); FC=cmesh('lg',np.column_stack([P2[:,0],Y0,P2[:,1]]),G[~hole[G].any(1)],C0,vmat('lgm',rough=.38,bump=.18,ns=9,coat=.45,mott=.05))
ux=np.linspace(-5,5,420); ua=np.linspace(0,np.pi,70); UX,UA=np.meshgrid(ux,ua,indexing='ij'); qd=np.column_stack([UX.ravel(),UA.ravel()]); cl=(np.maximum(np.abs(((UX*6)%1)-.5),np.abs(((UA*5+.5*(np.floor(UX*6)%2))%1)-.5))).ravel(); CD=np.tile(A_([.90,.62,.56]),(len(qd),1)); CD=paint(CD,cl>.44,(.66,.36,.34)); DU=cmesh('br',np.stack([UX,-1.0+RA*np.sin(UA)*1.1,AZ(UX)+RA*np.cos(UA)],-1).reshape(-1,3),grid(420,70),CD,vmat('brm2',rough=.28,bump=.2,ns=9,coat=.6,mott=.05))
cm=tubed([[0,0,0],[.02,0,.08],[.05,0,.15]],.008,F_('cil',(.95,.80,.72)),4); CI=[(inst(cm),x,g) for x in np.linspace(-4.3,4.3,150) for g in (1,-1)]
n=80; t=np.linspace(0,1,n); WM_=vmat('flk',rough=.30,bump=.35,ns=16,coat=.5,mott=.10); FL=[cmesh(f'pf{k}',np.zeros((n*66,3)),grid(n,66),leafc(n,body=(.42,.17,.10),gut=(.16,.05,.03)),WM_) for k in (0,1)]
RO=[sp([(-5.6,-4.6),(-3.6,-3.4),(-1.9,-2.0),(-.95,-1.35)],200),sp([(5.6,-4.4),(3.4,-3.2),(1.5,-1.6),(.55,-.55)],200)]
v,f_=ico(3); EGm=data(v*A_([.12,.07,.07]),f_,F_('fegg',(.72,.46,.12),rough=.25,coat=.7)); EG=[(inst(EGm),r.uniform(),r.normal(0,1,3),k) for k in range(70)]
sm1=see('spu',(.42,.17,.06),.62,rough=.15,coat=1.); SPm=ball(sm1,3,(1.3,.8,.8),b=.16,fr=2); SPU=[(inst(SPm),r.uniform(),r.normal(0,1,3),r.uniform(.13,.30)) for _ in range(46)]; rb=rbcd(.12); RB=[(inst(rb),r.uniform(),r.normal(0,1,3),r.uniform(0,6,3)) for _ in range(46)]
CE=[((macrophage(.20,k%4+3,l=3) if k%3==0 else (eos(.17,k%5+2) if k%3==1 else lymphocyte(.15,k%4+2,l=3))),2*np.pi*k/40+r.normal(0,.05),r.uniform(),r.uniform(0,.22)) for k in range(40)]
GATE=A_([.55,.9]); view=std((2.0,-13.6,2.4),(0,0,-.55),fs=4.5,lens=44); air=ball(see('o2',(.72,.84,.95),.35,rough=.05,coat=1.),1); O2=[(inst(data(np.vstack([ico(1)[0]*.030+[-.022,0,0],ico(1)[0]*.030+[.022,0,0]]),np.vstack([ico(1)[1],ico(1)[1]+len(ico(1)[0])]),see('o2',(.72,.84,.95),.35))),r.uniform(),r.normal(0,1,3)) for _ in range(60)]
dg=np.hypot(P2[:,0]-CC[0],P2[:,1]-CC[1])*(1+.05*nz(P2,1.4,6)); th_=np.arctan2(P2[:,1]-CC[1],P2[:,0]-CC[0])
gx=GATE[0]; ch=np.abs(P2[:,0]-gx-.10*np.sin(P2[:,1]*3)); chz=(P2[:,1]>CC[1]+1.2)*(P2[:,1]<AZ(P2[:,0])-RA+.05)
def pos(k,f):
    t0=(0,30)[k]; u=ss(f,t0,t0+58); i=u*185+14*0; return u,i
def frame(f):
    cv=ss(f,52,112); wl=ss(f,62,132); op=ss(f,134,152); c=C0.copy(); y=Y0.copy(); 
    # tracks
    for k,RD in enumerate(RO):
        u,i=pos(k,f); tr=RD[:max(2,int(i))]; dt,_=cKDTree(tr).query(P2); m=(1-sm((dt-.30)/.14))*(da>.3)*(1-wl*.7)*min(1,u*8); c=paint(c,m*.85,(.50,.06,.05)); y=y*(1-m)+(-.62)*m
    m=(1-sm((dg-CR_*cv)/.10))*(cv>.03); e=(1-sm((dg-(CR_*cv+.52*wl))/.09))*(cv>.02)*(da>.27); c=paint(c,e,mix((.90,.80,.72),(.72,.56,.50),.5+.5*np.sin(dg*38))); y=y*(1-e)+(-1.04)*e; c=paint(c,e*(1-sm((dg-CR_*cv-.16)/.05)),(.74,.36,.32)); c=paint(c,m,(.36,.11,.07)); y=y*(1-m)+m*(-1.0+.95*np.sqrt(np.clip(1-(dg/(CR_*max(cv,.05)))**2,0,1)))
    g=(1-sm((ch-.26*op)/.07))*chz*op; c=paint(c,(1-sm((ch-.44*op)/.07))*chz*op,(.80,.50,.42)); c=paint(c,g,(.40,.13,.08)); y=y*(1-g)+g*(-.72); setv(FC,np.column_stack([P2[:,0],y,P2[:,1]])); setc(FC,c); FC.data.update()
    for k,RD in enumerate(RO):
        u,i=pos(k,f); s=np.clip(i+(34-34*t)*(1-.0)-34+20,0,199); base=np.column_stack([np.interp(s,np.arange(200),RD[:,0]),0*t-1.22,np.interp(s,np.arange(200),RD[:,1])]); L=1.55; hd=RD[min(199,int(i))]; T=(RD[min(199,int(i)+6)]-RD[max(0,int(i)-6)]); T/=np.linalg.norm(T)+1e-9; a0=math.atan2(T[1],T[0]); a=a0+ss(u,.7,1.)*((.5,-.9)[k]); d=A_([math.cos(a),math.sin(a)]); ctr=A_([(-.95,.42)[k],(-1.05,-.45)[k]]); mid=hd*(1-ss(u,.75,1.))+ctr*ss(u,.75,1.); pu=.10*math.sin(f*.20+k*2); Q=np.column_stack([mid[0]+d[0]*L*(1+pu)*(.5-t)-d[1]*.10*np.sin(t*5-f*.12),0*t-1.16+.30*cv,mid[1]+d[1]*L*(1+pu)*(.5-t)+d[0]*.10*np.sin(t*5-f*.12)]); setv(FL[k],leafv(Q,(.15*(1-2*k),-1,.2),.46*(1-.5*pu),.24,rip=.05,ph=-f*.2+k))
    for C,a,q_,w in CE:
        t0=58+46*q_; u=ss(f,t0,t0+28); rr_=CR_*cv+.30+w; e=A_([CC[0]+rr_*math.cos(a),-1.16,CC[1]+rr_*math.sin(a)]); blk=(e[2]>AZ(e[0])-RA-.25) or (abs(e[0]-gx)<.5 and e[2]>0); C.at(e+A_([1.6*(1-u)*math.cos(a),-.3*(1-u),1.6*(1-u)*math.sin(a)]),(0,a*3+.1*math.sin(f*.1+a),0),max(1e-3,min(1,u*2.5)*(1-.35*ss(f,130,170)))); hide(C.e,u<=0 or blk)
    def road(b,v):   # out of the cave, up the channel, along the airway to the right
        A=A_([CC[0]+1.0*np.clip(v[0]*.6,-1,1),CC[1]+.8*np.clip(v[2]*.5,-1,1)+.25]); B=A_([gx,.75]); Bz=A_([gx+.05,float(AZ(gx))-.35]); E=A_([5.4,float(AZ(5.4))-.22+.22*v[2]*.8]); 
        if b<.34: p=lerp(A,B,sm(b/.34))
        elif b<.48: p=lerp(B,Bz,(b-.34)/.14)
        else: p=lerp(Bz,E,((b-.48)/.52)**1.25)
        return p
    for o,q_,v,s in SPU: b=(f-136-62*q_)/64.; g=ss(f,96+20*q_,120+20*q_); p=road(float(np.clip(b,0,1)),v); put(o,(p[0],-1.06-.10*abs(v[1]),p[1]),v,s*max(g,1e-3)*(.8 if .3<b<.5 else 1),hide=g<=0 or b>=1)
    for o,q_,v,k in EG: b=(f-138-60*q_)/64.; g=ss(f,92+30*q_,104+30*q_); p=road(float(np.clip(b,0,1)),v); put(o,(p[0]+.08*v[1],-1.24-.08*abs(v[1]),p[1]+.05*v[0]),v+f*.02,max(g,1e-3),hide=g<=0 or b>=1)
    for o,q_,v,rt in RB: b=(f-140-58*q_)/64.; g=ss(f,60+40*q_,74+40*q_); p=road(float(np.clip(b,0,1)),v); put(o,(p[0]+.12*v[1],-1.20-.06*abs(v[1]),p[1]+.10*v[0]),rt+f*.03,max(g,1e-3),hide=g<=0 or b>=1)
    br=math.sin(f*2*np.pi/73.)
    for o,q_,v in O2: x=-5+10*((q_+.10*br+.5)%1); put(o,(x,-1.15-.1*abs(v[1]),float(AZ(x))+.42*np.clip(v[2]*.5,-1,1)+.1),v*3+f*.05,1.5,hide=False)
    for o,x,g in CI: put(o,(x,-1.04,float(AZ(x))+g*RA),(math.pi if g>0 else 0,.35*math.sin(f*.6-x*2.2)*(1 if g<0 else -1),.0))
    view()
