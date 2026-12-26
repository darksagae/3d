# block of brown forearm skin, cut open at the front. MODE: cut (0-160 blade, blood, clot), close (0-200 stitched, heals to a thin line), wide (0-240 soil washed out, granulation rises, skin creeps in, edges pulled in), keloid (0-160 scar grows over its borders)
MD=os.environ.get('MODE','cut'); HO=(5.2,.62) ; BR=A_([.155,.070,.040]); r=R3(4)
P=dict(w=0.,D=5.2,fill=0.,kind=0.,ep=0.,scab=0.,raise_=0.,pale=0.,soil=0.,pull=0.,kel=0.,fib=1.)
S0=lambda x,y:2.6+.08*np.sin(2.2*x+.3*y)+.04*np.sin(5*x+.4*y)
def yf(y): return np.ones_like(y) if MD in('cut','close') else np.sqrt(np.clip(1-(np.clip(y+1.3,0,None)/3.4)**2,0,1))
def half(d,y,w=None):   # half width of the wound at depth d
    w=(P['w'] if w is None else w)*yf(y); D=P['D']*(yf(y)**.6); u=np.clip(d/np.maximum(D,1e-3),0,1); q=.75 if MD in('cut','close') else .33; return np.where(d<D,w*(1-u)**q,0)
def floor_(x,y):         # depth of the bare wound floor under x
    w=np.maximum(P['w']*yf(y),1e-3); D=P['D']*(yf(y)**.6); q=.75 if MD in('cut','close') else .33; return np.where(np.abs(x)<w,D*(1-(np.abs(x)/w).clip(0,1)**(1/q)),0)
def zt(x,y):
    s=S0(x,y); fd=floor_(x,y); top=fd*(1-P['fill']); lip=.10*np.exp(-((np.abs(x)-P['w'])/.35)**2)*(P['w']>.05)*yf(y)*(1-P['pale'])
    h=s-top+lip+P['raise_']*np.exp(-(x/max(P['w']*.8,.12))**2)*yf(y)
    if P['kel']>0: k=P['kel']; a=2.3*k+.25; h=h+1.35*k*np.clip(1-(x/a)**2-((y+1.3)/(2.6*k+.6))**2,0,1)**.5*(1+.10*np.sin(4*x+y*2)+.06*np.sin(9*x))
    return h
def tissue(x,z,y,top=False):
    s=S0(x,y); d=s-z; sg=np.sign(x); H=half(np.clip(d,0,None),y); ax=np.abs(x); X=x-sg*H*np.exp(-np.clip(ax-H,0,None)/2.5); fl=floor_(x,y); inn=(ax<H)&(fl-d>.05) if top else ax<H
    if P['kel']>0: d=np.where(d<0,0,d)
    jn=.92+.24*np.sin(3.1*X)+.11*np.sin(7*X+1); n=nz(np.column_stack([X,z,y*.7]),4,3); n2=nz(np.column_stack([X*1.,z,y]),13,8)
    c=np.tile(A_([.80,.50,.40]),(len(x),1))*(1+.06*n[:,None]); wv=np.sin(d*9+2.2*np.sin(X*1.7+d)+1.1*n); c=paint(c,(wv>.55)*.5,(.90,.66,.54)); c=paint(c,(wv<-.75)*.4,(.62,.32,.26))
    ep=d<jn; c=paint(c,ep*1.,(.70,.40,.31)); cx=np.sin(X*17+np.floor(d*8)*2.1)*np.sin(d*25); c=paint(c,ep*(cx>.70),(.36,.15,.20)); c=paint(c,ep*sm((d-jn+.30)/.25)*.85,(.24,.10,.07)); c=paint(c,(d<.20)*1.,(.55,.36,.25)); c=paint(c,(d<.20)*(np.sin(d*110+3*np.sin(X))>.4)*.5,(.38,.22,.15))
    fat=sm((d-4.5-.25*np.sin(X*1.7))/.3); gx=np.sin(X*4+np.floor(d*2.2)*1.6)*np.sin(d*6.9); c=paint(c,fat,(.94,.76,.36)); c=paint(c,fat*(np.abs(gx)<.10),(.80,.52,.24))
    if top: c=paint(c,d<.16,BR*1.); c=c*(1+.10*n2[:,None]*(d<.16)[:,None]); ed=np.exp(-((ax-H)/.25)**2)*(d<.3)*(P['w']>.05)*yf(y); raw=(np.abs(d-fl)<.12)*(fl>.12)*(P['fill']<.99); c=paint(c,raw*.42,(.78,.10,.07)); c=paint(c,ed*.35*(1-P['pale']),(.60,.16,.12))
    elif True: c=paint(c,(d<.05)*1.,BR)
    # new tissue inside the wound
    k=P['kind']; q=np.zeros(len(x)); cl=A_([.36,.018,.016]); c1=np.tile(cl,(len(x),1))*(1+.16*n2[:,None]); c1=paint(c1,(np.sin(X*19+n*2+d*7)>.86)*.5*P['fib'],(.72,.50,.34))
    g=np.tile(A_([.74,.13,.11]),(len(x),1))*(1+.15*n2[:,None]); g=paint(g,(np.abs(np.sin(x*7+.6*n))>.93)*.8,(.52,.02,.02)); sc=np.tile(A_([.84,.60,.52]),(len(x),1))*(1+.04*n[:,None]); sc=paint(sc,(np.sin(d*22+.8*n)>.5)*.5,(.93,.76,.68))
    new=c1*max(0,1-k)+g*max(0,1-abs(k-1))+sc*max(0,k-1); c=paint(c,inn*1.,new)
    if P['w']>0:
        W=P['w']*yf(y); cov=ax>W*(1-P['ep']); lid=d-floor_(x,y)*(1-P['fill']); te=.16+.42*np.clip((ax-W*(1-P['ep']))/.5,0,1)*(.45+.55*P['pale']); e=inn*cov*(lid<te)*(P['ep']>0); c=paint(c,e*1.,(.66,.38,.30)); c=paint(c,e*(lid>te-.10)*.8,(.32,.14,.10)); 
        if top: c=paint(c,e*1.,BR*(1.35-.10*P['pale'])+A_([.10,.03,.03])*(1-P['pale']))
        if P['scab']>0: c=paint(c,inn*(lid<.34)*(~cov)*P['scab'],(.12,.02,.015))
        if P['soil']>0: c=paint(c,inn*(lid<.30)*(n2+.8*n>-.1)*P['soil'],(.23,.12,.06))
    if P['kel']>0:
        k=P['kel']; a=2.3*k+.25; dome=np.clip(1-(x/a)**2,0,1); zb=s-2.9*k*dome**.5; ins=(z<=s+3)*(z>zb)*(ax<a)*(((y+1.3)/(2.6*k+.6))**2+(x/a)**2<1); hh=zt(x,y)-z
        kc=np.tile(A_([.82,.46,.42]),(len(x),1)); bd_=np.sin((z-s)*7+1.6*np.sin(x*3.1)+1.2*n)*np.cos(x*2.2+z*1.5+n); kc=paint(kc,sm((bd_-.05)/.25)*.9,(.95,.70,.64)); kc=paint(kc,(bd_<-.65)*.6,(.62,.24,.24)); c=paint(c,ins*(hh>.30),kc); c=paint(c,ins*(hh<=.30),(.62,.36,.28)); c=paint(c,ins*(hh<=.30)*(hh>.20),(.26,.11,.08))
        if top: c=paint(c,ins*1.,A_([.42,.17,.13])); c=c*(1+.05*n2[:,None])
        else: c=paint(c,ins*(hh<.05),(.42,.17,.13))
    return c
def col(x,z,d): return tissue(x,z,np.full(len(x),-1.3))
def topc(x,y,z): return tissue(x,z-1e-3,y,True)
S=[None,None]; VV=[]; view=std((2.0,-14.5,7.4),(.05,0,.25 if MD!='cut' else .1),fs=1.8)
vs=F_('vs',(.70,.07,.06),coat=.4); vb=F_('vb',(.22,.20,.48),coat=.4); PX=[]
for z0,m,rr,s in ((-1.75,vs,.15,1),(-2.35,vb,.18,2)):
    for sg in (-1,1): x=np.linspace(0,6.,60)*sg; PX.append((np.column_stack([x,-1.34+0*x,z0+.18*np.sin(x*1.1+s)]),m,rr,sg))
for x0 in np.arange(-5.1,5.4,1.02): a=np.linspace(0,1,36); PX.append((np.column_stack([x0+.18*np.sin(a*np.pi)+.36*(a-.5),-1.34+0*a,-1.7+3.0*np.sin(np.pi*a)**.55]),vs,.05,np.sign(x0+.01)))
def vessels():
    for o in VV: bpy.data.objects.remove(o)
    VV.clear(); k=P['kel']
    for Q,m,rr,sg in PX:
        V=Q.copy(); d=S0(V[:,0],V[:,1])-V[:,2]; H=half(d,V[:,1]); V[:,0]+=sg*H*np.exp(-np.abs(V[:,0])/2.5); keep=(np.abs(V[:,0])>H+.10*(1-P['pale']))|(H<.004)
        if P['w']<.02: keep[:]=True
        if k>0: keep&=~((np.abs(V[:,0])<2.3*k+.35)&(V[:,2]>2.6-2.9*k-.25))
        i=np.where(keep)[0]
        if len(i)<4: continue
        for run in np.split(i,np.where(np.diff(i)>1)[0]+1):
            if len(run)>=4: n=len(run); t=np.linspace(0,1,n); R=rr*np.ones(n); VV.append(inst(tubedr(V[run],R,m,10)))
if MD=='cut':
    mt=F_('blade',(.62,.65,.70),rough=.28,bump=.01,mottled=.02,coat=.3); mt.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.35
    ys=np.linspace(-3.6,7,30); prof=A_([[0,0],[.045,.5],[.10,1.6],[.11,4.2],[-.11,4.2],[-.10,1.6],[-.045,.5],[0,0]]); BLV=np.array([[p[0],y,p[1]] for y in ys for p in prof]); BL=obj(BLV,np.vstack([grid(30,8),[[i,i+1,6-i,7-i] for i in range(3)]]),mt)
RB=[(inst(rbcd(.115)),r.uniform(-.85,.85),r.uniform(0,1),r.uniform(0,6,3),r.uniform(0,6)) for _ in range(230 if MD=='cut' else 0)]
ST=[]
if MD=='close':
    th=F_('silk',(.05,.07,.16),rough=.4,bump=.3,nscale=30,coat=.3); kn=ball(th,3,(.17,.12,.10)); ST=[[y,inst(kn,(.72,y,2.83)),[]] for y in (-1.0,.6,2.3,4.1)]
SO=[]
if MD=='wide':
    sm_=[ball(F_('soil%d'%i,c_,rough=.8,coat=0,bump=.6),2,(1,.8,.7),b=.22,fr=3,seed=i) for i,c_ in enumerate(((.22,.11,.05),(.36,.17,.07),(.13,.08,.05)))]
    for i in range(170): x=r.uniform(-1,1); y=r.uniform(-1.42,1.6); SO.append((inst(sm_[i%3]),x,y,r.uniform(.05,.15),r.uniform(0,6,3),r.uniform()))
    WA=[(inst(ball(see('water',(.62,.80,.92),.42,rough=.05,coat=1.),3)),r.uniform(-1.6,1.6),r.uniform(-1.4,1.0),r.uniform(),r.uniform(.07,.16)) for _ in range(110)]
def frame(f):
    if MD=='cut': dn=ss(f,4,22)-ss(f,24,42); P.update(w=.78*ss(f,8,30)+.14*ss(f,30,48),D=.05+5.15*ss(f,6,22),fill=.93*ss(f,36,92),scab=ss(f,112,156),fib=ss(f,96,125)); put(BL,(0,0,4.6-6.9*dn+4*ss(f,30,48)),hide=f>=48)
    elif MD=='close': P.update(w=.77*(1-ss(f,18,42))+.15-.05*ss(f,90,200),D=5.2,fill=.93+.07*ss(f,20,60),scab=1-ss(f,56,84),kind=.0+1.*ss(f,50,90)+1.*ss(f,100,160),ep=ss(f,50,80),pale=ss(f,110,190),raise_=.16*ss(f,60,90)*(1-ss(f,130,195)),pull=0.)
    elif MD=='wide': P.update(w=2.75-1.5*ss(f,165,238),D=3.4,soil=1-ss(f,14,48),kind=1.,fill=.97*ss(f,62,150)**.9,ep=.80*ss(f,120,238))
    else: k=ss(f,16,140); P.update(w=.14,D=4.2,fill=1.,kind=2.,ep=1.,pale=1.,kel=k,raise_=.10)
    for o in S:
        if o: bpy.data.objects.remove(o)
    S[:]=section((-5.6,5.6),zt,-4.2,col,topf=topc,nx=640,nz_=380,ny=90,back=6.5); vessels()
    for o,u,v,rt,ph in RB:
        g=P['fill']; d=5.0*(1-v**1.0*.97); H=float(half(A_([d]),A_([-1.3]))[0]); lv=5.2*(1-g); x=u*max(H-.10,0); still=1-ss(f,80,112); put(o,(x+.05*math.sin(f*.13+ph)*still,-1.36,2.6-d+.06*math.sin(f*.17+ph)*still),rt+f*.03*still*0+.4*np.sin(f*.05*still+rt),hide=d<lv+.12 or H<.14)
    for i,q in enumerate(ST):   # each thread is drawn across, tied, and later pulled out
        y,b,old=q; [bpy.data.objects.remove(o) for o in old]; old.clear(); u=ss(f,4+i*4,18+i*4); v=ss(f,96+i*4,112+i*4); t=ss(f,18,40); wd_=1.45-.55*t; a0,a1=np.pi*(1-u),np.pi*(1-v)
        if u>.02 and v<.98: a=np.linspace(a0,a1,24); old.append(tube(np.column_stack([wd_*np.cos(a),y+0*a,S0(0,y)-.07+(.20+.12*(1-t))*np.sin(a)**.6]),.05,th,8))
        put(b,(wd_*.80,y,S0(0,y)+.10),s=max(1e-3,ss(f,16+i*4,24+i*4)*(1-ss(f,94+i*4,102+i*4))),hide=f<16+i*4)
    if MD=='wide':
        for o,x,y,s,rt,u in SO: w=ss(f,8+26*u,30+26*u); X=x*2.5; put(o,(X*(1+1.6*w),y-2.2*w,float(zt(A_([X]),A_([y]))[0])+.05+1.5*w-2.6*w*w),rt+w*4,s=s,hide=w>=.97)
        for o,x,y,u,s in WA: t=(f-2-34*u)/20.; zz=float(zt(A_([x]),A_([y]))[0]); put(o,(x*(1+.5*max(0,t-.6)),y-.9*max(0,t-.6),max(zz+.1,8.5-7.5*t*t*1.3) if t<.85 else zz+.1-1.5*(t-.85)),s=(s,s,s*1.5),hide=t<=0 or t>=1.25)
