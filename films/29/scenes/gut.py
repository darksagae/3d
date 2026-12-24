# the end of the small intestine cut open: villi, crypts, and the smooth dome of a Peyer patch; germs drift down. 0..160, camera sinks to the dome
exec(open(HERE+'/lib.py').read()); PX,PW=1.75,1.35; UL=os.environ.get('MODE','')=='ulcer'; P0=1.18; W0=.47; H0=2.75; Y0=-1.3; Zb=-.3
CX=[-4.15,-2.97,-1.79,-.61,4.05,5.2]
def zt(x,y):
    z=Zb+0*x; jy=np.round((y-Y0)/P0); yy=y-Y0-jy*P0
    for i,c in enumerate(CX):
        h=H0*(1+.10*np.sin(i*2.1+jy*1.7)); r=np.sqrt((x-c-.12*np.sin(jy*2.)+0*y)**2+yy**2); z=np.maximum(z,Zb+h*np.clip(1-(r/W0)**7,0,1)**.5)
    r=np.sqrt(((x-PX)/PW)**2+((y-Y0)/2.6)**2); d=Zb+1.15*np.clip(1-r**2.6,0,1)**.7; z=np.maximum(z,d)
    if UL: r=np.sqrt((x-PX+.05*np.sin(z*0+y*4))**2+((y-Y0)/1.3)**2); z=np.where(r<.92,np.minimum(z,-1.75-.35*np.cos(r*3)+2.75*np.clip((r-.55)/.37,0,1)**2.2),z); z=np.where(r<.27,-4.89,z)
    jy2=jy*(jy>2); 
    for c in (.57,1.75,2.93): r=np.sqrt((x-c)**2+yy**2); z=np.where(jy>=3,np.maximum(z,Zb+H0*np.clip(1-(r/W0)**7,0,1)**.5),z)
    return z+.02*np.sin(9*x+3*y)*np.sin(8*y)
def col(x,z,d):
    n=nz(np.column_stack([x,z]),4,3); n2=nz(np.column_stack([x,z]),13,4); c=np.tile(A_([.93,.72,.66]),(len(x),1))*(1+.05*n[:,None]); D=Zb-z
    ed=np.minimum(d,9.); hx=np.full(len(x),9.)
    for q in CX: k=(np.abs(x-q)<W0+.05)&(z>Zb-.05); hx=np.where(k,np.minimum(hx,W0*np.clip(1-((z-Zb)/H0)**2*.0,0,1)-np.abs(x-q)),hx)
    e=np.minimum(ed,hx); ep=(e<.125)&(z>Zb-.10); c=paint(c,ep,(.90,.54,.47)); c=paint(c,ep*(np.abs(e-.085)<.022)*(np.sin((x+z)*46)>-.1),(.36,.14,.34)); c=paint(c,ep*(e<.022),(.99,.82,.74))
    for q in CX:
        u=x-q; k=(z>Zb-.6)&(z<Zb+H0-.33)&(np.abs(u)<W0-.13); c=paint(c,k*(np.abs(u-.03*np.sin(z*5))<.055),(.98,.94,.78)); c=paint(c,k*(np.abs(np.abs(u)-.20-.03*np.sin(z*4+q))<.028),(.78,.10,.09)); 
    gut_=(D>0)*(D<1.05)*(np.abs(x-PX)>PW*1.02); u=((x-CX[0])/P0*2+.5)%1-.5; u=((x-CX[0]+P0/4)/(P0/2))%1-.5; g=np.abs(u)*P0/2; cr=gut_*(D>.05)*(D<.92); c=paint(c,cr*(g<.17),(.80,.44,.50)); c=paint(c,cr*(np.abs(g-.13)<.026)*(np.sin(D*44)>-.2),(.32,.12,.36)); c=paint(c,cr*(g<.035),(.97,.90,.84)); c=paint(c,cr*(D>.74)*(g<.12)*(n2>.2),(.92,.34,.26))
    if UL: w=np.where(z<-2.05,.27,.55+.37*np.clip((z+2.1)/2.75,0,1)**.45); hu=np.abs(x-PX)-w
    r=np.sqrt(((x-PX)/1.22)**2+((z+1.32)/1.38)**2)+.02*n; lym=(r<1)*(e>.13); c=paint(c,(np.abs(x-PX)<PW*1.1)*(z>-.9)*(e>.125)*(r>1),(.84,.66,.78)); c=paint(c,lym,(.42,.24,.58)); gc=(np.sqrt(((x-PX)/.72)**2+((z+1.40)/.82)**2)+.03*n<1); c=paint(c,gc,(.74,.58,.80))
    c=paint(c,(D>1.10+.03*n)*(D<1.24)*(r>1.03),(.72,.25,.22)); c=paint(c,(D>1.24)*(D<2.9)*(r>1.),A_([.95,.82,.72])); c=paint(c,(D>1.24)*(D<2.9)*(r>1.)*(np.sin(x*3+9*D+1.6*n)>.72)*.55,(.99,.92,.84)); c=paint(c,(D>2.9),(.70,.25,.21)); c=paint(c,(D>2.9)*(np.sin(D*24+1.3*n)>.3)*.5,(.82,.38,.32)); c=paint(c,np.abs(D-3.75)<.05,(.94,.74,.64))
    if UL: hu=np.minimum(hu,np.where(np.abs(x-PX)<.93,d,9)); c=paint(c,(hu<.34+.10*n)*(D>-1.1)*.62,(.62,.12,.10)); c=paint(c,(hu<.13+.03*n),(.74,.68,.42)); c=paint(c,(hu<.13+.03*n)*(n2>.7),(.40,.34,.20))
    return c
def top(x,y,z):
    c=np.tile(A_([.95,.60,.52]),(len(x),1))*(1+.05*nz(np.column_stack([x,y,z]),7,2)[:,None]); c=paint(c,(z<Zb+.25)*.55,(.70,.28,.26)); r=((x-PX)/PW)**2+((y-Y0)/2.6)**2; c=paint(c,(r<.9)*.75,(.82,.64,.76)); q=np.sqrt((x-PX)**2+((y-Y0)/1.3)**2); return paint(c,UL*(q<1.0),(.70,.52,.34)) if UL else c
section((-5.4,6.2),zt,-4.9,col,topf=top,nx=1150,nz_=520,ny=330,back=3.4)
for z,m,R in ((-2.25,F_('vs',(.72,.07,.06),coat=.4),.10),(-2.62,F_('vb',(.24,.22,.52),coat=.4),.12)):
    for a,b in ((-5.4,.35),(3.15,6.2)): X_=np.linspace(a,b,60); tube(np.column_stack([X_,-1.33+0*X_,z+.07*np.sin(X_*2)]),R,m,10)
er=lambda x,z,a,b,zc:((x-PX)/a)**2+((z-zc)/b)**2
Q1=pack(150,lambda x,z:er(x,z,.70,.80,-1.40)<.92,(.9,2.6),(-2.3,-.5),.098,1); Q2=pack(520,lambda x,z:er(x,z,1.20,1.36,-1.32)<1 and er(x,z,.72,.82,-1.40)>1.05,(.4,3.1),(-2.8,.2),.075,2); Q3=pack(90,lambda x,z:er(x,z,1.22,1.38,-1.32)>1.05 and z>-.75 and abs(x-PX)<PW*(1-max(0,z+.3)/1.15)**.5*.92 and z<.55,(.4,3.1),(-.8,.6),.10,3); QV=[(q+u,z) for q in CX for u,z in pack(26,lambda x,z:abs(abs(x)-.13)<.05 or abs(x)>.25,(-.31,.31),(-.2,H0-.75),.11,int(q*9)+60)]
for Q,m,s in ((Q1,F_('gcb',(.66,.46,.76),coat=.3),.047),(Q2,F_('mnb',(.34,.17,.50),coat=.3),.037),(Q3,F_('dmb',(.46,.26,.60),coat=.3),.040),(QV,F_('dmb'),.032)):
    me=ball(m,2); [inst(me,(x,-1.30,z),s=s) for x,z in Q if not (UL and abs(x-PX)<(.42 if z<-2.05 else .70+.40*max(0,(z+2.1)/2.75)**.45))]
r=R3(7); G=[]
for i in range(26): G.append((germ(L=.15,R=.06,fl=5,seed=i),A_([r.uniform(-3.4,3.6),r.uniform(-2.0,-.6),r.uniform(3.2,8.6)]),r.uniform(0,6,3),r.uniform(.8,1.2)))
fo=[F_('fd1',(.80,.64,.34),rough=.7,coat=0),F_('fd2',(.56,.62,.30),rough=.7,coat=0)]; FD=[(inst(ball(fo[i%2],3,(1,.8,.7),b=.2,seed=i)),A_([r.uniform(-4,4.4),r.uniform(-.6,3),r.uniform(3.1,7.5)]),r.uniform(0,6,3),r.uniform(.09,.22)) for i in range(26)]
if UL:
    me=rbcd(.115); BL=[(inst(me),r.uniform(),r.choice([-1,1]),r.uniform(0,6,3),r.normal(0,1,2)) for _ in range(54)]; LK=[(germ(L=.15,R=.06,fl=4,seed=i),r.uniform(),r.normal(0,1,2),r.uniform(0,6,3)) if i%2 else (inst(ball(fo[i%4//2],3,(1,.8,.7),b=.2,seed=i),s=.13),r.uniform(),r.normal(0,1,2),r.uniform(0,6,3)) for i in range(18)]
view=std((1.4,-15.5,5.2),(.35,0,.35),lens=38,fs=30)
def frame(f):
    if UL:   # loop 0..119: blood wells up from the edge, gut contents fall through the hole
        a=2*np.pi*f/120; view((1.75,-14.2,2.0),(1.35,0,-.95)); s_=lambda q:min(1,7*q,5*(1-q))+1e-3
        for i,(e,p,rt,v) in enumerate(G): put(e,(p[0]+.12*math.sin(a+rt[0]),p[1],2.7+(p[2]-3.2)*.45+.10*math.sin(a+rt[1])),(rt[0]*.2,rt[1]*.35+.25*math.sin(a+i),rt[2]))
        for o,p,rt,s in FD: put(o,p+A_([.16*math.sin(a+rt[0]),0,0]),rt+.2*math.sin(a),s)
        for o,u,sd,rt,v in BL: q=(f/120+u)%1; put(o,(PX+sd*(.52-.10*q+.05*v[0])*(1-.0*q)+.45*q*v[1]*.6,-1.42-.12*abs(v[0]),-1.7+4.0*q),rt+q*6.283*np.round(1+abs(v)[0]),s_(q))
        for o,u,v,rt in LK: q=(f/120+u)%1; put(o,(PX+.10*v[0]*(1-q)+.55*v[0]*max(0,q-.72)*2.6,-1.40,-.9-5.6*q**1.2),(rt[0]*.2,rt[1]+2*np.pi*q,0),(.13 if o.type=='MESH' else 1.)*s_(q))
        return
    k=ss(f,30,160); view((1.4+.5*k,-15.5+5.2*k,5.2-2.0*k),(.35+.95*k,0,.35+.25*k))
    for i,(e,p,rt,v) in enumerate(G):
        z=p[2]-.022*v*f; x=p[0]+.12*math.sin(f*.05+rt[0]); fl=float(zt(np.array([x]),np.array([p[1]]))[0]) if p[1]>-1.3 else -9; z=max(z,fl+.25, 1.5+.25*math.sin(rt[1]) if p[1]<=-1.3 else fl+.25); put(e,(x,p[1],z+.05*math.sin(f*.07+rt[1])),(rt[0]*.2,rt[1]*.35+.25*math.sin(f*.05+i),rt[2]+f*.012))
    for o,p,rt,s in FD: put(o,p+A_([.16*math.sin(f*.03+rt[0]),0,-.004*f]),rt+f*.006,s)
