# a signal runs along an axon cut lengthwise. Loop 0-160: resting, sodium channels open in turn, lock, potassium leaves, quiet again
exec(open(HERE+'/lib.py').read()); q=R3(5); TP=160; Rr=2.05
for tp,kz in ((Rr+.36,1),(-Rr+.36,-1)): Bil(x=(-3.9,3.95),y=(-.10,.75),top=tp,th=.72,h=.20,r=.10)
a_=np.linspace(0,np.pi,60); X_=np.linspace(-4.6,4.6,140); Xg,Ag=np.meshgrid(X_,a_,indexing='ij'); W0=np.column_stack([Xg.ravel(),.70+1.9*np.sin(Ag.ravel()),Rr*np.cos(Ag.ravel())]); wc=np.tile(A_([.62,.62,.80]),(len(W0),1)); wall=cmesh('wall',W0,grid(140,60),wc,vmat('wl',rough=.5,bump=.2,ns=3,coat=.15,mott=.15))
mt_=F_('mtb',(.70,.72,.82),bump=.15); [tube([[-5,y,z],[-1.5,y+.08,z+.06],[1.5,y,z-.05],[5,y+.05,z]],.10,mt_,10) for y,z in ((1.5,.75),(1.9,-.15),(1.3,-.85))]
s1,s2=F_('nc1',(.80,.44,.14),coat=.35),F_('nc2',(.90,.56,.22),coat=.35); k1,k2=F_('kc1',(.42,.28,.62),coat=.35),F_('kc2',(.54,.40,.72),coat=.35); pl=ball(F_('plug',(.62,.20,.10),coat=.4),3,(.17,)*3)
NAx=(-2.45,-.82,.82,2.45); KX=(-1.64,0.,1.64); NC=[];KC=[]
for sd in (1,-1):
    for x in NAx: g=Gate((x,-.30,sd*Rr),s1,s2,h=.60,w=.15,rot_=0 if sd>0 else np.pi,top=.42); NC.append((g,x,sd,inst(pl)))
    for x in KX: g=Gate((x,-.30,sd*Rr),k1,k2,h=.60,w=.15,rot_=0 if sd>0 else np.pi,top=.42); KC.append((g,x,sd))
na=ball(glow('nai',(.98,.84,.12),.25),2,(.085,)*3); kk=ball(glow('kio',(.62,.34,.92),.25),2,(.105,)*3); r=R3(8)
tw=lambda x:16+(x+3.2)*9.0   # frame at which the signal reaches x
def cyc_(f,h): w=2*np.pi*f/TP; return A_([math.sin(w*2+h[0]),0,math.cos(w*3+h[1])])*.07
NI=[]; KI=[]
for g,x,sd,_ in NC:
    for j in range(7): NI.append((inst(na),x,sd,tw(x)-2+j*1.7,A_([x+r.uniform(-.75,.75),-.45-.3*r.uniform(),sd*(Rr+.75+1.0*r.uniform())]),A_([x+r.uniform(-.6,.6),-.25-.2*r.uniform(),sd*(Rr-.85-.75*r.uniform())]),r.uniform(0,6,2),1 if x>0 else -1))
for g,x,sd in KC:
    for j in range(6): KI.append((inst(kk),x,sd,tw(x)+13+j*2.2,A_([x+r.uniform(-.8,.8),-.25-.2*r.uniform(),sd*(Rr-.8-.9*r.uniform())]),A_([x+r.uniform(-.7,.7),-.45-.3*r.uniform(),sd*(Rr+.8+.8*r.uniform())]),r.uniform(0,6,2),1 if x>0 else -1))
BN=[(inst(na),A_([r.uniform(-3.3,3.3),r.uniform(-.4,2.5),sd*r.uniform(Rr+.75,Rr+2.4)]),r.uniform(0,6,2)) for sd in (1,-1) for _ in range(26)]; BKs=[(inst(kk),A_([r.uniform(-3.3,3.3),r.uniform(-.2,1.2),r.uniform(-1.3,1.3)]),r.uniform(0,6,2)) for _ in range(26)]
view=std((.5,-13.4,1.0),(0,.3,0),fs=2.4); lp=cyc.area('sp',(0,-1.2,0),(0,1.5,0),1.2,0,(1,.62,.20))
def thru(f,t,p0,x,zi,zo,p1,sg):   # rest -> mouth -> through -> rest beyond -> off screen sideways -> back at the start
    a=ss(f,t-8,t); m=np.clip((f-t)/6.,0,1); e=ss(f,t+6,t+22); p=p0*(1-a)+A_([x,-.46,zi])*a; p=p*(1-m)+A_([x,-.46,zo])*m; p=p*(1-e)+p1*e
    o1=ss(f,104,128); o2=ss(f,134,158)
    return p+A_([sg*4.6,0,0])*o1 if f<131 else p0+A_([sg*4.6,0,0])*(1-o2)
def frame(f):
    f=f%TP; xw=-3.2+(f-16)/9.0; on=ss(f,8,20)*(1-ss(f,74,88)); setc(wall,paint(wc,on*.95*np.exp(-((W0[:,0]-xw+.25)/.62)**2),(1.,.62,.16))); wall.data.update(); lp.data.energy=80*on; lp.location=(xw-.2,-1.0,0)
    for g,x,sd,p in NC: t=tw(x); op=ss(f,t-5,t-1)*(1-ss(f,t+11,t+16)); g.open(op*1.2); k=ss(f,t+10,t+16)*(1-ss(f,t+44,t+56)); put(p,(x+.24*(1-k),-.46,sd*(Rr-.90+.26*k-.10*(1-k))))
    for g,x,sd in KC: t=tw(x); g.open(1.2*ss(f,t+7,t+12)*(1-ss(f,t+28,t+36)))
    for o,x,sd,t,p0,p1,h,sg in NI: put(o,thru(f,t,p0,x,sd*(Rr+.62),sd*(Rr-.72),p1,sg)+cyc_(f,h))
    for o,x,sd,t,p0,p1,h,sg in KI: put(o,thru(f,t,p0,x,sd*(Rr-.62),sd*(Rr+.72),p1,sg)+cyc_(f,h))
    for o,p,h in BN+BKs: put(o,p+cyc_(f,h)*1.6)
