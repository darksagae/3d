# the living skin of the worm, close. Covered with molecules of our own blood; antibodies and cells touch it and leave (0-112). Praziquantel comes (120-150), calcium floods in, the skin clenches and tears (146-190), and now the cells attack (180-239)
exec(open(HERE+'/lib.py').read()); r=R3(6); xs=np.linspace(-5.2,5.2,330); ys=np.linspace(-.9,6,120); zs=np.linspace(0,1,190)
def base(x,y): return -.55-.028*x*x-.02*y*y
SPN=[(x,y) for x,y in zip(r.uniform(-4.6,4.6,150),r.uniform(-.8,5,150))]; TUB=A_([(x,y) for x,y in zip(r.uniform(-5,5,34),r.uniform(-.9,5.5,34))]); BLB=A_([(-1.9,-.6,.62),(.35,-.75,.80),(2.35,-.5,.66),(-.75,1.0,.55),(1.5,1.3,.62),(-3.2,.4,.55),(3.5,1.1,.5),(-2.2,2.2,.6),(.4,2.6,.6)])
def top(x,y,cl,tr):
    z=base(x,y); s=np.shape(x); q=np.stack([np.ravel(x),np.ravel(y)],-1); d=np.linalg.norm(q[:,None]-TUB[None],axis=2); z=np.ravel(z)+.24*np.exp(-(d/.42)**2).sum(1).clip(0,1.2)+.035*nz(q,3.2,4); z=z+cl*(.17*np.sin(q[:,0]*5.2)-.10); b=np.linalg.norm(q[:,None]-BLB[None,:,:2],axis=2)/BLB[None,:,2]; sw=np.sqrt(np.clip(1-b**2,0,1)); up=np.clip(cl*1.5-tr*1.8,0,1); z=z+(.36*up*sw).max(1)-(.62*tr*np.clip(1.15*sw,0,1)**.7).max(1); return z.reshape(s),(sw.max(1)>.12).astype(float)
X,Y=np.meshgrid(xs,ys,indexing='ij'); XF,ZF=np.meshgrid(xs,zs,indexing='ij'); qT=np.column_stack([X.ravel(),Y.ravel()]); wm=vmat('wsk',rough=.30,bump=.30,ns=14,coat=.5,mott=.08); CT=np.tile(A_([.80,.60,.45]),(len(qT),1))*(1+.09*nz(qT,2.4,3)+.06*nz(qT,9,5))[:,None]; TOPM=cmesh('wt',np.zeros((len(qT),3)),grid(330,120)[:,::-1],CT,wm)
def fcol(d,xf,z):
    q=np.column_stack([xf,z]); c=np.tile(A_([.78,.52,.44]),(len(d),1))*(1+.07*nz(q,2.2,5))[:,None]; c=paint(c,d<.62,(.90,.70,.52)); c=paint(c,(d<.62)*(nz(q,8,7)>.75),(.62,.36,.40)); c=paint(c,np.exp(-((d-.10)/.02)**2),(.60,.36,.24)); c=paint(c,np.exp(-((d-.19)/.02)**2)*.7,(.66,.42,.30)); c=paint(c,np.exp(-((d-.64)/.035)**2),(.52,.26,.22)); m1=(d>.72)*(d<1.35); c=paint(c,m1*(np.sin(d*52)>-.1),(.66,.26,.24)); m2=(d>1.45)*(d<2.7); k=np.hypot(((q[:,0]*2.6+.5*(np.floor(d*2.6)%2))%1)-.5,((d*2.6)%1)-.5); c=paint(c,m2*(k<.40),(.72,.30,.27)); c=paint(c,m2*(k<.12),(.50,.16,.16)); c=paint(c,(d>2.8)*(nz(q,3.4,9)>.4),(.62,.40,.46)); return c
FR_=cmesh('wf',np.zeros((330*190,3)),grid(330,190),np.ones((330*190,3))*.5,vmat('wfr',rough=.45,bump=.2,ns=10,coat=.25,mott=.07))
spm=data(*(lambda v,f:(v,f))(*[np.vstack([np.column_stack([.045*np.cos(np.linspace(0,2*np.pi,9)[:-1]),.045*np.sin(np.linspace(0,2*np.pi,9)[:-1]),np.zeros(8)]),[[0,0,.20]]]),A_([[i,(i+1)%8,8] for i in range(8)])]),F_('spn',(.92,.80,.60),rough=.25,coat=.6)); SP_=[(inst(spm),x,y) for x,y in SPN]
# our own molecules: the same three on the red cell and on the worm
HC=[(.92,.72,.26),(.40,.66,.88),(.62,.86,.46)]; HM=[ball(F_(f'hs{k}',c,coat=.45),2,(1,1,1.2),b=.10) for k,c in enumerate(HC)]; HS=[]
for k in range(420): x,y=r.uniform(-4.8,4.8),(r.uniform(-.85,.4) if k%3 else r.uniform(.4,5)); HS.append((inst(HM[k%3]),x,y,r.uniform(.045,.075),r.uniform(),r.normal(0,1,3)))
RB=[]
for k,(x,z,y) in enumerate(((-3.0,3.0,.4),(-.6,3.9,1.6),(2.2,2.7,.2),(3.6,4.6,2.0),(-4.2,4.7,2.4),(.9,5.3,1.2),(-2.2,1.9,2.6),(4.4,1.5,2.8))):
    e=empty(); m=inst(rbcd(.78),par=e); vv=_Xr*.78
    for i in r.choice(len(vv),46,replace=False): inst(HM[int(r.integers(3))],vv[i]*1.03,s=.040,par=e)
    RB.append((e,A_([x,y,z]),r.uniform(0,6,3)))
yb=F_('igx',(.94,.90,.82),coat=.4); 
def ab(): e=empty(); [inst(tubed(q,.032,yb,6),par=e) for q in ([[0,0,.17],[0,0,0]],[[0,0,0],[.12,0,-.13]],[[0,0,0],[-.12,0,-.13]])]; return e
AB=[(ab(),r.uniform(-3,3.2),r.uniform(-.85,.5),r.uniform(),r.normal(0,1,3)) for _ in range(30)]
MC=macrophage(.95,3); NE=[neutrophil(.62,k+2,l=4) for k in range(3)]+[Cell(.62,9,mem=F_('eom',(.86,.60,.56),bump=.3),cyt=F_('eoc',(.92,.70,.62),rough=.5),nuc=((-.32,.18,.28,.24,.3),(.30,.14,.27,.23,-.3)),gran=((F_('eog',(.86,.26,.10),rough=.3,coat=.5),70,.05,.075),),l=4) for _ in range(2)]; TX=(-2.7,-1.3,1.45,-.1,2.9)
pz=ball(glow('pzq',(.70,.45,.98),1.1),2,(.075,.05,.06),b=.15); PZ=[(inst(pz),r.uniform(-3.4,3.4),r.uniform(-.8,.6),r.uniform(),r.normal(0,1,3)) for _ in range(60)]; ca=ball(glow('ca2',(.35,1.,.55),2.0),2,(.040,)*3); CA=[(inst(ca),r.uniform(-3.4,3.4),r.uniform(),r.normal(0,1,3)) for _ in range(170)]
view=std((2.0,-13.6,4.2),(0,0,.15),fs=4.,lens=44)
def frame(f):
    cl=ss(f,150,172)*(1-.25*ss(f,200,230)); tr=ss(f,168,202); tw=.05*np.sin(xs*1.1+f*.09)*(1-ss(f,150,165)); z,sw=top(X,Y,cl,tr); z=z+tw[:,None]; setv(TOPM,np.column_stack([qT,z.ravel()])); red=sw*ss(f,172,192); setc(TOPM,paint(CT,red*.9,(.50,.07,.06))); TOPM.data.update()
    z0=z[:,0]; Zf=(-7.+(z0[:,None]+7.)*ZF); d=(z0[:,None]-Zf).ravel(); setv(FR_,np.column_stack([XF.ravel(),-.9+0*XF.ravel()-.02*np.sin(d*30)*(d>.7)*(d<1.35),Zf.ravel()])); setc(FR_,paint(fcol(d+.62*tr*np.repeat(sw.reshape(330,120)[:,0],190)*0,XF.ravel(),Zf.ravel()),ss(f,160,190)*.35*(d<.62),(.78,.20,.14))); FR_.data.update()
    def h(x,y): return float(z[np.abs(xs-x).argmin(),np.abs(ys-y).argmin()]),float(sw.reshape(330,120)[np.abs(xs-x).argmin(),np.abs(ys-y).argmin()])
    for o,x,y in SP_: a,b=h(x,y); put(o,(x,y,a-.02),(0,-.25,0),hide=tr>.35 and b>0)
    for o,x,y,s,q,v in HS:
        a,b=h(x,y); u=ss(f,-60+100*q,-40+100*q) if q>.55 else 1.; lo=tr*b; p=lerp(A_([x-1.4,y-.5,a+3.2]),A_([x,y,a+s*.8]),u)+A_([v[0]*.7,-.4,1.6+v[2]*.4])*ss(lo+0.,.15,.9); put(o,p,v,s*(1-ss(lo,.6,1.))+1e-4,hide=u<=0 or lo>.98)
    for e,p,rt in RB: x=((p[0]+f*.028+6.5)%13)-6.5; put(e,(x,p[1],p[2]+.12*math.sin(f*.04+p[0])),rt+f*.012)
    for e,x,y,q,v in AB:
        a,b=h(x,y); 
        if f<150: t=((f/70.)+q)%1; dz=1.9*abs(math.cos(math.pi*t))**1.3+.42; xx=x+1.3*(t-.5); put(e,(xx,y-.3,h(xx,y)[0]+dz*(1+2*ss(f,125,150))),(0,1.2*v[0]*abs(math.cos(math.pi*t)),0))
        else: k=int(abs(v[0]*7+q*20))%5; bx,by=BLB[k%3][0],BLB[k%3][1]; u=ss(f,176+22*q,200+22*q); tg=A_([bx+.42*v[0]*.7,-.98+.1*v[1]*.3,h(bx+.42*v[0]*.7,by)[0]+.20]); put(e,lerp(A_([x,y-.3,6.2]),tg,u),(0,2*(1-u)*v[0]+.3*v[2],0))
    u,w=ss(f,14,48),ss(f,66,104); px=-5.4*(1-u)+(-.7)*u+6.6*w; gz=h(np.clip(px,-5,5),-.6)[0]; MC.at((px,-.75,gz+.98+.55*(1-u)+.8*w),(0,.35*math.sin(f*.05),0)); hide(MC.e,f>106)
    for k,c in enumerate(NE):
        t0=180+6*k; u=ss(f,t0,t0+30); s=-1 if k%2==0 else 1; tx=TX[k]; gz=h(tx,-.6)[0]; c.at(lerp(A_([s*6.2,-.7,3.2+.4*k]),A_([tx,-.85,gz+.50]),u)+A_([0,0,.03*math.sin(f*.4+k)]),(0,k+.12*math.sin(f*.2+k),0)); hide(c.e,u<=0)
    for o,x,y,q,v in PZ: u=ss(f,120+18*q,142+18*q); a=h(x,y)[0]; g=1-ss(f,196,226); put(o,lerp(A_([x+2*v[0]*.4,y-1.,5.8]),A_([x,y-.35,a+.06]),u),v+f*.02,max(g,1e-3),hide=f<120+18*q or g<=.01)
    for o,x,q,v in CA: t0=146+34*q; b=(f-t0)/30.; a=h(x,-.8)[0]; g=float(np.clip(b,0,1)); put(o,(x+.18*v[0]*g,-1.0,a+.55-(1.4+1.5*abs(v[2]))*g),s=1-.6*max(0,g-.7)/.3,hide=not 0<b<1)
    view()
