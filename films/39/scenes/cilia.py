# airway lining: mucus carries trapped germs on beating cilia. loop 0..39 ; SMOKE=1: cilia lost, mucus stands still and germs collect
SMK=bool(os.environ.get('SMOKE')); r=R3(4)
def col(x,z,d):
    c=np.tile(A_([.82,.52,.46]),(len(x),1))*(1+.07*nz(np.column_stack([x,z]),4,3)[:,None]); u=(x/.92+.2*np.sin(z*1.1)); k=np.abs((u%1)-.5); i=np.floor(u); gb=np.abs(np.sin(i*2.7))>.82; c=paint(c,(k>.465)*(d<3.1),(.50,.22,.22)); c=paint(c,gb*(k<.44)*(d<2.0)*(d>.10),(.70,.80,.72)); c=paint(c,gb*(k<.42)*(d<2.0)*(np.sin(x*30)*np.sin(z*28)>.35),(.88,.94,.86)); nd=d-(2.2+.5*np.sin(i*1.9)); c=paint(c,((k/.28)**2+(nd/.42)**2)<1,(.36,.14,.34)); c=paint(c,(d>3.1)*(d<3.25),(.94,.76,.66)); return paint(c,d>3.25,(.86,.62,.54)*A_([1,1,1])*1.)
section((-6.5,6.5),lambda x,y:-.35+.03*np.sin(x*6.8),-6.8,col,topcol=(.84,.55,.48)); cm=F_('cil',(.94,.72,.62),bump=.1,coat=.3); u=np.linspace(0,1,9); CI=[]
for x in np.arange(-5.4,5.5,.155):
    for y in np.arange(-1.15,2.6,.30): i=np.floor(x/.92); 
    for y in np.arange(-1.2,2.4,.30):
        if abs(np.sin(np.floor(x/.92)*2.7))>.82 or (SMK and r.uniform()<.82): continue
        CI.append((x+r.normal(0,.02),y))
g_=grid(9,7); CO_=obj(np.zeros((len(CI)*63,3)),np.vstack([g_+63*i for i in range(len(CI))]),cm); th=np.linspace(0,2*np.pi,7); CX=A_(CI); L=.78
mu=see('muc',(.80,.90,.80),.36,rough=.12,coat=.8); X=np.linspace(-6.5,6.5,220); Y=np.linspace(-1.3,3,50); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); MU=obj(np.zeros((11000,3)),grid(220,50)[:,::-1],mu); Z=np.linspace(0,1,12); Xf,Zf=np.meshgrid(X,Z,indexing='ij'); MF=obj(np.zeros((2640,3)),grid(220,12),mu); TH=.62 if not SMK else 1.75
G=[(cocci(R=.09) if i%3 else (lambda e:(inst(ball(F_('dust',(.24,.21,.19),bump=.8,coat=0),3,b=.2),s=r.uniform(.08,.17),par=e),e)[1])(empty()),r.uniform(-6.5,6.5),r.uniform(-1.1,.6),r.uniform(.15,.85),r.uniform(0,6,3)) for i in range(46 if SMK else 26)]; view=std((.6,-12,3.0),(0,0,-.9))
def frame(f):
    ph=2*np.pi*f/40.; a=ph-CX[:,0]*1.5+CX[:,1]*.4; bend=(.75*np.sin(a)+.25*np.sin(2*a))*(0 if SMK else 1)+(.9 if SMK else 0); s=u[None]*L; dx=np.sin(bend[:,None]*u[None]*1.1)*s*.8; dz=s*np.cos(bend[:,None]*u[None]*.8); rad=.030*(1-.45*u); P=np.stack([CX[:,0:1]+dx,np.repeat(CX[:,1:2],9,1),-.38+dz],-1); V=P[:,:,None]+np.stack([np.cos(th),np.sin(th),0*th],-1)[None,None]*rad[None,:,None,None]; setv(CO_,V.reshape(-1,3))
    zb=.42 if not SMK else -.12; top=lambda x,y:zb+TH+.07*np.sin(x*1.5-ph)+.05*np.sin(y*2+x*.7); setv(MU,np.stack([Xg,Yg,top(Xg,Yg)],-1).reshape(-1,3)); zt=top(Xf,-1.3); setv(MF,np.stack([Xf,np.full_like(Xf,-1.3),zb+(zt-zb)*Zf],-1).reshape(-1,3))
    for e,x,y,h,rt in G: X_=(x+6.5+(0 if SMK else f/40.*.65*2))%13-6.5; put(e,(X_,y,zb+.1+(TH-.2)*h+.05*math.sin(ph+x)),rt)
