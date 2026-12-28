# the bile duct of a baby: scar closes it from day to day and the liver above turns green. 0-115. The surgeon takes the cord away and joins a loop of gut to the liver; bile flows. 120-220
exec(open(HERE+'/lib2.py').read()); r=R3(7); view=std((.3,-13.8,1.2),(0,0,-.40),fs=2.8); wall((.42,.15,.13)); NU,NZ=160,300; u=np.linspace(-1.6,1.6,NU); ZL=2.05
# liver, cut: small ducts run down to one place
lv=vmat('lvs',rough=.5,bump=.25,ns=5,coat=.25); XL=np.linspace(-7,7,420); UL=np.linspace(0,1,240); Xg,Ug=np.meshgrid(XL,UL,indexing='ij'); zb=ZL+.35*np.sin(Xg*.5+.6)+.05*np.sin(Xg*3)+.10*Xg**2*.12; Zg=zb+(8.2-zb)*Ug; Yg=-1.15+.55*(1-Ug)**18; LV=obj(np.stack([Xg,Yg,Zg],-1).reshape(-1,3),grid(420,240)[:,::-1],lv); LV.data.color_attributes.new('c','FLOAT_COLOR','POINT'); n1=nz(np.c_[Xg.ravel(),Zg.ravel()],2,3); n2=nz(np.c_[Xg.ravel(),Zg.ravel()],7,5); X2=np.linspace(-1.15,4,40); obj(np.stack(np.meshgrid(XL,X2,indexing='ij')+[np.zeros((420,40))+ZL+.05],-1).reshape(-1,3)*1. if False else np.stack([np.repeat(XL,40).reshape(420,40),np.tile(X2,(420,1)),np.interp(np.repeat(XL,40),XL,zb[:,0]).reshape(420,40)+.02],-1).reshape(-1,3),grid(420,40)[:,::-1],F_('lvu',(.46,.18,.12),bump=.35,coat=.4))
dg=F_('dgr',(.38,.52,.14),coat=.7,bump=.1); HI=A_([0,-1.28,ZL+.30]); DU=[]
for i,x in enumerate(np.linspace(-3.3,3.3,8)): t=np.linspace(0,1,40)[:,None]; P=(1-t)**2*A_([x,-1.24,6.4+.3*math.sin(i*2)])+2*t*(1-t)*A_([x*.7,-1.26,ZL+1.5])+t**2*(HI+A_([.10*x*.3,0,.1])); DU.append((inst(tubedr(P,.045+.055*t[:,0],dg,9)),P)); 
def trough(m1,m2): a=obj(np.zeros((NU*NZ,3)),grid(NU,NZ),m1); b=obj(np.zeros((NU*NZ,3)),grid(NU,NZ)[:,::-1],m2); e=[tube(np.c_[np.zeros(NZ//4),np.zeros(NZ//4),np.linspace(0,1,NZ//4)],.1,m2,8) for _ in (0,1)]; return a,b,e
def st(T_,z,R,w,cx,fold=0,y0=-.95):
    a,b,e=T_; U,Z=np.meshgrid(u,z,indexing='ij'); q=R[None]-fold*np.abs(np.sin(Z*5.5+.4*np.sin(U*3)))*np.minimum(1,(1.6-np.abs(U))/.3); setv(a,np.stack([cx[None]+q*np.sin(U),y0+q*np.cos(U),Z],-1).reshape(-1,3)); setv(b,np.stack([cx[None]+(R+w)[None]*np.sin(U),y0+(R+w)[None]*np.cos(U),Z],-1).reshape(-1,3)); i=np.arange(0,NZ,4)[:NZ//4]
    for sg,o in zip((-1,1),e): rebuild(o,np.c_[cx[i]+sg*(R[i]+w[i]/2),0*i+y0-.02,z[i]],w[i]/2*1.12,8)
bd=vmat('bdi',rough=.3,bump=.2,ns=6,coat=.6); BD=trough(F_('bdin',(.56,.52,.20),bump=.25,coat=.6),F_('bdo',(.86,.70,.58),bump=.45,coat=.2)); GU=trough(F_('gin',(.90,.56,.48),bump=.3,coat=.45),F_('gou',(.78,.40,.36),bump=.3,coat=.4))
gd=ball(BILEm(),2); GD=[(inst(gd),r.uniform(-1,1),r.uniform(-.8,.2),r.uniform(),r.uniform(0,6)) for _ in range(90)]; FL=[(inst(gd),r.uniform(-1,1),r.uniform(-.8,.3),r.uniform()) for _ in range(120)]; IN=[(inst(gd),i%8,r.uniform()) for i in range(48)]; LY=[(lymphocyte(.24,71+i),A_(p),i) for i,p in enumerate(((-1.25,-1.3,.9),(1.3,-1.3,-.2),(-1.2,-1.3,-1.6),(1.2,-1.3,-2.7),(-1.35,-1.3,-3.3)))]
def frame(f):
    s=ss(f,6,108); out=ss(f,120,146); gu=ss(f,140,172); gn=ss(f,30,115)*(1-.75*ss(f,184,220)); c=np.tile(A_([.60,.24,.16]),(len(n1),1))*(1+.08*n1+.04*n2)[:,None]; c=paint(c,gn*(.75+.2*n1),(.26,.34,.12)); setc(LV,np.clip(c,0,1))
    z=np.linspace(-7.6,ZL+.32,NZ); cl=s*(.90+.10*np.sin(z*2.2+1)); R=.52*(1-cl)+.015; w=.13+.16*s*(1+.35*np.sin(z*3.1)); drop=-9.5*out**1.5; st(BD,z+drop,R*1.,w,.05*np.sin(z*.9)*s)
    z2=np.linspace(-9.5,ZL+.16,NZ); st(GU,z2-10.5*(1-gu),.80+.05*np.sin(z2*2.)-.12*sm((z2-ZL+.7)/.6),np.full(NZ,.20),.0*z2,fold=.13)
    for o,x,y,k0,ph in GD: zz=-7+(ZL+6.9)*((k0-f/150.*(1-s))%1); rr=float(np.interp(zz,z,R)); put(o,(x*rr*.8,-.95+y*rr*.4-.05,zz+drop),s=min(.07,rr*.35+1e-3)*(1-ss(s,.75,.95))+1e-3,hide=s>.94)
    for o,x,y,k0 in FL: k=(f-174-30*k0)/40.; kk=k%1; put(o,(x*.62*min(1,.2+kk*2),-.95+.3*y-.25,ZL+.25-9.8*(.45*kk+.55*kk*kk)),s=.075*min(1,8*kk)+1e-3,hide=k<0)
    fl=(1-s)*f/90.+max(0,f-172)/70.
    for o,i,k0 in IN: P=DU[i][1]; k=(k0+min(f,108)/110.*(1-.6*s)+max(0,f-172)/60.)%1; q=P[int(k*39)]; put(o,q+A_([0,-.09,0]),s=.055*min(1,8*k,8*(1-k))+1e-3)
    for i,(o,P) in enumerate(DU): g=1+.7*gn; o.scale=(1,1,1)
    for c_,p,i in LY: a=ss(f,16+8*i,40+8*i); b=ss(f,112,128); c_.at(p+A_([np.sign(p[0])*3.4*(1-a+b),0,0]),(0,f*.03+i,0)); hide(c_.e,f<14 or b>=1)
