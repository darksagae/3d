# a gel with three lanes. The proteins run downward: normal (left), nephrotic (middle), myeloma (right). 0..160
exec(open(HERE+'/lib.py').read()); view=std((.4,-13.4,2.2),(0,0,-.40),fs=8.); NX,NZ=460,860; W=2.95; ZT,ZB=3.55,-3.95
x=np.linspace(-W,W,NX); z=np.linspace(ZB,ZT,NZ); XX,ZZ=np.meshgrid(x,z,indexing='ij'); LN=(-1.85,0.,1.85); ZW=2.95; n1=nz(np.stack([XX*3,ZZ*3],-1).reshape(-1,2),1.4,3).reshape(XX.shape); n2=nz(np.stack([XX*9,ZZ*9],-1).reshape(-1,2),2.,5).reshape(XX.shape)
S=obj(np.zeros((NX*NZ,3)),grid(NX,NZ),vmat('gel',rough=.16,bump=.03,ns=5,coat=.8,mott=.02)); S.data.color_attributes.new('c','FLOAT_COLOR','POINT')
# band: distance run, half height, strength, sharpness, half width
NORM=dict(alb=(5.75,.20,1.0),a1=(4.75,.07,.30),a2=(4.02,.11,.42),b=(3.12,.12,.46),g=(1.75,.52,.42))
LANES=[NORM,dict(NORM,alb=(5.75,.10,.40),a1=(4.75,.06,.20),a2=(4.02,.17,.98),b=(3.12,.13,.50),g=(1.75,.42,.18)),dict(NORM,alb=(5.75,.17,.80),a1=(4.75,.06,.28),a2=(4.02,.10,.36),b=(3.12,.11,.36),g=(1.62,.50,.10),m=(1.86,.10,1.0))]
wells=np.zeros_like(XX)
for c in LN: wells=np.maximum(wells,(1-ss(np.abs(XX-c),.60,.66))*(1-ss(np.abs(ZZ-ZW),.10,.15))) if False else np.maximum(wells,sm((.66-np.abs(XX-c))/.05)*sm((.15-np.abs(ZZ-ZW))/.05))
ed=np.minimum(sm((W-np.abs(XX))/.08),np.minimum(sm((ZT-ZZ)/.08),sm((ZZ-ZB)/.08)))
# tray, clear walls, wires with gas bubbles
tr=F_('tray',(.17,.21,.27),rough=.35,bump=.05,coat=.5,mottled=.05); inst(kit_box:=data(A_([[sx,sy,sz] for sx in (-1,1) for sy in (-1,1) for sz in (-1,1)]),A_([[0,1,3],[0,3,2],[4,6,7],[4,7,5],[0,4,5],[0,5,1],[2,3,7],[2,7,6],[0,2,6],[0,6,4],[1,5,7],[1,7,3]]),tr),(0,.62,-.2),s=(3.5,.25,4.75)); [inst(kit_box,(sx*3.38,.05,-.2),s=(.12,.50,4.75)) for sx in (-1,1)]
wi=F_('plw',(.86,.86,.84),rough=.15,coat=1.); [tube(A_([[-3.2,-.12,zz],[3.2,-.12,zz]]),.035,wi,8) for zz in (4.22,-4.55)]
bb=ball(see('bub',(.90,.96,1.),.45,rough=.05,coat=1.),3); r=R3(3); BU=[(inst(bb),r.uniform(-3.,3.),i%4!=0,r.uniform(),r.uniform(.025,.055)) for i in range(70)]
bf=ball(see('sm_',(.36,.46,.80),.5,rough=.3),2)
def frame(f):
    k=ss(f,10,128)*.5+.5*min(max((f-10)/118.,0),1); k=min(k,1); st=np.zeros_like(XX)
    for c,L_ in zip(LN,LANES):
        lane=sm((.70-np.abs(XX-c))/.10); bow=.05*((XX-c)/.6)**2*k
        for nme,(d,h,a) in L_.items():
            zc=ZW-d*k+bow; hh=.10*(1-k)+h*k; q=np.exp(-np.abs((ZZ-zc)/hh)**(2 if nme!='alb' and nme!='m' else 3)); am=a*(1-k)*.55+a*k; st=1-(1-st)*(1-np.clip(am*q*lane,0,.985))
        st=np.maximum(st,lane*.05*k*(ZZ<ZW)*(ZZ>ZW-6.1*k))
    st=np.clip(st*(1+.10*n1+.05*n2),0,1); h=.10*ed-.10*wells+.035*st*ed; setv(S,np.stack([XX,-.05-h,ZZ],-1).reshape(-1,3))
    c=np.broadcast_to(A_([.72,.80,.88]),(XX.size,3))*(1+.025*n1.ravel())[:,None]; c=paint(c,wells.ravel()*.35,(.40,.50,.62)); c=paint(c,(st**.85).ravel(),(.07,.10,.42)); setc(S,np.clip(c,0,1))
    for o,x_,up,u,s in BU: kk=(f/70.+u)%1; zz=4.22 if up else -4.55; put(o,(x_,-.16-.5*kk,zz+.05+.55*kk),s=s*min(1,6*kk,5*(1-kk))+1e-4)
