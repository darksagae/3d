# the lining of the small bowel: tall villi with crypts between them, cut open in front. Loop 0..119, food goes in.
# MODE=flat: 0-150 the villi shrink and flatten, the crypts grow deep; food passes by. 0..180
exec(open(HERE+'/lib.py').read()); FLAT=os.environ.get('MODE')=='flat'; r=R3(4); view=std((.3,-14.2,3.6),(0,0,-.35),fs=3.)
from scipy.ndimage import distance_transform_edt as EDT
P_=2.55; RV=.88; HV=4.35; BZ=-2.15; NX,NZ,NY=1100,560,150; X=np.linspace(-4.9,4.9,NX); CR=[(i*P_) for i in range(-3,4)]
LAT=[]    # villus centres; first row lies on the cut
for j in range(0,5):
    for i in range(-3,4): LAT.append((i*P_+(j%2)*P_/2+(r.normal(0,.10) if j else 0),j*2.05,r.uniform(.88,1.08) if j else (1.,.95,1.05)[i%3]))
LAT=A_(LAT)
def height(x,y,h,c):   # h: villus height factor, c: crypt depth factor
    z=0*x
    for (cx,cy,k) in LAT:
        d=np.sqrt((x-cx-.10*np.sin(cy*3+cx))**2+(y-cy)**2)/RV; m=d<1; z=np.where(m,np.maximum(z,HV*h*k*np.sqrt(np.clip(1-d**5,0,1))),z)
    for i in range(-4,4):
        cx=(i+.5)*P_; d=np.sqrt((x-cx-.05*np.sin(z*0+y))**2+(y*1.1)**2)/.21; z=np.where(d<1,-(1.0*c)*np.sqrt(np.clip(1-d**6,0,1)),z)
    return z+BZ
m=vmat('vil',rough=.42,bump=.10,ns=9,coat=.35,mott=.06); U=np.linspace(0,1,NZ); Xg,Ug=np.meshgrid(X,U,indexing='ij'); Y=np.linspace(0,8.6,NY)**1.0; Xy,Yy=np.meshgrid(X[::2],Y,indexing='ij'); NX2=len(X[::2])
FR_=obj(np.zeros((NX*NZ,3)),grid(NX,NZ),m); FR_.data.color_attributes.new('c','FLOAT_COLOR','POINT'); UP=obj(np.zeros((NX2*NY,3)),grid(NX2,NY)[:,::-1],m); UP.data.color_attributes.new('c','FLOAT_COLOR','POINT'); ZB=-8.6
GX=np.linspace(-4.9,4.9,1100); GZ=np.linspace(ZB,2.7,1000); GXg,GZg=np.meshgrid(GX,GZ,indexing='ij'); dx,dz=GX[1]-GX[0],GZ[1]-GZ[0]
n1=nz(np.stack([Xy,Yy],-1).reshape(-1,2),1.5,3)
LT=cKDTree(np.column_stack([R3(5).uniform(-4.9,4.9,1500),R3(6).uniform(-5.2,-.8,1500)])); LU=R3(7).uniform(.15,1.1,1500)
def paintall(h,c,sick):
    T=height(X,0*X,h,c); Z=T[:,None]+(ZB-T[:,None])*Ug**1.0; setv(FR_,np.stack([Xg,0*Xg,Z],-1).reshape(-1,3))
    ins=GZg<np.interp(GX,X,T)[:,None]; d,ix=EDT(ins,sampling=(dx,dz),return_indices=True); al=np.r_[0,np.cumsum(np.hypot(np.diff(T),np.diff(X)))]   # length along the surface
    i=np.clip(((Xg-GX[0])/dx).round().astype(int),0,1099); j=np.clip(((Z-GZ[0])/dz).round().astype(int),0,999); dp=d[i,j]; sx=ix[0][i,j]; sz=GZ[ix[1][i,j]]
    dT=np.gradient(T,X); steep=np.interp(GX[sx],X,np.abs(dT))>1.2; s=np.where(steep,sz,GX[sx]*1.); cid=np.floor(s/.115); ph=(s/.115)%1; side=GX[sx]
    ep=.30-.05*sick; inl=dp<ep; gob=(R3(8).uniform(0,1,4000)[(cid.astype(int)*7+(side*3).astype(int)*131)%4000]<.12); base=A_([.78,.36,.32]); c_=np.tile(base,(Xg.size,1))*(1+.06*nz(np.stack([Xg*3,Z*3],-1).reshape(-1,2),1.5,5)+.05*nz(np.stack([Xg*9,Z*9],-1).reshape(-1,2),1.6,6))[:,None]
    deep=Z<BZ-1.35*c-.25; c_=paint(c_,sm((BZ-1.35*c-.15-Z)/.12).ravel(),(.62,.20,.18)); c_=paint(c_,(np.abs(Z-(BZ-1.35*c-.28))<.05).ravel()*.8,(.50,.12,.13))
    inf=sick*(R3(3).uniform(0,1,Xg.shape)>2) ; cr=(sz<BZ-.02)
    epc=np.where(cr[...,None],A_([.70,.38,.52]),A_([.93,.66,.58])); c_=np.where(inl.ravel()[:,None],epc.reshape(-1,3),c_)
    nu=np.exp(-(((ph-.5)/.30)**2+((dp-ep*.66)/.052)**2)**2)*inl; c_=paint(c_,nu.ravel()*.95,(.40,.14,.44)); c_=paint(c_,((np.abs(ph-.5)>.43)&inl).ravel()*.45,(.62,.28,.28)); c_=paint(c_,(gob&(dp>.03)&(dp<ep*.5)&(np.abs(ph-.5)<.38)).ravel()*.8,(.96,.92,.84)); c_=paint(c_,(np.abs(dp-ep)<.012).ravel()*.8,(.58,.22,.24)); c_=paint(c_,((dp<.035)&~cr).ravel()*(1-sick),(.99,.84,.72))
    if sick>0: dd,ii=LT.query(np.stack([Xg,Z],-1).reshape(-1,2)); c_=paint(c_,(dd<.052)*(LU[ii]<sick)*(~inl.ravel())*(Z.ravel()>BZ-1.2*c)*.9,(.34,.16,.44))
    setc(FR_,np.clip(c_,0,1)); T2=height(Xy,Yy,h,c); setv(UP,np.stack([Xy,Yy,T2],-1).reshape(-1,3)); q=np.tile(A_([.88,.52,.46]),(Xy.size,1))*(1+.06*n1)[:,None]; q=paint(q,(np.clip((T2-BZ)/HV,0,1)**2).ravel()*.35*(1-sick),(.98,.74,.66)); q=paint(q,sick*.45,(.74,.28,.26)); setc(UP,np.clip(q,0,1))
# vessels in the three cut villi
art,ven,lac=F_('va_',(.84,.14,.12),bump=.2,coat=.5),F_('vv_',(.40,.20,.44),bump=.2,coat=.5),F_('lc_',(.90,.88,.66),bump=.2,coat=.5); VS=[]; ST=[]
for i in (-1,0,1):
    k=LAT[i+3][2]; e=empty((i*P_-.0+.10*math.sin(i*P_),-.035,BZ)); H=HV*k; z=np.linspace(0,H-.52,60); w=lambda a,b=0:.035*np.sin(z*3+a)
    inst(tubedr(np.column_stack([.0*z+w(1),0*z,z]),.105*np.sqrt(np.clip(1-((z-z[0])/(z[-1]-z[0]))**14,0,1))+.004,lac,12),par=e); tube(np.column_stack([-.24+w(2),0*z,z]),.042,art,9,e); tube(np.column_stack([.25+w(4),0*z,z]),.052,ven,9,e)
    t=np.linspace(0,np.pi,24); tube(np.column_stack([-.24*np.cos(t)*1.0+.0,0*t,H-.52+.16*np.sin(t)]),.036,art,8,e)
    for s in (-1,1):   # net close to the lining
        zz=np.linspace(.15,H-.62,60); xx=s*(.44+.03*np.sin(zz*9)); tube(np.column_stack([xx,0*zz-.01,zz]),.024,art if s<0 else ven,7,e)
        for q in np.linspace(.3,H-.75,9): x0=s*.25; tube(A_([[x0,0,q],[s*.35,-.02,q+.08+.03*math.sin(q*9)],[s*.44,-.01,q+.10]]),.020,art if s<0 else ven,7,e)
    VS.append(e)
    zz=np.linspace(-1,.02,12)
    for x_,D_,r_,m_ in ((w(1)[0],1.68,.105,lac),(-.24+w(2)[0],1.18,.042,art),(.25+w(4)[0],1.42,.052,ven)): e2=empty(tuple(e.location)); tube(np.column_stack([0*zz+x_,0*zz,zz]),r_,m_,9,e2); ST.append((e2,D_))
sub=tube(np.column_stack([X[::20],0*X[::20]-.03,BZ-1.18+.06*np.sin(X[::20]*2)]),.075,art); sub2=tube(np.column_stack([X[::20],0*X[::20]-.03,BZ-1.42+.05*np.sin(X[::20]*2+1)]),.09,ven); sub3=tube(np.column_stack([X[::20],0*X[::20]-.02,BZ-1.68+.05*np.sin(X[::20]*1.6+2)]),.08,lac)
# food
hx=hexring(.045); fo=[]
for i in range(150):
    kd=i%3; o=inst(hx if kd==0 else ball(AAm(i),2) if kd==1 else ball(FATm(),2),s=1 if kd==0 else .058 if kd==1 else .066); gx=(int(r.integers(-2,2))+.5)*P_; s_=r.choice((-1,1)); fo.append((o,gx,s_,r.uniform(.12,.95),r.uniform(),r.uniform(0,6),(1.,.058,.066)[kd],kd))
big=[(inst(ball(F_('chm',(.70,.50,.28),rough=.5,bump=.4),3,b=.14,seed=i)),r.uniform(-4,4),r.uniform(-.6,2),r.uniform(2.9,4.3),r.uniform(.10,.22),r.uniform(0,6)) for i in range(18)]
last=[None]
def frame(f):
    s=ss(f,8,150) if FLAT else 0.; h=1-.86*s; c=1+.95*s
    if last[0]!=round(s,4): paintall(h,c,s); last[0]=round(s,4)
    for e in VS: e.scale=(1,1,max(h-.05*s,.05))
    for e,D_ in ST: e.scale=(1,1,D_+1.35*(c-1))
    for o,k in ((sub,-1.18),(sub2,-1.42),(sub3,-1.68)): o.location=(0,0,-1.35*(c-1))
    if FLAT:
        for e in VS: e.location[2]=BZ
    T=height(X,0*X,h,c)
    for o,gx,sd,lv,u,ph,sc,kd in fo:
        k=(f/120.+u)%1; zt=BZ+HV*lv*.96; miss=sm((s-.15-.5*(u*7%1))/.2) if FLAT else 0; a=ss(k,0,.55); b=ss(k,.55,.72); g=ss(k,.72,1.)
        x0=gx+.16*math.sin(ph+5*k); z0=4.6*(1-a)+zt*a; cx=gx+sd*P_/2; xe=gx+sd*.36; xi=cx-sd*(.44 if kd<2 else .06); x=x0*(1-b)+xe*b if g<=0 else xe*(1-g)+xi*g; z=z0+.12*b+(.35*g if kd<2 else -.75*g)
        if miss>0: zf=3.9-(3.9-float(np.interp(gx,X,np.maximum(T,BZ)))-.35-lv*3.2)*a; x=x*(1-miss)+miss*(gx+3.2*(k-.5)*2+.2*math.sin(ph+5*k)); z=z*(1-miss)+miss*(zf+.15*math.sin(ph+7*k))
        put(o,(x,-.10 if g>0 or b>0 else -.12-.2*math.sin(ph)**2,z),(0,ph+4*k*0+6.283*k,0),s=sc*min(1,14*k,8*(1-k))+1e-3)
    for o,x,y,z,s_,ph in big: put(o,((x+f/120.*0+4.5)%9-4.5+.15*math.sin(2*np.pi*f/120+ph),y,z+.12*math.cos(2*np.pi*f/120+ph)),(ph,.4*math.sin(2*np.pi*f/120+ph),0),s=s_)
