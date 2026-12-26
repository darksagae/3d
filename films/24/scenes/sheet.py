# lining of the cervix in section: one cell goes wrong near the floor, its daughters fill the whole thickness, the basement membrane still holds. 0..240
r=R3(11); view=std((1.4,-14.0,3.4),(0,0,.15),fs=2.2); NX,NZ=640,620; x0,x1,zf,zs_=-5.2,5.2,-2.0,2.9
FL=lambda x:zf+.34*np.sin(1.25*x+.4)+.10*np.sin(3.1*x)      # the floor (basement membrane)
SU=lambda x,y=0:zs_+.07*np.sin(1.8*x+.4*y)+.04*np.sin(4*x+.3*y)
H_=lambda x:SU(x)-FL(x); P0=[]; h=0; 
rows=[(.0,.17,.40),(.075,.17,.42),(.155,.18,.46),(.24,.18,.52),(.33,.18,.60),(.425,.17,.70),(.52,.16,.82),(.615,.15,.95),(.71,.13,1.08),(.80,.11,1.2),(.88,.09,1.3),(.95,.08,1.4)]
for j,(u,hh,w) in enumerate(rows):
    for x in np.arange(-5.8,5.9,w): X=x+(j%2)*w/2+r.normal(0,.05); P0.append((X,min(.985,u+.035+r.normal(0,.007)),w/2,j))
P0=A_(P0); n0=len(P0); S0=A_([.15,.0]); D_=np.hypot(P0[:,0]-S0[0],(P0[:,1]*4.9-.1)*1.0); seed=int(np.argmin(D_)); D_=np.hypot(P0[:,0]-P0[seed,0],(P0[:,1]-P0[seed,1])*4.9*.80); T0=30+D_*43+6*r.normal(0,1,n0)*(D_>.1); T0[seed]=22
rim=D_<4.15; T0[~rim]=1e9
# every changed cell gives one daughter, some two
dt=[]; 
for i in np.where(rim)[0]:
    for k in range(2 if P0[i,3]>2 else 1): a=r.uniform(0,2*np.pi); dt.append((i,T0[i]+10+16*k+r.uniform(0,8),math.cos(a),math.sin(a)))
nj=r.normal(0,1,(n0+len(dt),4)); m=vmat('ep',rough=.45,bump=.28,ns=6,coat=.22)
X=np.linspace(x0,x1,NX); U=np.linspace(0,1,NZ); Xg,Ug=np.meshgrid(X,U,indexing='ij'); Zb=-7.4; Z=(SU(Xg)+(Zb-SU(Xg))*Ug); xf,zz=Xg.ravel(),Z.ravel(); fl=FL(xf); hu=(zz-fl)/(SU(xf)-fl); ep=hu>=0
F_e=cmesh('ep',np.zeros((NX*NZ,3)),grid(NX,NZ),np.ones((NX*NZ,3)),m); n1=nz(np.column_stack([xf,zz]),4,3); n2=nz(np.column_stack([xf,zz]),13,8)
# tissue under the floor
d=fl-zz; st=np.tile(A_([.78,.46,.42]),(len(xf),1))*(1+.06*n1[:,None]); wv=np.sin(d*8+1.6*np.sin(xf*1.2+d*.6)+1.1*n1); st=paint(st,(wv>.45)*.55,(.92,.68,.60)); st=paint(st,(wv<-.7)*.45,(.56,.24,.24)); q=np.column_stack([r.uniform(-5.2,5.2,46),r.uniform(-6,-2.9,46)]); dd,_=cKDTree(q).query(np.column_stack([xf*.55,zz*1.])); 
fx=np.column_stack([r.uniform(-5.2,5.2,40),r.uniform(-5.9,-2.75,40)]); dx=np.min([np.hypot((xf-a)*.42,zz-b) for a,b in fx],0); st=paint(st,(1-sm((dx-.055)/.02))*(d>.25),(.34,.12,.32))
Yb=np.linspace(-1.3,4.5,50); Xt,Yt=np.meshgrid(X[::2],Yb,indexing='ij'); ct=np.tile(A_([.80,.44,.42]),(Xt.size,1)); TOP=cmesh('tp',np.stack([Xt,Yt,SU(Xt,Yt+1.3)],-1).reshape(-1,3),grid(len(X[::2]),50)[:,::-1],ct,m); tn=nz(np.stack([Xt,Yt],-1).reshape(-1,2),3,4)
bm=F_('bmz',(.95,.80,.62),rough=.35,coat=.4); tube(np.column_stack([X,-1.36+0*X,FL(X)]),.055,bm,10); vs=F_('vs',(.70,.07,.06),coat=.4)
for a in (-3.9,-1.9,.35,2.3,4.3): t=np.linspace(0,1,50); tube(np.column_stack([a+.34*np.cos(np.pi*t)*(1+.5*(np.abs(t-.5)*2)**2)+.05*np.sin(9*t),-1.30+0*t,-7.6+(FL(a)-.34+7.6)*np.sin(np.pi*t)**.35]),.085,vs,10)
I=np.where(ep)[0]; xe,he=xf[I],hu[I]
def frame(f):
    b0=np.array([ss(f,t,t+16) if t<1e8 else 0. for t in T0]); par=[i for i,*_ in dt]; g=np.array([ss(f,t,t+26) for _,t,_,_ in dt]); C=P0[:,:2].copy(); A=np.array([[c,s] for *_,c,s in dt]); w=P0[par,2]; off=np.column_stack([A[:,0]*w*.62,A[:,1]*.030])*g[:,None]; C2=C[par]+off+np.column_stack([A[:,0]*1e-3,A[:,1]*1e-4]); np.add.at(C,par,-off*.55); C=np.vstack([C,C2]); C[:,1]=np.clip(C[:,1],.022,.985); on=np.r_[np.ones(n0,bool),g>0]; b=np.r_[b0,b0[par]]*1.; ju=np.r_[P0[:,3],P0[par,3]]
    idx=np.where(on)[0]; C=C[idx]; b=b[idx]; J=nj[idx]; Hh=4.9; asp=1/(1+1.55*np.clip(C[:,1]*1.15-.18,0,1)*(1-b))        # upper normal cells are flat
    loc=1/(1+1.55*np.clip(he*1.15-.18,0,1)); Q=np.column_stack([xe,he*Hh]); G=np.column_stack([C[:,0],C[:,1]*Hh])
    _,nn=cKDTree(G*A_([.62,1])).query(Q*A_([.62,1]),k=7); dx=xe[:,None]-G[nn,0]+.06*n1[I][:,None]*.5; dz=Q[:,1][:,None]-G[nn,1]; dd=np.hypot(dx*asp[nn],dz); o=np.argsort(dd,1)[:,:2]; a=np.arange(len(xe)); d0,d1=dd[a,o[:,0]],dd[a,o[:,1]]; k=nn[a,o[:,0]]; bk=b[k]; ed=d1-d0; hu_=he
    c=np.tile(A_([.86,.62,.60]),(len(xe),1)); c=paint(c,sm((he-.35)/.5),(.93,.76,.72)); c=paint(c,(1-sm((he-.05)/.12))*.8,(.72,.42,.50)); c=c*(1+.05*n2[I][:,None]); c=paint(c,bk*.80,(.62,.36,.50)); bd=1-sm((ed-.015)/.045); c=paint(c,bd*.85,(.98,.86,.82)); c=paint(c,bd*bk*.6,(.80,.56,.62))
    rx=(.125+.03*J[k,0]*.4)*(1+.75*bk*(1+.25*J[k,1])); rx=np.maximum(rx,.06)*(1-.35*sm((he-.55)/.4)*(1-bk)); th=np.arctan2(dz[a,o[:,0]],dx[a,o[:,0]]); irr=1+bk*(.13*np.sin(3*th+J[k,2]*3)+.10*np.sin(5*th+J[k,3]*3)); dn=np.hypot(dx[a,o[:,0]]*(.55+.45*asp[k])*(1+.12*J[k,2]*bk),dz[a,o[:,0]])/(rx*irr); nu=1-sm((dn-.86)/.18); ncol=A_([.42,.16,.42])[None]*(1-bk[:,None])+A_([.17,.04,.20])[None]*bk[:,None]; ncol=ncol*(1+.22*n2[I][:,None]); c=paint(c,nu,ncol); c=paint(c,nu*bk*(np.hypot(dx[a,o[:,0]]-.05*J[k,0],dz[a,o[:,0]]-.05*J[k,1])<.045),(.60,.12,.28))
    cc=st.copy(); cc[I]=c; y=np.full(len(xf),-1.3); y[I]=-1.3-.10*np.sqrt(np.clip(ed/.22,0,1))-.07*nu*np.sqrt(np.clip(1-dn**2,0,1)); 
    setv(F_e,np.column_stack([xf,y,zz])); setc(F_e,np.clip(cc,0,1)); F_e.data.update()
    s=ss(f,150,205)*np.exp(-(Xt.ravel()/2.6)**4)*np.exp(-((Yt.ravel()+1.3)/3.0)**2); setc(TOP,np.clip(paint(ct*(1+.05*tn[:,None]),s*.6*(1+.3*tn),(.90,.66,.62)),0,1)); TOP.data.update()
