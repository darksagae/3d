# the neural tube, seen from behind, fourth week. The plate folds and zips up; with valproate the lower end stays open. 0-179
exec(open(HERE+'/lib.py').read()); q=R3(4); nu,nv=150,90; U=np.linspace(-1,1,nu); V_=np.linspace(-1,1,nv); Ug,Vg=np.meshgrid(U,V_,indexing='ij'); H=4.0; zz=Ug*H-.15
nm=vmat('npl',rough=.40,bump=.20,ns=5,coat=.45,mott=.12); PLT=cmesh('pl',np.zeros((nu*nv,3)),grid(nu,nv),np.zeros((nu*nv,3))+.5,nm); PB=cmesh('pb',np.zeros((nu*nv,3)),grid(nu,nv)[:,::-1],np.zeros((nu*nv,3))+.5,nm)
nzp=nz(np.column_stack([Ug.ravel()*3,Vg.ravel()*2]),1.4,3).reshape(nu,nv)
sk=F_('skn',(.86,.56,.48),bump=.18,nscale=3,coat=.4); X_,Z_=np.meshgrid(np.linspace(-5,5,90),np.linspace(-9,9,130),indexing='ij'); SKO=cmesh('sk',np.zeros((90*130,3)),grid(90,130),np.tile(A_([.84,.56,.48]),(90*130,1)),vmat('skv',rough=.42,bump=.18,ns=3,coat=.4,mott=.12))
so=ball(F_('som',(.80,.42,.38),bump=.2,nscale=4,coat=.4),4,(.36,.26,.24),b=.05); SO=[inst(so,(sg*1.12,.42,z)) for sg in (-1,1) for z in np.linspace(-3.0,2.6,11)]
va=molecule('valproate',(.60,.44,.86),.11); VA=[(inst(va),A_([sg*(1.5+.9*q.uniform()),-1.1-.5*q.uniform(),-3.6+4.6*q.uniform()]),sg,q.uniform(0,6,3)) for i in range(14) for sg in ((-1,1)[i%2],)]
view=std((.2,-13.2,.9),(0,0,-.05),fs=2.6)
def frame(f):
    # c: how far closed at each height: starts in the neck region, zips up and down; lower end fails
    z=zz[:,0]; t0=20+16*np.abs(z-1.0)*(z>1.0)+13*np.abs(z-1.0)*(z<=1.0); c=sm((f-t0)/46.); lim=sm((z+2.75)/.75); c=c*(.34+.66*lim); c=c[:,None]
    w=.92*(1-.16*np.abs(U)**6)[:,None]; r=w/np.pi*1.05; th=c*np.pi*.985*Vg; flat_x,flat_y=w*Vg*1.0,-.05*np.cos(Vg*np.pi/2)+.0*Vg; R_=w/np.maximum(c*np.pi*.985,1e-3); x=np.where(c>.02,R_*np.sin(th),flat_x); y=np.where(c>.02,-(1-np.cos(th))*R_,flat_y*0); dx=.0; y=y+.30+.10*c
    nx,ny=np.sin(th),np.cos(th); T=.13; wob=1+.05*nzp
    A=np.stack([x*wob,y,zz],-1); B=np.stack([(x+nx*T)*wob,y+ny*T,zz],-1); setv(PLT,A.reshape(-1,3)); setv(PB,B.reshape(-1,3))
    ci=np.tile(A_([.92,.66,.60]),(nu*nv,1)); ed=np.abs(Vg.ravel())**8; ci=paint(ci,ed*.8,(.96,.84,.66)); bad=((1-lim)[:,None]*np.ones((1,nv))).ravel()*ss(f,110,150); ci=paint(ci,bad*.75,(.72,.16,.16)); setc(PLT,ci); setc(PB,paint(np.tile(A_([.88,.62,.60]),(nu*nv,1)),bad*.6,(.72,.18,.16)))
    # skin closes over the tube where it is shut
    cz=np.interp(Z_.ravel(),z,c[:,0],left=c[0,0],right=c[-1,0]); cz=np.where(Z_.ravel()>z[-1],1*ss(f,90,140),np.where(Z_.ravel()<z[0],.0,cz)); clo=sm((cz-.80)/.2)*ss(f,96,160)*.0; g=np.abs(X_.ravel()); yk=.52-.10*np.exp(-((g-1.0)/.35)**2)*(1-.4*cz)+.05*g**2*.6; setv(SKO,np.column_stack([X_.ravel(),yk,Z_.ravel()]))
    for i,o in enumerate(SO): k=ss(f,10+4*(i%11),40+4*(i%11)); put(o,s=max(k,.01)*np.array([1,1,1]),hide=k<.02)
    for i,(o,p,sg,h) in enumerate(VA): a=ss(f,4+3*i,44+3*i); put(o,p+A_([sg*4.2*(1-a),0,0])+.12*A_([math.sin(f*.05+h[0]),0,math.cos(f*.045+h[1])]),h+A_([.02,.015,.01])*f)
