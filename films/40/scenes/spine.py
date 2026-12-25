# the lower spine cut through the middle, seen from the patient's left: front is left, back is right.
# 0..40 rods arrive; 30..130 the front of two vertebrae is eaten; 100..200 the spine folds forward; 90..230 a cold abscess grows in front and slides down; 170..230 pus and bone press on the cord
exec(open(HERE+'/lib.py').read()); r=R3(5); K=1/23.; B=organ('bones'); C0=A_([0,-78,1035.]); 
def P2(p): p=A_(p,float).reshape(-1,3); return np.column_stack([(p[:,1]-C0[1])*K,-(p[:,0])*K,(p[:,2]-C0[2])*K])   # picture x = towards the back, y = depth to the patient's right
SP=28.5; V3,F3=B['l3']; VD,FD=B['disc']; N0=-5; N1=8; ZC=lambda i:998+SP*i; L0,L1=1,2   # diseased: lower (1) and upper (2)
zlo,zhi=ZC(L0)-6,ZC(L1)+7; yp=-79.; zz=np.linspace(700,1500,3201); 
def bend(P,k):   # the column follows a curve; the front side is squeezed together
    P=A_(P,float); th=.62*k*sm((zz-zlo)/(zhi-zlo)); cy=yp-np.r_[0,np.cumsum(np.sin((th[1:]+th[:-1])/2)*np.diff(zz))]; cz=zz[0]+np.r_[0,np.cumsum(np.cos((th[1:]+th[:-1])/2)*np.diff(zz))]; t=np.interp(P[:,2],zz,th); y0,z0=np.interp(P[:,2],zz,cy),np.interp(P[:,2],zz,cz); d=P[:,1]-yp; W=P.copy(); W[:,1]=y0+d*np.cos(t); W[:,2]=z0+d*np.sin(t); W[:,2]-=2.*k*0; return W
LES=A_([ -104.,(ZC(L0)+ZC(L1))/2])
bmat=F_('bone',(.86,.74,.55),rough=.5,bump=.3,nscale=6,mottled=.15); dmat=F_('dsc',(.66,.72,.70),rough=.45,coat=.3); cutm=vmat('cutb',rough=.5,bump=.35,ns=11,coat=.25); OBJ=[]; CUT=[]
yy,zg=np.linspace(-120,-30,230),np.linspace(972,1024,150); _,_,Hv=capface([(V3,F3)],0,.0,(-120,-30),(972,1024),(230,150)); Mv=Hv[0]; ydd,zdd=np.linspace(-118,-77,120),np.linspace(976,992,50); _,_,Hd=capface([(VD,FD)],0,.0,(-118,-77),(976,992),(120,50)); Md=Hd[0]
from scipy.ndimage import distance_transform_edt
dv=distance_transform_edt(np.pad(Mv,3))[3:-3,3:-3]*(yy[1]-yy[0]); vV,vF=clipmesh(V3,F3,0,0.,-1); dV,dF=clipmesh(VD,FD,0,0.,-1)
ym=(yy<-82); top_=np.array([zg[m].max() if m.any() else np.nan for m in Mv]); bot_=np.array([zg[m].min() if m.any() else np.nan for m in Mv]); ok_=ym&np.isfinite(top_); YB=np.linspace(yy[ok_].min()+.4,yy[ok_].max()-.2,70); TB_,BB_=np.interp(YB,yy[ok_],top_[ok_]),np.interp(YB,yy[ok_],bot_[ok_])
def disc(i):   # between body i-1 and body i
    U_=np.linspace(0,1,16); z0,z1=TB_+SP*(i-1)-.6,BB_+SP*i+.6; Yg=np.repeat(YB[:,None],16,1); Zg_=z0[:,None]*(1-U_)+z1[:,None]*U_; e=np.clip(1-np.abs((Yg-YB.mean())/(YB.max()-YB.min())*2)**8,0,1); q=np.column_stack([Yg.ravel(),Zg_.ravel()]); c=np.tile(A_([.74,.82,.82]),(len(q),1))*(1+.07*np.sin(Yg.ravel()*2.4))[:,None]; c=paint(c,np.exp(-((Yg.ravel()-YB.mean()-1)/8.5)**2)*.8,(.52,.74,.84)); P=np.column_stack([0*q[:,0]+.01,q]); o=cmesh('dk',P2(P),grid(70,16),np.clip(c,0,1),cutm); CUT.append((o,P,c,nz(q,.10,3),nz(q,.9,5+i,40),i,'d'))
def cut(Y,Z,M,dep,i,kind):
    Yg,Zg=np.meshgrid(Y,Z,indexing='ij'); q=np.column_stack([Yg.ravel(),Zg.ravel()+SP*i]); n1,n2=nz(q,.10,3),nz(q,.9,5+i,40); n3=nz(q,1.5,9+i,40)
    if kind=='v': c=np.tile(A_([.80,.42,.32]),(len(q),1))*(1+.06*n1)[:,None]; c=paint(c,(n2>.25)*.75,(.93,.76,.56)); c=paint(c,1-sm((dep.ravel()-1.3)/.7),(.95,.88,.70))
    else: c=np.tile(A_([.80,.85,.84]),(len(q),1))*(1+.05*np.sin(Yg.ravel()*2.2))[:,None]; mid=np.exp(-((Yg.ravel()+99)/9.)**2); c=paint(c,mid*.7,(.66,.80,.86))
    g_=grid(len(Y),len(Z)); g_=g_[M.ravel()[g_].all(1)]; P=np.column_stack([0*q[:,0]+.02,q[:,0],q[:,1]]); o=cmesh('ct',P2(P),g_,np.clip(c,0,1),cutm); CUT.append((o,P,c,n1,n2,i,kind))
for i in range(N0,N1+1):
    W=vV+A_([0,0,SP*i]); OBJ.append((obj(P2(W),vF,bmat),W)); cut(yy,zg,Mv,dv,i,'v'); disc(i)
def tubv(P,rad,n):
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; Nn=np.cross(T,[.13,.97,.21]); Nn/=np.linalg.norm(Nn,axis=1)[:,None]+1e-9; Bn=np.cross(T,Nn); t=np.arange(n+1)/n*2*np.pi; return (P[:,None]+rad[:,None,None]*(np.cos(t)[None,:,None]*Nn[:,None]+np.sin(t)[None,:,None]*Bn[:,None])).reshape(-1,3)
zl=np.linspace(820,1290,200); mkt=lambda m,n:obj(np.zeros((200*(n+1),3)),grid(200,n+1),m)
dura=mkt(see('dur',(.80,.86,.92),.30,rough=.15,coat=.8),18); cord=mkt(F_('cord',(.96,.86,.66),bump=.2,nscale=3,coat=.5),18); alls=mkt(F_('all',(.93,.86,.76),bump=.35,nscale=9),10); pll=mkt(F_('all',(.93,.86,.76),bump=.35,nscale=9),10); cve=glow('cved',(.86,.16,.12),.15); hot=obj(np.zeros((200*19,3)),grid(200,19),cve)
# skin of the back
sy_=np.linspace(0,1,14); SKg=grid(200,14); sv=vmat('skv',rough=.5,bump=.25,ns=8,coat=.1); U,Zz=np.meshgrid(sy_,zl,indexing='xy'); SKP=np.column_stack([0*U.ravel(),-24+13*U.ravel(),Zz.ravel()]); ns=nz(SKP[:,1:],.5,4,24); sc=np.tile(A_([.94,.78,.46]),(len(SKP),1))*(1+.07*ns)[:,None]; sc=paint(sc,sm((U.ravel()-.55)/.06),(.86,.62,.52)); sc=paint(sc,sm((U.ravel()-.84)/.05),(.42,.24,.16)); SK=cmesh('skin',P2(SKP),SKg,np.clip(sc,0,1),sv)
UY=np.linspace(-79,-23,120); ZY=np.linspace(820,1290,500); Yg,Zg=np.meshgrid(UY,ZY,indexing='ij'); q=np.column_stack([Yg.ravel(),Zg.ravel()]); mn=nz(q*[1.,.18],.55,6,30); mc_=np.tile(A_([.50,.13,.11]),(len(q),1))*(1+.11*mn)[:,None]; mc_=paint(mc_,(np.sin(q[:,0]*1.9+q[:,1]*.35+mn)>.86)*.6,(.80,.56,.48)); mc_=paint(mc_,sm((-62-q[:,0])/4.),(.40,.22,.16)); MP=np.column_stack([0*q[:,0]-6.5,q]); MU=cmesh('mus',P2(MP),grid(120,500),np.clip(mc_,0,1),vmat('musv',rough=.5,bump=.35,ns=6,coat=.2)); OBJ.append((MU,MP))
# abscess: a sac of pus under the front ligament that slides down; pus behind, towards the cord
v,f_=ico(5); pm=F_('pus',(.90,.82,.46),bump=.35,nscale=3,rough=.3,coat=.6,mottled=.15); AB=obj(np.zeros_like(v),f_,pm); PB=obj(np.zeros_like(v),f_,pm); shn=(1+.05*nz(v,3,4))[:,None]; rm=tbrod(.12,.026,.02); RO=[]
for i in range(70): w=r.uniform(-1,1); RO.append((inst(rm),A_([1.,r.uniform(-117,-92),(LES[1] if i%3 else ZC(L0)+3)+r.normal(0,7.5)]),r.uniform(14,110),r.uniform(0,6.28),i<9))
ar=F_('art',(.76,.08,.06),bump=.2,coat=.4); AP=curve([[2,-160,1015],[2,-140,1018],[2,-124,LES[1]-7],[2,-112,LES[1]-5]],60); inst(tubedr(P2(AP),np.linspace(.12,.05,60),ar,10)); AO=np.column_stack([0*zl+6,-136+0*zl,zl]); aor=mkt(ar,18)
view=std((.0,-15.4,1.0),(0,0,.0),fs=30.)
def frame(f):
    k=ss(f,100,205); er=ss(f,30,132); pus=ss(f,92,226); cp=ss(f,165,228); a_s=ss(f,40,150)
    def dist(P): # eat the front of the two bodies and the disc between them
        W=A_(P,float).copy(); d=np.clip((W[:,1]+86)/-32.,0,1); s=np.sign(W[:,2]-LES[1]); near=np.exp(-((np.abs(W[:,2]-LES[1])-0)/17.)**4); W[:,2]+=0*s; W[:,1]+=near*np.clip((-104-W[:,1])/14.,0,1)*6.5*er; return bend(W,k)
    for o,W in OBJ: setv(o,P2(dist(W)))
    for o,P,c,n1,n2,i,kd in CUT:
        setv(o,P2(dist(P)+A_([.02,0,0])))
        if i in(L0,L1):
            d=np.hypot((P[:,1]+107)/20.,(P[:,2]-LES[1])/15.5)+.10*n1+.05*n2; e=1-sm((d-1.05*er)/.12); rim=np.exp(-((d-1.05*er-.10)/.09)**2)*(er>.05); c1=paint(c,rim*.75,(.62,.08,.10)); c1=paint(c1,e*(er>.02),A_([.90,.80,.48])[None]*(1+.10*n2)[:,None]); setc(o,np.clip(c1,0,1))
        o.data.update()
    cz=LES[1]; pr=np.exp(-((zl-cz)/13.)**2)*cp
    ln=lambda y,x=0.:bend(np.column_stack([0*zl+x,y+0*zl,zl]),k)
    yc=-69.+5.2*pr; Q=bend(np.column_stack([0*zl+1.,yc,zl]),k); setv(cord,tubv(P2(Q),K*(4.4-1.9*pr),18)); setv(hot,tubv(P2(Q)-[0,.004,0],K*(4.4-1.9*pr)*1.02*np.where(np.exp(-((zl-cz)/12.)**2)*cp>.25,1,.55),18)); hot.hide_render=cp<.3
    setv(dura,tubv(P2(bend(np.column_stack([0*zl+.5,-69.3+2.6*pr,zl]),k)),K*(7.2-2.3*pr),18)); bul=np.exp(-((zl-cz+6)/20.)**2)*a_s
    dn=pus*62; prof=lambda z:np.interp(z,[cz-24-dn,cz-14-dn*.75,cz-4-dn*.3,cz+6,cz+17,cz+25],[0,.75,.85,1.,.6,0.]); ab=prof(zl)*(3+12.5*pus)*(a_s>.02)
    setv(alls,tubv(P2(ln(-119.5-ab,1.)),0*zl+K*1.25,10)); setv(pll,tubv(P2(ln(-80.5+3.4*pr,1.)),0*zl+K*.8,10)); setv(aor,tubv(P2(bend(AO-A_([0,1,0])*(ab*.75)[:,None],k*.75)),0*zl+K*6.5,18))
    z0,z1=cz-25-dn,cz+25; t=v[:,2]; Zp=(z0+z1)/2+t*(z1-z0)/2; wd=np.interp(Zp,zl,ab); rr=np.hypot(v[:,0],v[:,1])+1e-6; Yp=-118.-wd*.5+v[:,1]/rr*wd*.52*np.minimum(rr*1.9,1); Xp=v[:,0]/rr*(5+9*pus)*np.minimum(rr*1.9,1)*(wd/(15.5*max(pus,.2))); setv(AB,P2(bend(np.column_stack([Xp*.9-2.,Yp,Zp])*1.,k))); AB.hide_render=a_s<.05
    q=v*shn*A_([5.,1.2+4.4*cp,4+9*cp])+A_([0,-81.+1.2*cp,cz]); setv(PB,P2(bend(q,k))); PB.hide_render=cp<.03
    for o,p,t0,a,first in RO:
        g=ss(f,t0,t0+16) if not first else 1.; q=p.copy()
        if first: u=ss(f,2+a*2,34+a*2); q=on(AP,u)+A_([1.6,0,0])+A_([0,(a-3),(a*1.7%6-3)])*u*1.6
        W=P2(dist(q[None]))[0]; put(o,W+A_([0,-.05,0]),(0,a,0),s=max(g,1e-3),hide=g<=0)
    setv(SK,P2(bend(SKP,k)))
