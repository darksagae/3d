# one kidney, seen from the front, cut open. 0..69: the front half comes away; 70..189 loop: urine drips from the pyramids into the cups and down the ureter
exec(open(HERE+'/lib.py').read()); r=R3(3); H=2.75; C=A_([-.62,0,.62]); th=np.linspace(0,2*np.pi,721)[:-1]
OUT=bean(np.column_stack([np.cos(th),0*th,np.sin(th)]),1,H)[:,[0,2]]
def inside(q,poly):
    x,z=q[:,0],q[:,1]; k=np.zeros(len(q),bool); a=poly; b=np.roll(poly,-1,0)
    for (x0,z0),(x1,z1) in zip(a,b):
        m=((z0>z)!=(z1>z)); k[m]^=x[m]<(x1-x0)*(z[m]-z0)/(z1-z0+1e-12)+x0
    return k
# sinus (hollow with the pelvis) and pyramids
SC=A_([.62,0.]); sp=np.column_stack([SC[0]+.62*np.cos(th)*(1-.0*np.sin(th)),1.42*np.sin(th)]); sp[:,0]+=.10*np.abs(np.sin(th))**2
NP=8; pa=np.radians(np.linspace(62,298,NP)); SPp=np.array([sp[int(np.degrees(a)*2)%720] for a in pa]); oa=np.arctan2(OUT[:,1],OUT[:,0]-SC[0]); ob=np.array([OUT[np.argmin(np.abs(np.angle(np.exp(1j*(oa-a)))))] for a in pa])
n=(520,760); X=np.linspace(-2.2,1.9,n[0]); Z=np.linspace(-2.9,2.9,n[1]); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); k=inside(q,OUT); do=cKDTree(OUT).query(q)[0]; ins=inside(q,sp); ds=cKDTree(sp).query(q)[0]*np.where(ins,-1,1)
n1,n2,n3=nz(q,1.6,3,24),nz(q,7,4,40),nz(q,22,5,60); c=np.tile(A_([.70,.33,.23]),(len(q),1))*(1+.05*n1+.05*n3)[:,None]; hgt=.02*n2
c=paint(c,(np.sin(q[:,0]*41+n1*3)*np.sin(q[:,1]*39+n2)>.72)*(do>.10)*.6,(.50,.13,.10))   # filters, seen as tiny red dots
med=np.zeros(len(q)); strp=np.zeros(len(q)); 
for i in range(NP):
    A,B=SPp[i],SPp[i]+(ob[i]-SPp[i])*.72; ax=B-A; L_=np.linalg.norm(ax); ax/=L_; w=q-A; t=w@ax/L_; s=w@A_([-ax[1],ax[0]]); wd=(.13+.40*np.clip(t,0,1)**.85)*(1.08 if i in(0,NP-1) else 1.); e=1-(t-.86)/.20*(t>.86); m=sm((wd*np.sqrt(np.clip(e,0,1))-np.abs(s))/.05+.5)*(t>-.06); a_=s/(wd+1e-6)
    med=np.maximum(med,m); strp=np.where(m>.3,np.sin(a_*26+.6*n1),strp)
c=paint(c,med,(.42,.085,.085)); c*=(1+.16*strp*med)[:,None]; bnd=np.exp(-((med-.5)/.28)**2); c=paint(c,bnd*.55,(.36,.03,.05)); hgt+=.07*med+.012*strp*med
c=paint(c,1-sm((do-.035)/.03),(.86,.56,.48)); fat=sm(-ds/.05+.5); c=paint(c,fat,A_([.88,.68,.36])*(1+.10*n2)[:,None]); hgt=hgt*(1-fat)-fat*(.40*sm(-ds/.35)-.05*n2)
g=grid(*n); ok=k[g].all(1); cmesh('cut',np.column_stack([q[:,0],-hgt,q[:,1]])+C,g[ok],np.clip(c,0,1),vmat('cut',rough=.38,bump=.28,ns=7,coat=.4))
v,f=ico(6); capm=F_('caps',(.50,.13,.10),bump=.22,nscale=2.2,mottled=.22,coat=.5); V=bean(v,1,H)
def half(sg):
    kk=v[:,1]*sg>=-.012; W=V.copy(); W[:,1]=np.where(np.abs(v[:,1])<.012,0,W[:,1]); return W,f[kk[f].all(1)]
W,Fb=half(1); obj(W+C,Fb,capm); ed=np.column_stack([OUT[:,0],0*th,OUT[:,1]]); tube(np.vstack([ed,ed[:2]])+C,.040,F_('rim',(.74,.36,.28),coat=.4),8)
FH=empty(C); W,Ff=half(-1); fo=obj(W,Ff,capm); fo.parent=FH; VI=ico(4)
o=obj(np.column_stack([q[:,0],0*q[:,0]-.01,q[:,1]]),g[ok][:,::-1],F_('fcut',(.66,.30,.22))); o.parent=FH
# collecting system: cups on the tips, joining into pelvis and ureter
pel=see('pel',(.96,.84,.60),.50,rough=.25,coat=.7); PV=C+A_([1.32,-.40,-.08]); UR=curve([PV+A_([-.25,0,.05]),PV,PV+A_([.42,.02,-.42]),PV+A_([.62,.05,-1.3]),PV+A_([.60,.08,-2.6]),PV+A_([.42,.1,-4.4]),PV+A_([.40,.1,-6.6])],260); URr=np.interp(np.linspace(0,1,260),[0,.05,.12,.22,1],[.34,.36,.28,.155,.14]); inst(tubedr(UR,URr,pel,20)); MJ=[C+A_([.80,-.36,.72]),C+A_([.62,-.40,-.05]),C+A_([.80,-.36,-.78])]
for m_ in MJ: inst(tubedr(curve([m_,(m_+PV)/2+A_([-.06,0,0]),PV+A_([-.12,0,.0])],40),np.linspace(.17,.24,40),pel,16))
TIP=[C+A_([p[0],-.12,p[1]]) for p in SPp]; mj=[0,0,0,1,1,2,2,2]; PTH=[]
for i,t in enumerate(TIP):
    m_=MJ[mj[i]]; d_=(m_-t); inst(tubedr(curve([t+A_([0,-.04,0])-d_*.04,t+d_*.28+A_([0,-.10,0]),t+d_*.65+A_([0,-.05,0]),m_],40),np.interp(np.linspace(0,1,40),[0,.14,.45,1],[.27,.20,.115,.16]),pel,16)); PTH.append(arcl(np.vstack([curve([t-d_*.05,t+d_*.28+A_([0,-.10,0]),m_,(m_+PV)/2+A_([-.06,0,0]),PV],60)[:-1],UR[16:]]),400))
# artery (red) and vein (blue): enter behind and beside the pelvis, run up between the pyramids
ar,ve=F_('art',(.74,.07,.05),bump=.2,coat=.4),F_('vei',(.13,.17,.46),bump=.2,coat=.4)
for m_,off,R0_,x0,dz in ((ar,-.05,.17,.0,.42),(ve,-.20,.20,.0,.05)):
    S=C+A_([1.05,off,dz]); tube(curve([S+A_([4.2,.1,.75]),S+A_([2.2,.05,.45]),S+A_([1.0,0,.12]),S],60),R0_,m_,14)
    for i in range(NP-1):
        a=(SPp[i]+SPp[i+1])/2; b=(ob[i]+ob[i+1])/2; e_=a+(b-a)*.66; j=.055 if m_ is ar else -.055; P=curve([S,[(S[0]+C[0]+a[0])/2,off-.12,(S[2]+C[2]+a[1])/2],[C[0]+a[0]+j,-.10,C[2]+a[1]+j],[C[0]+(a[0]+e_[0])/2+j,-.07,C[2]+(a[1]+e_[1])/2+j],[C[0]+e_[0]+j,-.05,C[2]+e_[1]+j]],60); inst(tubedr(P,np.linspace(.085,.032,60),m_,9))
dm=ball(glow('gold2',(1.,.50,.03),.8),3); ND=9; DP=[(inst(dm),i,j) for i in range(NP) for j in range(ND)]; view=std((.5,-13.,2.0),(0,0,.25),fs=30); v0=view
def frame(f):
    u=ss(f,8,66); FH.location=tuple(C+A_([-7.2*u**1.6,-3.4*math.sin(u*np.pi*.62),1.4*u])); FH.rotation_euler=(0,0,-1.25*u); hide(FH,f>=69)
    for o,i,j in DP:
        a=((f-70)/120.*3+j+.37*i)/ND%1 ; put(o,on(PTH[i],a)+A_([.03*math.sin(i*2.+a*9),-.02,0]),s=.074*sm(a/.02)+1e-4,hide=a>.99)
