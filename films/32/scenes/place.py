# the lower body seen from the front: aorta and vena cava divide, small old kidneys above, the new kidney comes to rest low on the picture's left (the patient's right side), vessels are joined, it turns pink, urine runs to the bladder. 0..230
exec(open(HERE+'/lib.py').read()); r=R3(5)
art=F_('art',(.74,.08,.06),bump=.2,nscale=4,coat=.45); ven=F_('ven',(.20,.20,.52),bump=.2,nscale=4,coat=.45); ure=F_('ure',(.94,.80,.56),bump=.2,nscale=4,coat=.4)
sp=lambda K,n=120:(lambda K:__import__('scipy.interpolate',fromlist=['x']).CubicSpline(np.linspace(0,1,len(K)),K)(np.linspace(0,1,n)))(A_(K))
# bones of the pelvis and spine, soft and pale, behind everything
bn=F_('bn',(.86,.78,.64),bump=.35,nscale=4,rough=.6,coat=.05); O=organ('bones')
def bonem(k,s,c,ro=None): V,F=O[k]; V=V-V.mean(0); V=V/np.ptp(V,axis=0).max()*s; return V,F
for i in range(6): z=5.3-1.32*i; inst(tubedr(np.column_stack([0*np.linspace(0,1,25),0*np.linspace(0,1,25),np.linspace(-.46,.46,25)]),(.70+.12*np.linspace(-1,1,25)**4)*np.clip(1-np.abs(np.linspace(-1,1,25))**14,.55,1),bn,26),(0,2.0+.10*abs(i-3),z)); inst(tubedr([[0,0,-.12],[0,0,0],[0,0,.12]],[.70,.78,.70],F_('dsk',(.72,.80,.84),coat=.3),24),(0,2.0+.10*abs(i-3),z-.66))
for s in (-1,1):   # wing of the hip bone and the sacrum side
    u,v=np.meshgrid(np.linspace(0,1,50),np.linspace(-1,1,40),indexing='ij'); X=s*(.75+2.9*u**.8); Zc=-3.3+2.5*u**1.2-.0*v; h=1.42*np.sin(np.pi*(.13+.82*u))**.62; Z=Zc-.25*u+h*v; Y=2.0-1.0*u**2-.5*v*u+.10*np.sin(v*3); th=.16; 
    V=np.vstack([np.stack([X,Y-th*np.sqrt(np.clip(1-v**4,0,1)),Z],-1).reshape(-1,3),np.stack([X,Y+th,Z],-1).reshape(-1,3)]); G_=grid(50,40); obj(V,np.vstack([G_,G_[:,::-1]+2000]),bn)
    inst(tubedr(np.column_stack([s*(.55+2.6*np.linspace(0,1,40)),1.3-.9*np.sin(np.linspace(0,np.pi*.55,40)),-4.0-1.4*np.linspace(0,1,40)**.7+1.0*np.linspace(0,1,40)**3]),.26,bn,14))
inst(ball(bn,4,(.80,.45,1.35),b=.05),(0,2.2,-3.3))
# great vessels: aorta right of the picture's middle (patient's left), vena cava on the picture's left
Ao=sp([[.34,.9,6.8],[.32,.8,3.6],[.28,.7,.2]]); V1=sp([[-.42,.95,6.8],[-.42,.9,3.6],[-.36,.95,-.25]]); inst(tubedr(Ao,.27,art,22)); inst(tubedr(V1,.33,ven,22))
IA={s:sp([[.28,.7,.28],[.28+s*.75,.45,-.85],[.10+s*1.95,.05,-2.35],[s*2.45,-.10,-3.9],[s*2.55,-.05,-6.2],[s*2.5,0,-8.6]]) for s in (-1,1)}; IV={s:sp([[-.36,.95,-.15],[-.30+s*.75,.75,-1.05],[-.05+s*1.75,.38,-2.55],[s*2.12,.18,-4.0],[s*2.18,.2,-6.2],[s*2.14,.2,-8.6]]) for s in (-1,1)}
for s in (-1,1): inst(tubedr(IA[s],.185,art,18)); inst(tubedr(IV[s],.225,ven,18)); q=sp([[.10+s*1.05,.42,-1.30],[s*.75,.8,-2.3],[s*.95,.9,-3.3]],50); inst(tubedr(q,.12-.05*np.linspace(0,1,50),art,12))
# kidney shape: a bean with the dent (hilum) at +x
def bean(w=.62,d=.42,h=1.05,n=5):
    v,f=ico(n); x,y,z=v.T; V=np.column_stack([x*w,y*d,z*h]); k=np.exp(-(z/.42)**2)*np.exp(-(y/.75)**2)*np.clip(x,0,1)**1.2; V[:,0]-=.42*k; V[:,0]-=.16*(z**2)*-1*1; return V,f
KV,KF=bean(); lob=1+.012*nz(KV,3.2,4)
def kmesh(col_name,col,s=1.,rough=.0): return data(KV*(1+rough*nz(KV,5,7))[:,None]*s,KF,F_(col_name,col,bump=.18,nscale=5,coat=.45,mottled=.22))
old=data(KV*(1+.05*nz(KV,7,7)+.03*nz(KV,14,8))[:,None],KF,F_('okd',(.52,.36,.30),bump=.5,nscale=8,coat=.15,mottled=.4)); fat=F_('ftt',(.94,.78,.42),bump=.4,nscale=5,coat=.2)
for s in (-1,1):
    e=empty((s*2.05,1.15,3.35-.25*(s<0))); inst(old,(0,0,0),(0,-.18 if s>0 else .18,np.pi if s>0 else 0),.70,par=e); z0=3.35-.25*(s<0); inst(tubedr(sp([[.32,.85,z0+.25],[s*.95,.95,z0+.18],[s*1.70,1.12,z0+.05]],40),.055,art,10)); inst(tubedr(sp([[-.42,.9,z0+.05],[s*.95,.82,z0-.02],[s*1.70,1.08,z0-.08]],40),.075,ven,10)); inst(tubedr(sp([[s*1.65,1.10,z0-.15],[s*1.25,.95,z0-1.6],[s*1.05,.75,-1.0],[s*1.05,.75,-3.0],[s*.45,.55,-4.25]],70),.045,F_('uro',(.80,.66,.50),coat=.3),9))
# bladder: opened at the front so that the urine is seen
BC=A_([0,-.15,-4.45]); bv,bf=ico(5); BV=bv*A_([1.02,.85,.88])*(1+.03*nz(bv,2.5,3))[:,None]; k=BV[:,1]>-.30; bl=F_('bla',(.90,.58,.50),bump=.3,nscale=4,coat=.35); bi=F_('bli',(.97,.78,.70),bump=.3,nscale=4,coat=.35); o=obj(BV+BC,bf[k[bf].all(1)],bl); o=obj(BV*.90+BC+[0,.0,0],bf[k[bf].all(1)][:,::-1],bi); an=np.linspace(0,2*np.pi,100); c_=math.sqrt(1-(.30/.85)**2); tube(np.column_stack([.955*1.02*c_*np.cos(an),0*an-.30,.955*.88*c_*np.sin(an)])+BC,.075,bl,10); inst(tubedr([[0,-.1,-5.25],[0,-.1,-5.7],[0,-.1,-6.8]],[.22,.15,.14],bl,14))
UR=see('uri',(.98,.82,.24),.62,rough=.08,coat=1.); nU,nV=60,16; Ut=obj(np.zeros((nU*nV,3)),grid(nU,nV),UR); Uf=obj(np.zeros((nU*nV,3)),grid(nU,nV),UR)
# the new kidney with its own stumps; front of the hilum towards the middle of the body
NK=empty(); K1=obj(KV,KF,F_('nk',(.80,.62,.56),bump=.18,nscale=5,coat=.5,mottled=.18)); K1.parent=NK; Mk=_M['nk'].node_tree.nodes; 
colr=vmat('nkc',rough=.40,bump=.16,ns=5,coat=.45); _n[0]+=1; K1.hide_render=True; K=cmesh('newk',KV,KF,np.ones((len(KV),3)),colr); K.parent=NK; km=nz(KV,2.2,5); kf=nz(KV,9,6)
NP=A_([-2.18,-.95,-1.15]); NR=(0,.30,0); SC=1.32; M=rot(NR); hil=lambda p:NP+M@(A_(p)*SC); h0=hil([.30,0,0])
def tip(P,k): return P
onv=lambda C,z:A_([np.interp(-z,-C[:,2],C[:,j]) for j in range(3)]); eA,eV=onv(IA[-1],-1.72),onv(IV[-1],-2.42); RA=sp([hil([.10,-.02,.16]),hil([.36,-.12,.16]),eA+[-.06,-.42,.42],eA+[0,-.10,0]],70); RV=sp([hil([.10,.05,-.06]),hil([.34,.02,-.10]),eV+[.34,-.40,.34],eV+[.02,-.12,0]],70); RU=sp([hil([.10,.0,-.22]),hil([.42,-.05,-.55]),[-1.55,-.95,-3.0],[-1.10,-.85,-3.75],[-.62,-.42,-4.0]],110)
def grow(name,P,rad,m): o=obj(np.zeros((len(P)*17,3)),grid(len(P),17),m); return o,P,rad
def sett(o,P,rad,k,off=0):   # a tube whose far end is still short when k<1
    n=len(P); u=np.linspace(0,max(k,.02),n); Q=np.column_stack([np.interp(u,np.linspace(0,1,n),P[:,j]) for j in range(3)])+off; T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); t=np.arange(17)/16*2*np.pi; setv(o,(Q[:,None]+rad*(np.cos(t)[None,:,None]*N[:,None]+np.sin(t)[None,:,None]*B[:,None])).reshape(-1,3))
NA_,NV_,NU_=grow('a',RA,.115,art),grow('v',RV,.15,ven),grow('u',RU,.075,ure)
clm=F_('stl',(.74,.77,.82),rough=.2,bump=0,mottled=0,coat=.6); clm.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=1.
CLP=[]
for p,ro in ((onv(IA[-1],-1.38)+[0,-.24,0],1.05),(onv(IV[-1],-2.0)+[0,-.30,0],1.05)): e=empty(tuple(p)); [inst(tubedr([[-.42,0,.05*s],[0,-.02,.055*s],[.42,0,.05*s]],[.035,.045,.03],clm,10),par=e) for s in (-1,1)]; [inst(tubedr([[.40,0,.05*s],[.9,-.1,.05*s+.10*s],[1.25,-.15,.24*s]],.035,clm,10),par=e) for s in (-1,1)]; e.rotation_euler=(0,ro,0); CLP.append((e,p))
me=rbcd(.045); 
drp=ball(see('urd',(.98,.84,.30),.75,rough=.05,coat=1.),2); DP=[(inst(drp),r.uniform()) for _ in range(26)]
view=std((.3,-15.0,.9),(-.15,0,-.35),lens=40)
def frame(f):
    inn=ss(f,4,60); put(NK,NP+A_([-1.6,-2.6,2.4])*(1-inn),(NR[0],NR[1]+.5*(1-inn),NR[2]),SC); off=A_([-1.6,-2.6,2.4])*(1-inn); j=ss(f,56,84); ju=ss(f,96,122); sett(*NA_,.42+.58*j,off); sett(*NV_,.42+.58*j,off); sett(*NU_,.40+.60*ju,off)
    for i,(e,p) in enumerate(CLP): a=ss(f,28,46)*(1-ss(f,90,108)); put(e,p+A_([2.2,-2.5,1.0])*(1-a),hide=False); hide(e,a<.01)
    pk=np.clip((f-98-26*(.5+KV[:,0]*-.7+.10*km))/26.,0,1); pk=pk*pk*(3-2*pk); c=A_([.80,.66,.58])[None]*(1-pk[:,None])+A_([.78,.27,.20])[None]*pk[:,None]; c=c*(1+.07*km[:,None]+.04*kf[:,None]); setc(K,np.clip(c,0,1))
    b=1+.012*pk.mean()*math.sin(2*np.pi*f/20.); K.scale=(b,b,b)
    fill=ss(f,138,232); zt=-.62+.62*fill; tt=np.linspace(0,2*np.pi,nU); rr=np.linspace(0,1,nV); w=lambda z:.88*1.02*math.sqrt(max(1-(z/.80)**2,.02))
    R_,T_=np.meshgrid(rr,tt); wz=w(zt); yf=-.27; xx=wz*R_*np.cos(T_); yy=np.maximum(wz*.80*R_*np.sin(T_),yf); setv(Ut,(np.stack([xx,yy,zt+.012*np.sin(xx*7+f*.2)],-1).reshape(-1,3)+BC)); zz=np.linspace(-.72,zt,nV); xs=np.linspace(-1,1,nU); X_=np.stack([np.outer(xs,[w(z)*.96 for z in zz]),np.full((nU,nV),yf),np.repeat(zz[None],nU,0)],-1); setv(Uf,X_.reshape(-1,3)+BC)
    for o in (Ut,Uf): o.hide_render=fill<.01
    for o,u in DP: g=((f-124)/40.+u); q=g%1; on=ss(f,124+30*u,132+30*u); p=RU[int(min(q/.8,1)*109)] if q<.8 else RU[-1]+A_([.35*(q-.8)/.2,-.05,(-.45+.4*fill)*((q-.8)/.2)**2*1.0]); put(o,p+[0,-.03 if q<.8 else -.12,0],s=(.05 if q<.8 else .06)*on+1e-4,hide=on<.02 or q<.8)
