# one kidney cut open, seen from the front (built on film 34, scene kidney). MODE:
# pyelo: 0..100 rods climb the ureter, 60..200 pus fills pyramids and cortex in stripes, 200..240 stays
# block: 0..45 a stone slides into the ureter and sticks, 45..210 the urine backs up and the pelvis swells
# ckd: 0..20 healthy, 20..210 it shrinks, turns pale and rough
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','pyelo'); r=R3(3); EE=empty((0,0,0)); H=2.75; C=A_([-.62,0,.62]); th=np.linspace(0,2*np.pi,721)[:-1]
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
g=grid(*n); ok=k[g].all(1); CV=np.column_stack([q[:,0],-hgt,q[:,1]]); CC=np.clip(c,0,1); CO=cmesh('cut',CV+C,g[ok],CC,vmat('cut',rough=.38,bump=.28,ns=7,coat=.4))
w_=q-SC; an=np.arctan2(w_[:,1],w_[:,0])%(2*np.pi); rr=np.clip(ds/(ds+do+1e-6),0,1); sick=np.zeros(len(q)); late=np.zeros(len(q))
for a0,wd,t_ in ((pa[1],.20,0.),(pa[2]+.06,.15,.12),(pa[4],.17,.22),(pa[6]-.03,.21,.06)): dl=np.abs(np.angle(np.exp(1j*(an-a0)))); m=sm((wd*(.55+.6*rr)-dl)/.05+.5); st_=sm((np.sin(an*150+2.0*n1)-.05)/.5)*(rr<.72)+(rr>=.66)*sm((n2+.55*n1-.1)/.4); sick=np.maximum(sick,m*np.clip(st_,0,1)); late=np.where(m>.05,t_+.62*rr,late)
sick*=(~ins)*(do>.05); halo=0
v,f=ico(6); capm=F_('caps',(.50,.13,.10),bump=.22,nscale=2.2,mottled=.22,coat=.5); V=bean(v,1,H)
def half(sg):
    kk=v[:,1]*sg>=-.012; W=V.copy(); W[:,1]=np.where(np.abs(v[:,1])<.012,0,W[:,1]); return W,f[kk[f].all(1)]
W,Fb=half(1); BK=obj(W+C,Fb,capm); BV=W.copy(); ed=np.column_stack([OUT[:,0],0*th,OUT[:,1]]); EDp=np.vstack([ed,ed[:2]]); b8=np.linspace(0,2*np.pi,9); RM_=obj(np.zeros((len(EDp)*9,3)),grid(len(EDp),9),F_('rim',(.74,.36,.28),coat=.4))
# collecting system: cups on the tips, joining into pelvis and ureter
pel=see('pel',(.96,.84,.60),.50,rough=.25,coat=.7); PV=C+A_([1.32,-.40,-.08]); UR=curve([PV+A_([-.25,0,.05]),PV,PV+A_([.42,.02,-.42]),PV+A_([.62,.05,-1.3]),PV+A_([.60,.08,-2.6]),PV+A_([.42,.1,-4.4]),PV+A_([.40,.1,-6.6]),PV+A_([.40,.1,-13.])],260); URr=np.interp(np.linspace(0,1,260),[0,.03,.075,.14,1],[.34,.36,.28,.155,.14]); PEL=[]; PEL.append((obj(np.zeros((260*21,3)),grid(260,21),pel),UR,URr,20,'u')); MJ=[C+A_([.80,-.36,.72]),C+A_([.62,-.40,-.05]),C+A_([.80,-.36,-.78])]
for m_ in MJ: PEL.append((obj(np.zeros((40*17,3)),grid(40,17),pel),curve([m_,(m_+PV)/2+A_([-.06,0,0]),PV+A_([-.12,0,.0])],40),np.linspace(.17,.24,40),16,'m'))
TIP=[C+A_([p[0],-.12,p[1]]) for p in SPp]; mj=[0,0,0,1,1,2,2,2]; PTH=[]
for i,t in enumerate(TIP):
    m_=MJ[mj[i]]; d_=(m_-t); PEL.append((obj(np.zeros((40*17,3)),grid(40,17),pel),curve([t+A_([0,-.04,0])-d_*.04,t+d_*.28+A_([0,-.10,0]),t+d_*.65+A_([0,-.05,0]),m_],40),np.interp(np.linspace(0,1,40),[0,.14,.45,1],[.27,.20,.115,.16]),16,'c')); PTH.append(arcl(np.vstack([curve([t-d_*.05,t+d_*.28+A_([0,-.10,0]),m_,(m_+PV)/2+A_([-.06,0,0]),PV],60)[:-1],UR[16:]]),400))
# artery (red) and vein (blue): enter behind and beside the pelvis, run up between the pyramids
ar,ve=F_('art',(.74,.07,.05),bump=.2,coat=.4),F_('vei',(.13,.17,.46),bump=.2,coat=.4)
for m_,off,R0_,x0,dz in ((ar,-.05,.17,.0,.42),(ve,-.20,.20,.0,.05)):
    S=C+A_([1.05,off,dz]); tube(curve([S+A_([9.2,.1,1.6]),S+A_([4.2,.1,.75]),S+A_([2.2,.05,.45]),S+A_([1.0,0,.12]),S],60),R0_,m_,14)
    for i in range(NP-1):
        a=(SPp[i]+SPp[i+1])/2; b=(ob[i]+ob[i+1])/2; e_=a+(b-a)*.66; j=.055 if m_ is ar else -.055; P=curve([S,[(S[0]+C[0]+a[0])/2,off-.12,(S[2]+C[2]+a[1])/2],[C[0]+a[0]+j,-.10,C[2]+a[1]+j],[C[0]+(a[0]+e_[0])/2+j,-.07,C[2]+(a[1]+e_[1])/2+j],[C[0]+e_[0]+j,-.05,C[2]+e_[1]+j]],60); inst(tubedr(P,np.linspace(.085,.032,60),m_,9))
dm=ball(glow('gold2',(1.,.50,.03),.8),3); ND=9; DP=[(inst(dm),i,j) for i in range(NP) for j in range(ND)]; view=std((.5,-13.,2.0),(0,0,.25),fs=30)
def tubv(P,rad,n):
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N); t=np.arange(n+1)/n*2*np.pi; return (P[:,None]+rad[:,None,None]*(np.cos(t)[None,:,None]*N[:,None]+np.sin(t)[None,:,None]*B[:,None])).reshape(-1,3)
if MD=='pyelo': rm=F_('ecoli',(.24,.44,.66),bump=.25,nscale=7,coat=.4); me=rodd(.105,.042,rm); BG=[(inst(me),int(r.integers(NP)) if i%3 else (1,2,4,6)[i%4],r.uniform(0,1),r.normal(0,1,3),r.uniform(.0,1.)) for i in range(150)]
if MD=='block': sv,sf=ico(4); STN=inst(data(sv*A_([.24,.22,.30])*(1+.16*nz(sv,5,3)+.08*nz(sv,14,4))[:,None],sf,F_('stone',(.62,.46,.24),bump=.8,nscale=9,rough=.7,coat=.05)))
AR=arcl(UR,1200)
if MD=='ckd':
    phi=np.arctan2(q[:,1],q[:,0]); f1=lambda P:np.clip(nz(P*A_([1,1,1]),3.2,7,20),-.6,2.)*.030+np.clip(nz(P,6.5,8,24)-.35,0,2.)*.030
    dq=np.column_stack([q[:,0],0*q[:,0],q[:,1]]); fc=f1(dq); fb=f1(BV); fe=f1(EDp); sc=np.zeros(len(q))
    for a0 in (1.9,2.75,3.6,4.35): dl=np.abs(np.angle(np.exp(1j*(phi-a0)))); sc=np.maximum(sc,sm((.13*(1-.6*(1-np.clip(do/.7,0,1)))-dl*np.clip(do/.7,.15,1)*0-dl)/.05+.5)*sm((.75-do)/.25))
for o in list(scn.objects):
    if o is not EE and o.parent is None and o.type in('MESH','EMPTY') and not o.name.startswith('cyc'): o.parent=EE
def frame(f):
    cy=2*np.pi*f/120.; ed_=EDp; 
    if MD=='ckd':
        k=ss(f,20,210); s_=1-.36*k; EE.scale=(s_,)*3; EE.location=tuple(A_(C)*(1-s_)*A_([1,1,1])+A_([.12*k,0,0])); w=lambda P,F,P0:P*(1-k*F)[:,None]
        c1=CC*(1-k*.42)+A_([.80,.66,.56])[None]*k*.42; c1=paint(c1,sc*k*.85,(.90,.80,.70)); setc(CO,np.clip(c1,0,1)); setv(CO,w(CV,fc*sm((1.3-do)/1.),0)+C); setv(BK,w(BV,fb*1.5,0)+C); ed_=EDp*(1-k*fe)[:,None]
        if f>0: b=capm.node_tree.nodes['Principled BSDF']; b.inputs['Coat Weight'].default_value=.5*(1-k)
    if MD=='pyelo':
        k=f; gsw=1+.035*ss(f,60,190); EE.scale=(gsw,)*3; EE.location=tuple(A_(C)*(1-gsw)); t=np.clip((f-62-late*105)/38.,0,1); a=sick*t; h=np.clip(sick*1.0+.0,0,1); c1=paint(CC,np.clip(a*1.3,0,1)*.35,(.62,.05,.05)); c1=paint(c1,a*.92,(.93,.84,.48)); setc(CO,np.clip(c1,0,1)); P=CV.copy(); P[:,1]-=.05*a; setv(CO,P+C)
    if f==_FRS[0] or MD!='pyelo' or True: setv(BK,(BV if MD!='ckd' else BV*(1-ss(f,20,210)*fb*1.5)[:,None])+C); CO.data.update()
    setv(RM_,(ed_[:,None]+C+.040*(np.cos(b8)[None,:,None]*(ed_/np.linalg.norm(ed_,axis=1)[:,None])[:,None]+np.sin(b8)[None,:,None]*A_([0,1,0])[None,None])).reshape(-1,3))
    sw=ss(f,45,205) if MD=='block' else 0
    if MD=='block':
        u=.012+.123*ss(f,4,44); p=AR[int(u*1199)]; put(STN,p,(0,.6*(1-ss(f,4,44)),.3)); ax=q-SC; dn=np.linalg.norm(ax,axis=1)+1e-6; push=sw*.17*np.exp(-np.clip(ds,0,9)/.50)*(do>.02)*sm(do/.35); P=CV.copy(); P[:,0]+=ax[:,0]/dn*push; P[:,2]+=ax[:,1]/dn*push; setv(CO,P+C); setc(CO,np.clip(CC*(1-.22*sw)+A_([.84,.62,.52])[None]*.22*sw,0,1))
    for o,P,R,n_,t in PEL:
        if sw>0:
            if t=='u': x=np.linspace(0,1,260); R=R*(1+sw*(1.05*sm((.115-x)/.10)+.75*(x<.135)*sm((x-.02)/.05)))
            elif t=='m': R=R*(1+1.15*sw)
            else: R=R*(1+sw*np.interp(np.linspace(0,1,40),[0,.4,1],[.45,1.5,1.3]))
        setv(o,tubv(P,R,n_))
    for o,i,j in DP:
        a=(f/120.*3+j+.37*i)/ND%1; g=1.
        if MD=='block': g=1-ss(f,40,70)*(a>.42)-ss(f,70,150)*(a<=.42)*.55
        if MD=='ckd': g=1. if (i*ND+j*7)%10>=6.5*ss(f,40,200) else 1-ss(f,60+j*8,90+j*8)
        put(o,on(PTH[i],a)+A_([.03*math.sin(i*2.+a*9),-.02,0]),s=.074*sm(a/.02)*max(g,0)+1e-4,hide=a>.99 or g<.02)
    if MD=='pyelo':
        for o,i,u,v,z in BG:
            t0=u*95-20; k=(f-t0)/75.; a=1-min(max(k,0),1)**.9*(1-.04-.02*abs(v[0])); Q=on(PTH[i],a*.80); Q2=on(PTH[i],max(a*.80-.012,0)); d=A_(Q2)-A_(Q); th_=math.atan2(-d[2],d[0]) if np.linalg.norm(d)>1e-5 else v[2]
            wd=.10*(1 if a<.5 else .7); put(o,A_(Q)+A_([wd*np.clip(v[1],-1,1),-.12,.6*wd*np.clip(v[2],-1,1)])+A_([.02*math.sin(cy*3+v[0]*5),0,.02*math.cos(cy*3+v[1]*5)]),(0,th_+.4*v[0]+.15*math.sin(cy*2+v[2]*4),0),hide=k<=0)
