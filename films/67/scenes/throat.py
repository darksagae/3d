# head from the side, clear. The cup comes (0-44); throat and neck muscles clamp (48-60), again and again; the head pulls back, the cup goes (72-104); saliva with virus runs from the lip (100-199)
exec(open(HERE+'/lib.py').read()); r=R3(5); PV_=A_([0,-.60,13.6])
def headfn(P):
    S=smin; d=_ell(P,(0,-.85,15.78),(.78,1.0,.90)); d=S(d,_ell(P,(0,-1.28,15.02),(.55,.58,.80)),.25); d=S(d,_ell(P,(0,-1.70,15.60),(.44,.15,.13)),.14); d=S(d,_cap(P,(0,-1.82,15.44),(0,-2.10,15.10),.065,.105),.09); d=S(d,_ell(P,(0,-1.92,15.04),(.17,.12,.08)),.06)
    Q=np.abs(P*[1,0,0])+P*[0,1,1]; d=S(d,_cap(Q,(.44,-.80,14.78),(.06,-1.66,14.40),.15,.17),.18); d=S(d,_ell(P,(0,-1.76,14.42),(.23,.19,.17)),.12); d=S(d,_ell(P,(0,-1.92,14.87),(.23,.12,.07)),.05); d=S(d,_ell(P,(0,-1.88,14.62),(.21,.11,.07)),.05); d=np.maximum(d,-S(_ell(P,(0,-1.80,14.75),(.30,.45,.052)),d*0+9,.01)); d=S(d,_ell(Q,(.78,-.74,15.2),(.07,.20,.31)),.05); d=np.maximum(d,-_ell(Q,(.31,-1.80,15.40),(.15,.14,.085)))
    d=S(d,_cap(P,(0,-.60,14.6),(0,-.55,12.7),.56,.62),.22); d=S(d,_ell(P,(0,-1.12,13.72),(.15,.12,.20)),.14); d=S(d,_cap(Q,(0,-.55,12.75),(1.9,-.50,12.15),.60,.55),.35); d=S(d,_cap(Q,(1.88,-.50,12.15),(2.35,-.50,7.6),.54,.42),.2); return S(d,_ell(P,(0,-.85,10.0),(1.6,1.05,2.9)),.45)
V,F=sdfmesh(headfn,[-3.0,-2.4,8.2],[3.0,.45,16.9],.045); hm=vmat('hsk',rough=.42,bump=.2,ns=9,coat=.15,mott=.06); hm.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=.34; ROOTE=empty(tuple(PV_)); 
H=cmesh('head',V-PV_,F,np.tile(SKD*1.25,(len(V),1))*(1+.07*nz(V,4,4))[:,None],hm); H.parent=ROOTE; ev=F_('eye',(.62,.55,.50),rough=.15,bump=0,mottled=.02,coat=1.); [ (inst(ball(ev,4),A_([g*.31,-1.63,15.40])-PV_,s=.125,par=ROOTE),inst(ball(F_('iris',(.05,.025,.015),rough=.1,bump=0,coat=1.),3),A_([g*.315,-1.725,15.40])-PV_,s=.055,par=ROOTE)) for g in (1,-1)]
B=organ('brain'); bm=vmat('brm',rough=.4,bump=.1,ns=6,coat=.35,mott=.08)
for k in B:
    if 'ven' in k: continue
    v=A_(B[k][0],float)/100.; c=mix((.80,.50,.44),(.86,.13,.06),np.clip(.45+.5*nz(v,3,3),0,1)); o=cmesh('b'+k,v*A_([.94,.94,.94])+A_([0,-.05,.93])-PV_,B[k][1],c,bm); o.parent=ROOTE
# gullet: mouth, throat, food pipe; open towards the camera (+x)
from scipy.interpolate import CubicSpline as CS
KP=A_([(-1.86,14.75),(-1.45,14.79),(-1.08,14.66),(-.94,14.30),(-.88,13.7),(-.84,12.9),(-.74,11.8),(-.66,10.4),(-.66,8.4)]); d_=np.r_[0,np.cumsum(np.linalg.norm(np.diff(KP,axis=0),axis=1))]; ts=np.linspace(0,1,150); C2=CS(d_/d_[-1],KP); CY_=C2(ts); T2=C2(ts,1); T2/=np.linalg.norm(T2,axis=1)[:,None]; N2=np.column_stack([-T2[:,1],T2[:,0]]); an=np.linspace(.85,2*np.pi-.85,48)
def R0(t): return .15+.05*np.exp(-((t-.28)/.08)**2)-.045*sm((t-.35)/.12)
def sweep(R): x=R[:,None]*np.cos(an)[None]; q=R[:,None]*np.sin(an)[None]; return np.stack([x,CY_[:,0:1]+N2[:,0:1]*q,CY_[:,1:2]+N2[:,1:2]*q],-1).reshape(-1,3)-PV_
GU=obj(sweep(R0(ts)),grid(150,48),F_('gul',(.84,.36,.34),rough=.25,bump=.25,nscale=10,coat=.7)); GU.parent=ROOTE
RG=[]; rm_=F_('con',(.66,.10,.08),bump=.35,nscale=12,mottled=.2,coat=.35); rt=np.linspace(.21,.84,17)
def ringv(i,k):   # one muscle band around the tube
    t=rt[i]; j=int(t*149); R=R0(np.array([t]))[0]*(1-.74*k)+.028+.030*k; th=.034+.026*k; b=np.linspace(0,2*np.pi,11); A,Bb=np.meshgrid(an,b,indexing='ij'); rad=R+th*np.cos(Bb); s=th*1.5*np.sin(Bb); x=rad*np.cos(A); q=rad*np.sin(A); return np.stack([x,CY_[j,0]+N2[j,0]*q+T2[j,0]*s,CY_[j,1]+N2[j,1]*q+T2[j,1]*s],-1).reshape(-1,3)-PV_
for i in range(17): o=obj(ringv(i,0),grid(48,11),rm_); o.parent=ROOTE; RG.append(o)
wp=F_('wp',(.82,.66,.56),coat=.4); 
WP=CS([0,.35,1],A_([(0,-1.16,13.50),(0,-1.13,13.05),(0,-1.0,12.32)]))(np.linspace(0,1,40)); wi=F_('wpi',(.74,.38,.34),rough=.3,coat=.4)
def airway(P,r0,r1,n,flat=.80):   # wall with ribs of cartilage; forks are plain overlaps
    k=len(P); R=np.linspace(r0,r1,k); inst(tubedr(P-PV_,R*.90,wi,20),par=ROOTE); T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]
    for i in np.linspace(1,k-2,n).astype(int): N=np.cross(T[i],[.13,.97,.21]); N/=np.linalg.norm(N); B_=np.cross(T[i],N); b=np.linspace(0,2*np.pi,30)[:,None]; inst(tubed(P[i]+R[i]*(np.cos(b)*N+np.sin(b)*B_)-PV_,.19*R[i]+.004,wp,7),par=ROOTE)
airway(WP,.135,.130,14)
for g in (1,-1):   # two main bronchi, each with its first branches; the right one (x<0) is steeper
    q=lambda P,n=24:CS(np.linspace(0,1,len(P)),A_(P))(np.linspace(0,1,n)); e_=(g*.52,-.86,11.86) if g>0 else (g*.40,-.88,11.78); airway(q([(0,-1.0,12.36),(g*.20,-.95,12.14),e_]),.105,.085,7)
    for d_,w in (((g*.30,-.22,.16),.058),((g*.34,.02,-.42),.066),((g*.10,.10,-.66),.062)): airway(q([A_(e_)+[-g*.05,-.01,.03],A_(e_)+A_(d_)*.5+[g*.03,0,-.02],A_(e_)+d_]),w,w*.72,6)
# spine behind the gullet: bodies, discs and spines, neck curve then chest curve
vm_=F_('vert',(.88,.78,.62),bump=.3,nscale=9,coat=.15); dm_=F_('disc',(.62,.70,.76),coat=.3); zz=[14.50]
while zz[-1]>8.5: zz.append(zz[-1]-(.185 if zz[-1]>13.1 else .255))
sy=lambda z:float(np.interp(z,[8.4,10,11.3,12.4,13.1,13.8,14.6],[-.36,-.24,-.20,-.33,-.47,-.54,-.46]))
VB=[ball(vm_,3,(1,1,1),b=.05,fr=3,seed=k) for k in range(3)]
for i,z in enumerate(zz):
    a=1 if z>13.1 else 1.30; y=sy(z); inst(VB[i%3],A_([0,y,z])-PV_,(0,0,0),(.150*a,.120*a,.082*a),par=ROOTE); inst(ball(dm_,2),A_([0,y+.0,z-(.092 if z>13.1 else .128)])-PV_,(0,0,0),(.135*a,.108*a,.035*a),par=ROOTE)
    P=A_([(0,y+.10*a,z),(0,y+.20*a,z-.03*a),(0,y+.29*a,z-.13*a)]); inst(tubedr(P-PV_,A_([.050,.040,.028])*a,vm_,10),par=ROOTE)
lar=inst(ball(wp,4,(.17,.15,.22),b=.06),A_([0,-1.14,13.70])-PV_,par=ROOTE); epi=inst(ball(F_('epg',(.90,.60,.50),coat=.5),3,(.11,.035,.16)),A_([0,-1.10,14.10])-PV_,(.5,0,0),par=ROOTE)
tong=inst(ball(F_('ton',(.80,.32,.32),bump=.4,nscale=14,coat=.6),4,(.24,.44,.13),b=.03),A_([0,-1.42,14.60])-PV_,par=ROOTE)
SCM=[]
for g in (1,-1):
    P=path_=np.array([[g*.66,-.52,14.85],[g*.60,-.72,14.1],[g*.40,-.98,13.3],[g*.14,-1.06,12.75]]); q=CS(np.linspace(0,1,4),P)(np.linspace(0,1,40)); SCM.append((inst(tubedr(q-PV_,.085*np.sin(np.pi*np.linspace(.12,.88,40)),rm_,12),par=ROOTE)))
gl=see('gla',(.86,.93,.98),.22,rough=.03,coat=1.); wt=see('wat',(.45,.68,.90),.50,rough=.04,coat=1.); CUP=empty(); a=np.linspace(0,2*np.pi,60); pr=[(0,-.42),(.27,-.42),(.29,-.38),(.34,.44),(.32,.44),(.27,-.34),(0,-.35)]; inst(data(np.concatenate([np.column_stack([R*np.cos(a),R*np.sin(a),0*a+z]) for R,z in pr]),grid(7,60)[:,::-1],gl),par=CUP); pw=[(0,-.33),(.265,-.33),(.305,.17),(0,.17)]; WA=inst(data(np.concatenate([np.column_stack([R*np.cos(a),R*np.sin(a),0*a+z]) for R,z in pw]),grid(4,60)[:,::-1],wt),par=CUP)
wb=ball(wt,2); SPL=[(inst(wb),r.uniform(),r.normal(0,1,3)) for _ in range(26)]; sv=ball(see('sal',(.90,.93,.95),.55,rough=.04,coat=1.),3); DR=[(inst(sv,par=ROOTE),k/12.,r.normal(0,1,3)) for k in range(12)]; POOL=inst(ball(see('sal',(.90,.93,.95),.55)  ,3,(.17,.30,.045)),A_([0,-1.52,14.735])-PV_,par=ROOTE); BM=bullet_me(.018,.062,n=20); VV=[(inst(BM,par=ROOTE),r.uniform(),r.normal(0,1,3)) for _ in range(46)]
world(col=(.24,.18,.18),k=.9,bg=(.026,.014,.018)); cyc.area('k',(12,-12,20),(0,-.9,14.3),4,1500,(1,.95,.88)); cyc.area('r',(-4,8,18),(0,-.5,14.3),4,1300,(.75,.84,1)); cyc.area('f',(14,-4,10),(0,-.9,14),8,500,(.9,.93,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
def spasm(f):
    e=ss(f,47,55)*(1-ss(f,82,100))+ss(f,122,129)*(1-ss(f,142,156))+ss(f,168,175)*(1-ss(f,186,199)); return e*(.86+.14*math.sin(f*1.9))
def frame(f):
    k=spasm(f); kr=np.clip(k*(1+.0*ts),0,1)*sm((ts-.17)/.08); GU_R=R0(ts)*(1-.80*kr); setv(GU,sweep(GU_R))
    for i,o in enumerate(RG): setv(o,ringv(i,k*(.85+.15*math.sin(f*1.3+i))))
    for o in SCM: o.scale=(1+.0*k,)*3
    ROOTE.rotation_euler=(-(.17*k+.02*math.sin(f*2.3)*k),0,0); ROOTE.location=tuple(PV_+A_([0,.10*k,.03*k])); lar.location=tuple(A_([0,-1.14,13.70+.16*k])-PV_)
    u=ss(f,0,44); v=ss(f,72,104); p=A_([.05,-5.4,13.9])*(1-u)+A_([.05,-2.42,14.62])*u; p=p*(1-v)+A_([.05,-5.6,13.3])*v; sh=.03*math.sin(f*2.1)*ss(f,46,54)*(1-v); put(CUP,p+A_([0,-.16*ss(f,50,60)*(1-v),sh]),(.42*u*(1-v)+.10*math.sin(f*1.7)*ss(f,46,54)*(1-v),0,0))
    for o,q,w in SPL: b=(f-52-24*q)/20.; put(o,A_([.12*w[0],-2.25-.5*b-.12*abs(w[1]),14.95+1.0*b*(1-b)*1.6-1.5*b*b]),s=.028+.03*q,hide=not 0<b<1)
    fl=ss(f,96,130); POOL.scale=(max(fl,1e-3),)*3; POOL.hide_render=fl<.02
    for o,q,w in DR:
        t=(f-104)/40.-q; b=t%1 if t>0 else -1; y=-1.96-.02*w[1]; z=14.63-.30*sm(np.clip(b*2,0,1))-1.9*max(0,b-.5)**1.6; put(o,A_([.05*w[0],y+.07*min(1,b*2)-.10*max(0,b-.5),z])-PV_,s=(.042,.042,.055+.05*max(0,b-.4)),hide=b<0)
    for o,q,w in VV: g=ss(f,100+40*q,112+40*q); put(o,A_([.14*w[0]*.6,-1.52-.24*np.clip(w[1],-1.1,1.1),14.75+.012*w[2]+.008*math.sin(f*.2+q*9)])-PV_,w*2+f*.02,max(g,1e-3),g<=.01)
    a=.10*math.sin(f/200*6.28); kit.look(c_,(12.4*math.cos(-.34+a),-1.0+12.4*math.sin(-.34+a),14.9),(0,-1.35,13.85))
