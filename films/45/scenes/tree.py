# the liver as glass: green bile runs down its tree of ducts, blue-white proteins run up into the big vein. Gallbladder, bile duct, pancreas, duodenum. loop 0..119
# MODE=stuck (closer): 0-55 the gallbladder squeezes, a stone blocks its neck; 55-110 the wall swells and reddens; 110-150 the stone slips into the common duct and sticks at the end; 150-240 bile backs up and the liver turns yellow-green
exec(open(HERE+'/lib.py').read()); SK=os.environ.get('MODE')=='stuck'; O=organ('gut'); C0=A_([0,-125.,1112]); K=1/33.; r=R3(4); view=std((-.75,-8.7,.75),(-.80,0,-.42),fs=30) if SK else std((.3,-17.0,2.4),(-.15,0,-.35),fs=30)
from scipy.interpolate import CubicSpline
S_=lambda k:((O[k][0]-C0)*K,O[k][1]); LV,LF=S_('liv'); DV,DF=S_('duo'); SV,SF=S_('sto'); PV,PF=S_('spl')
lg=see('livg',(.56,.17,.11),.13 if SK else .42,rough=.3,coat=.6); L_=obj(LV,LF,lg); obj(DV,DF,see('duog',(.90,.60,.48),.45,rough=.25,coat=.6))
if not SK: obj(SV,SF,F_('sto',(.84,.46,.40),bump=.4,nscale=2.2,coat=.45,mottled=.2)); obj(PV,PF,F_('spl',(.40,.12,.20),bump=.25,coat=.4))
de=DV[(DV[:,2]<np.median(DV[:,2]))]; de=de[de[:,0]>np.percentile(de[:,0],97)].mean(0); jj=CubicSpline([0,.3,.6,1],np.vstack([de+A_([-.10,0,0]),de+A_([.55,.35,-.55]),de+A_([-.1,.9,-1.7]),de+A_([4.,1.5,-3.6])]))(np.linspace(0,1,200)); inst(tubedr(jj,.27+.015*np.sin(np.linspace(0,60,200)),F_('jej',(.86,.58,.48),bump=.3,nscale=2.4,coat=.35),16))
bw=F_('bwall',(.42,.13,.12),rough=.75,bump=.25,nscale=1.2,mottled=.35,coat=0.); a=np.linspace(-1.25,1.25,90)*np.pi/2; w=np.linspace(-1.2,1.2,120)*np.pi/2; Ug,Wg=np.meshgrid(a,w,indexing='ij'); obj(np.stack([6.6*np.sin(Ug),-1.2+5.2*np.cos(Ug)*np.cos(Wg*.75),-1.0+10.5*np.sin(Wg*.8)],-1).reshape(-1,3),grid(90,120),bw)
dc=DV[:,0].min(); PAP=A_([DV[:,0].min()+.62,DV[:,1].mean()-.05,np.percentile(DV[:,2],42)])   # where the duct opens
HIL=A_([-.55,.05,1.55]); CY=A_([-.72,.08,.55]); CB=CubicSpline([0,.35,.72,1],np.vstack([HIL,CY,(CY+PAP)/2+A_([.10,.15,0]),PAP]))(np.linspace(0,1,160)); gm=F_('duct',(.36,.50,.18),rough=.3,coat=.6,bump=.12)
# bile tree: branches from the hilum to points inside the liver
from mathutils.bvhtree import BVHTree
T_=LF if LF.shape[1]==3 else np.vstack([LF[:,[0,1,2]],LF[:,[0,2,3]]]); bv=BVHTree.FromPolygons([tuple(p) for p in LV],[tuple(int(i) for i in t) for t in T_])
def inside(p,mar=.16):
    n=0; o=Vector(p); d=Vector((.013,1,.017)).normalized()
    for _ in range(12):
        h=bv.ray_cast(o,d)
        if h[0] is None: break
        n+=1; o=h[0]+d*1e-4
    q=bv.find_nearest(Vector(p)); return n%2==1 and q[3]>mar
PT=[]; lo,hi=LV.min(0),LV.max(0)
for _ in range(9000):
    p=A_([r.uniform(lo[i],hi[i]) for i in range(3)])
    if len(PT)<46 and inside(p) and all(np.linalg.norm(p-q)>.62 for q in PT): PT.append(p)
PT=A_(PT); TREE=[(None,HIL,.075)]; o_=np.argsort(np.linalg.norm(PT-HIL,axis=1)); node=[HIL]; par=[-1]; 
for i in o_:   # each point joins the nearest earlier one: a natural tree
    d=np.linalg.norm(A_(node)-PT[i],axis=1)+.45*np.linalg.norm(A_(node)-HIL,axis=1); par.append(int(np.argmin(d))); node.append(PT[i])
ch=np.ones(len(node)); 
for i in range(len(node)-1,0,-1): ch[par[i]]+=ch[i]
BR=[]; TB=[]
for i in range(1,len(node)):
    p,q=node[par[i]],node[i]; g=node[par[par[i]]] if par[i]>0 else p-(q-p)*.3; t=np.linspace(0,1,14)[:,None]; c=p+(q-p)*.35+(p-g)*.22; P=(1-t)**2*p+2*t*(1-t)*c+t*t*q; ra=lambda k:.016+.0125*ch[k]**.62; TB.append(inst(tubedr(P,np.linspace(ra(i)*1.15,ra(i)*.85,14),gm,9))); BR.append(P)
def road(i):   # from a leaf down to the hilum
    P=[]
    while i>0: P.append(BR[i-1][::-1]); i=par[i]
    return np.vstack(P)
leaf=[i for i in range(1,len(node)) if i not in par]
# gallbladder
G0=A_([-1.50,-1.12,-1.12]); G1=CY+A_([-.30,-.50,-.18]); t=np.linspace(0,1,60); gp=G0+(G1-G0)*t[:,None]+A_([.10,-.05,0])*np.sin(np.pi*t)[:,None]; gr=.046+.40*np.where(t<.33,np.sqrt(np.clip(1-((t-.33)/.33)**2,0,1)),(1-np.clip((t-.33)/.62,0,1))**1.25); gm2=see('gbg',(.40,.54,.24),.40 if SK else .62,rough=.2,coat=.8); GB=obj(np.zeros((60*25,3)),grid(60,25),gm2); aN=np.arange(25)/24*2*np.pi; Tn=np.gradient(gp,axis=0); Tn/=np.linalg.norm(Tn,axis=1)[:,None]; N1=np.cross(Tn,[0,1,0.]); N1/=np.linalg.norm(N1,axis=1)[:,None]; N2=np.cross(Tn,N1); ring=np.cos(aN)[None,:,None]*N1[:,None]+np.sin(aN)[None,:,None]*N2[:,None]
cyd=CubicSpline([0,.5,1],np.vstack([gp[-1],(gp[-1]+CY)/2+A_([.02,-.06,.10]),CY]))(np.linspace(0,1,30)); inst(tubedr(cyd,.052+.012*np.sin(np.linspace(0,28,30)),see('cysd',(.40,.54,.24),.6,rough=.2,coat=.8),12))
def gall(k): setv(GB,(gp[:,None]+(gr*k)[:,None,None]*ring).reshape(-1,3))
gall(np.ones(60)); CBO=obj(np.zeros((160*21,3)),grid(160,21),see('cbd',(.40,.54,.24),.45,rough=.2,coat=.8) if SK else gm); Tc=np.gradient(CB,axis=0); Tc/=np.linalg.norm(Tc,axis=1)[:,None]; M1=np.cross(Tc,[0,1,0.]); M1/=np.linalg.norm(M1,axis=1)[:,None]; M2=np.cross(Tc,M1); a2=np.arange(21)/20*2*np.pi; rin2=np.cos(a2)[None,:,None]*M1[:,None]+np.sin(a2)[None,:,None]*M2[:,None]
def cbd(R): setv(CBO,(CB[:,None]+R[:,None,None]*rin2).reshape(-1,3))
cbd(np.full(160,.085))
pm=F_('panc',(.88,.66,.36),bump=.6,nscale=5,coat=.3,mottled=.25); PC=CubicSpline([0,.25,.6,1],np.vstack([PAP+A_([.22,.35,-.05]),[.15,.62,-.45],[1.3,.90,.05],[2.55,1.05,.45]]))(np.linspace(0,1,260)); u=np.linspace(0,1,260); inst(tubedr(PC,(.40*(1-u)**.6*1.0+.17)*np.sqrt(np.clip(1-(2*u-1)**12,0,1))*(1+.10*np.sin(u*95)+.06*np.sin(u*57)),pm,20)); inst(tubedr(PC+A_([0,-.30,0])*(1-u)[:,None],.030+0*u,F_('pd',(.94,.86,.70),coat=.5),8))
if not SK:   # big vein behind, proteins going up
    vc=CubicSpline([0,.5,1],A_([[.55,1.2,-16.],[.35,.95,.2],[.15,.95,8.5]]))(np.linspace(0,1,80)); inst(tubedr(vc,.42+0*vc[:,0],see('ivc',(.34,.30,.56),.55,rough=.3,coat=.5),18)); al=ball(glow('prt',(.60,.80,1.),.35),2); AL=[(inst(al),road(leaf[i%len(leaf)]),r.uniform(),r.normal(0,1,3)) for i in range(66)]
gd=ball(glow('bi',(.62,.84,.16),.45),2); full=[np.vstack([road(i),CB]) for i in leaf]; BI=[(inst(gd),full[i%len(full)],r.uniform()) for i in range(60 if not SK else 60)]
stm=F_('stoneb',(.035,.030,.022),rough=.45,bump=.7,nscale=5,coat=.35,mottled=.3)
SP=[(.13,.14,-.10,.135),(.22,-.16,-.02,.125),(.27,.12,.02,.12),(.36,-.07,-.14,.11),(.20,.0,-.22,.10),(.42,.10,.0,.10),(.12,-.12,-.16,.11)] if SK else [(.18,.12,-.08,.12),(.30,-.10,-.02,.11)]; ST=[inst(ball(stm,4,b=.10,fr=2.6,seed=i),s=q[3]) for i,q in enumerate(SP)]; MS=inst(ball(stm,4,b=.09,fr=2.4,seed=21))
def frame(f):
    if not SK:
        gall(np.ones(60)*(1+.03*math.sin(2*np.pi*f/60))); MS.hide_render=True
        for o,q in zip(ST,SP): i=int(q[0]*59); put(o,gp[i]+N1[i]*q[1]+N2[i]*q[2])
        for o,P,u_ in BI: k=(u_+f/120.)%1; p=at(P,k); put(o,p+A_([0,-.06,0]),s=.048*min(1,12*k,12*(1-k))+1e-3)
        for o,P,u_,n in AL: k=(u_+f/120.)%1; q=P[0]; p=(1-k)**2*q+2*k*(1-k)*A_([.3,.5,1.7])+k*k*A_([.18,.75,4.6]); p=p+.05*n*(1-k); put(o,p,s=.046*min(1,12*k,10*(1-k))+1e-3)
        return
    sq=ss(f,6,40); back=ss(f,150,236); infl=ss(f,58,108)*(1-.55*ss(f,140,200)); go=ss(f,108,109)*.02+.98*ss(f,120,152); sw=1+.10*infl-.10*sq*(1-ss(f,60,90)); K_=np.ones(60)*sw; pr=np.where(t>.55,1+.35*back,1); gall(K_*pr); ramp(gm2,mixc((.40,.54,.24),(.66,.20,.14),infl)); gm2.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=.30+.14*infl
    v_=np.linspace(0,1,160); xs=float(.35+.58*max(0,(go-.02)/.98)); lead=go>0; cbd(.085+.115*back*(1-sm((v_-.90)/.05))+.050*np.exp(-((v_-xs)/.05)**2)*(1 if go>.02 else 0)); wk=1+.9*back
    for b in TB: b.scale=(1,1,1)
    ramp(gm,mixc((.36,.50,.18),(.52,.62,.08),back)); ramp(lg,mixc((.56,.17,.11),(.52,.36,.08),back)); 
    for o,q in zip(ST,SP): i=int((q[0]+.03*sq)*59); put(o,gp[i]+(N1[i]*q[1]+N2[i]*q[2])*(1-.12*sq)+.008*A_([math.sin(f*.2+q[0]*30),0,math.cos(f*.17+q[1]*30)]),(q[0]*9,.1*math.sin(f*.1),0))
    n=.46+.44*sq; i=int(n*59); p0=gp[i]*(1-(n*59)%1)+gp[min(i+1,59)]*((n*59)%1); p1=at(CB,xs); g=ss(f,108,120); p=(at(cyd,min(.999,g*1.0)) if go>0 else p0); p=p1 if g>=1 else p; put(MS,p,(f*.02*(1-go),.8*go,0),s=.115)
    for o,P,u_ in BI:
        k0=(u_+min(f,150)/120.+.25*ss(f,150,185))%1; nC=160/len(P); stopk=1-nC*(1-.86); k=min(k0,stopk-.12*u_*back) if f>=140 else k0; vis=1 if k0<stopk or f>=140 else 1; q=at(P,k); put(o,q+A_([0,-.05,0]),s=.040*min(1,12*k,12*(1-k))+1e-3)
