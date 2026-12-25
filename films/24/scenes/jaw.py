# a boy of five, see-through head: lumps grow in the jaws, first below on one side, then above and on the other side; they push the teeth and the cheek. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(3); ROOTJ=empty((0,-1.17,14.80)); ROOTJ.scale=(.168,)*3
bn=F_('bone',(.86,.78,.62),rough=.55,bump=.45,nscale=5,mottled=.18,coat=.12); gum=F_('gum',(.74,.34,.32),bump=.25,nscale=5,coat=.5); en=F_('enamel',(.93,.90,.80),rough=.18,bump=.05,mottled=.06,coat=.7); tm_=F_('tum',(.66,.36,.42),bump=.55,nscale=3.2,mottled=.35,coat=.35); vs=F_('vs',(.62,.06,.08),coat=.5)
def arch(t,w=2.35,d=2.9): a=(t-.5)*np.pi*1.06; return np.column_stack([w*np.sin(a),-d*np.cos(a)+1.3,0*t])   # horseshoe, open to the back
def sweep(P,prof,m,up=A_([0,0,1])):   # profile (outwards, up) along a path
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; O=np.cross(T,up); O/=np.linalg.norm(O,axis=1)[:,None]; n,k=len(P),prof.shape[1]; V=P[:,None]+prof[:,:,0:1]*O[:,None]+prof[:,:,1:2]*up; V=np.vstack([V.reshape(-1,3),V[0].mean(0)[None],V[-1].mean(0)[None]]); F=grid(n,k); cap=[[n*k,i,i+1,i+1] for i in range(k-1)]+[[n*k+1,(n-1)*k+i+1,(n-1)*k+i,(n-1)*k+i] for i in range(k-1)]; return obj(V,F,m)
def oval(n,rx,rz,k=36,p=.75): a=np.linspace(0,2*np.pi,k); c,s=np.cos(a),np.sin(a); return np.stack([np.stack([rx[i]*np.sign(c)*np.abs(c)**p,rz[i]*np.sign(s)*np.abs(s)**p],-1) for i in range(n)])
LOW=empty(); t=np.linspace(0,1,120); P=arch(t); P[:,2]=-1.72-.04*np.cos((t-.5)*np.pi*2); n=120; chin=np.exp(-((t-.5)/.10)**2); o=sweep(P,oval(n,.40+.10*chin,.74+.10*chin,p=.88),bn); o.parent=LOW
for sg in (0,1):   # ramus with the two processes
    q=P[0 if sg==0 else -1]; s=np.linspace(0,1,50); R=np.column_stack([q[0]*(1+.05*s),q[1]+.15+.75*s,q[2]-.25+3.0*s]); w=.82-.26*np.sin(np.pi*s); a=np.linspace(0,2*np.pi,30); V=np.stack([np.column_stack([R[i,0]+.21*np.cos(a),R[i,1]+w[i]*np.sin(a),np.full(30,R[i,2])]) for i in range(50)]).reshape(-1,3); obj(np.vstack([V,[R[-1]+A_([0,0,.1])]]),np.vstack([grid(50,30),[[49*30+i,49*30+i+1,1500,1500] for i in range(29)]]),bn).parent=LOW
    for dy,h in ((-.48,.55),(.52,.48)): inst(ball(bn,3,(.24,.34,h),b=.05),(R[-1,0],R[-1,1]+dy,R[-1,2]+.10),par=LOW)
UPP=empty(); Pu=arch(t,2.25,2.75); Pu[:,2]=1.42; o=sweep(Pu,oval(n,.42+.10*np.abs(np.sin((t-.5)*np.pi)),.86-.18*np.abs(np.sin((t-.5)*np.pi)),p=.9),bn); o.parent=UPP
pv,pf=ico(5); inst(data(np.column_stack([pv[:,0]*2.05,pv[:,1]*2.35,np.abs(pv[:,2])*1.0-.05])*(1+.012*nz(pv,6,2))[:,None],pf,F_('pal',(.78,.42,.38),bump=.35,nscale=7,coat=.4)),(0,1.0,.75),par=UPP)
for s_,PP,z0 in ((LOW,P,-1.03),(UPP,Pu,.66)): Q=PP.copy(); Q[:,2]=z0; o=sweep(Q[6:-6],oval(108,np.full(108,.37),np.full(108,.17),p=1.),gum); o.parent=s_
W=[.44,.38,.42,.52,.60]; v,f_=ico(4)
def tooth(w,mol,up): 
    s=np.sign(v)*np.abs(v)**.62; s=s/np.abs(s).max(0); V=s*A_([w*.47,(.30 if mol else .19),.33 if mol else .38]); V[:,0]*=1-.10*(V[:,2]*(-1 if up else 1)<0); 
    if mol: V[:,2]+=(.05*np.cos(V[:,0]/w*4*np.pi)*np.cos(V[:,1]*9))*((V[:,2]*(1 if not up else -1))>.1)
    return data(V,f_,en)
TE=[]; 
for up,PP,par in ((0,P,LOW),(1,Pu,UPP)):
    L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(PP,axis=0),axis=1))]
    for sg in (-1,1):
        d=0
        for i,w in enumerate(W): sx=L[-1]/2+sg*(d+w/2); d+=w+.025; p=A_([np.interp(sx,L,PP[:,k]) for k in range(3)]); q=A_([np.interp(sx+.05,L,PP[:,k]) for k in range(3)])-p; TE.append((inst(tooth(w,i>2,up),par=par),A_([p[0],p[1],.40 if up else -.76]),math.atan2(q[1],q[0]),i,sg,up,r.uniform(-1,1,3)))
def lump(seed,s): V=v5*A_(s)*(1+.10*nz(v5,2.0,seed)+.05*nz(v5,5,seed+1))[:,None]; return V
v5,f5=ico(5); TU=[]
for sg in (-1,1):
    for up,(x,y,z),s in ((0,(2.05,-.75,-1.75),(1.12,1.22,1.05)),(1,(1.95,-.85,1.75),(1.08,1.15,1.10))): V=lump(3+up*4+sg,s); o=obj(V,f5,tm_); T_=cKDTree(V); ves=[]
    # vessels on each lump
    for up,(x,y,z),s,k in ((0,(2.05,-.75,-1.75),(1.12,1.22,1.05),.86 if sg<0 else 1.),(1,(1.95,-.85,1.75),(1.08,1.15,1.10),1. if sg<0 else .80)):
        V=lump(3+up*4+sg,s); e=empty(); o=obj(V,f5,tm_); o.parent=e; T_=cKDTree(V)
        for j in range(9):
            p=[V[r.integers(len(V))]]; d=r.normal(0,1,3)
            for _ in range(22): d=d*.85+r.normal(0,.4,3); d/=np.linalg.norm(d); p.append(V[T_.query(p[-1]+d*.10)[1]])
            p=A_(p); p=np.apply_along_axis(lambda c:np.convolve(np.r_[[c[0]]*2,c,[c[-1]]*2],np.ones(5)/5,'valid'),0,p); tube(p*1.012,.018,vs,6,e)
        e.parent=ROOTJ; TU.append((e,A_([sg*x,y,z]),(1.55 if sg<0 else .75)*(1. if up==0 else .80),up,sg,(j,))); 
for o in [o for o in bpy.data.objects if o.type=='MESH' and o.parent is None and len(o.data.vertices)==len(v5) and o.data.materials and o.data.materials[0]==tm_]: bpy.data.objects.remove(o)
LOW.parent=ROOTJ; UPP.parent=ROOTJ
SKC=A_([.23,.105,.058])
def headfn(P):   # after agent 9, films/67/scenes/throat.py, changed to a child: large skull, small face, round cheeks, thin neck
    S=smin; Q=np.abs(P*[1,0,0])+P*[0,1,1]; d=_ell(P,(0,-.80,15.92),(.90,1.08,.92)); d=S(d,_ell(P,(0,-1.20,15.05),(.60,.60,.66)),.26); d=S(d,_ell(Q,(.36,-1.36,15.02),(.28,.28,.28)),.18); d=S(d,_ell(P,(0,-1.78,15.18),(.105,.12,.085)),.10); d=S(d,_cap(P,(0,-1.70,15.45),(0,-1.80,15.22),.05,.07),.10)
    d=S(d,_cap(Q,(.44,-.78,14.72),(.06,-1.50,14.44),.15,.16),.18); d=S(d,_ell(P,(0,-1.60,14.46),(.20,.17,.15)),.12); d=S(d,_ell(P,(0,-1.76,14.90),(.20,.10,.06)),.05); d=S(d,_ell(P,(0,-1.73,14.74),(.18,.10,.06)),.05); d=np.maximum(d,-_ell(P,(0,-1.84,14.82),(.19,.12,.012))); d=S(d,_ell(Q,(.90,-.72,15.32),(.07,.19,.28)),.05); d=np.maximum(d,-_ell(Q,(.31,-1.72,15.46),(.15,.13,.08)))
    d=S(d,_cap(P,(0,-.62,14.6),(0,-.58,13.7),.42,.47),.22); d=S(d,_cap(Q,(0,-.58,13.65),(1.30,-.52,13.15),.46,.40),.32); d=S(d,_cap(Q,(1.28,-.52,13.15),(1.55,-.52,11.0),.40,.32),.2); return S(d,_ell(P,(0,-.72,11.8),(1.12,.72,1.8)),.4)
HV,HF=sdfmesh(headfn,[-2.2,-2.1,11.4],[2.2,.6,17.1],.04); hm=vmat('hsk',rough=.42,bump=.2,ns=9,coat=.15,mott=.06); hm.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=.33; hc=np.tile(SKC*1.3,(len(HV),1))*(1+.07*nz(HV,4,4))[:,None]; hr=HV[:,2]>16.10+.55*np.clip(-HV[:,1]-.9,-1.6,1.); hc[hr]*=.25; HD=cmesh('head',HV,HF,hc,hm)
lid=vmat('lidm',rough=.42,bump=.1,ns=9,coat=.15,mott=.05); lv,lf=ico(4)
for g in (1,-1):   # closed eyes, lashes, brows
    cmesh('lid%d'%g,lv*A_([.150,.10,.085])+A_([g*.31,-1.615,15.46]),lf,np.tile(SKC*1.25,(len(lv),1)),lid); q=np.linspace(-1,1,24); tube(np.column_stack([g*.31+.140*q,-1.722+.075*q**2,15.435-.030*(1-q**2)]),.011,F_('brow',(.03,.015,.01),coat=0),6); tube(np.column_stack([g*.32+.17*q,-1.70+.06*q**2,15.67+.035*(1-q**2)]),.017,F_('brow'),6)
q=np.linspace(-1,1,24); tube(np.column_stack([.17*q,-1.835+.10*q**2,14.815+.012*q**2]),.008,F_('brow'),6)
al=HD.data.attributes.new('al','FLOAT','POINT'); al.data.foreach_set('value',np.asarray(.26+.70*np.maximum(sm((HV[:,2]-15.10)/.22),sm((14.25-HV[:,2])/.25)),np.float32)); nt=hm.node_tree; an_=nt.nodes.new('ShaderNodeAttribute'); an_.attribute_name='al'; nt.links.new(an_.outputs['Fac'],nt.nodes['Principled BSDF'].inputs['Alpha'])
world(col=(.24,.18,.18),k=.9,bg=(.030,.013,.016)); cyc.area('k',(-6,-11,20),(0,-1.,14.9),4,1300,(1,.95,.88)); cyc.area('r',(7,5,18),(0,-.5,15),4,1200,(1,.72,.6)); cyc.area('f',(5,-12,11),(0,-1.,14.8),8,520,(.9,.93,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
T00={(0,-1):(8,120),(1,-1):(44,152),(0,1):(66,172),(1,1):(92,190)}
def frame(f):
    a=-.36+.34*math.sin(2*np.pi*f/200.-1.2); kit.look(c_,(7.6*math.sin(a),-1.0-7.6*math.cos(a),15.15),(0,-1.0,14.75)); G=[]; V=HV.copy()
    for e,c,k,up,sg,_ in TU:
        u=ss(f,*T00[(up,sg)]); g=k*u; p=c*A_([.80+.20*u,1,1])+A_([0,.25*(1-u),0]); put(e,p,(0,0,0),s=max(1e-3,g),hide=u<=.01); G.append((up,sg,g))
        w=p*.168+A_([0,-1.17,14.80]); R=1.16*.168*g+.075*min(1,g*4); d=V-w; n=np.linalg.norm(d,axis=1); out=(V[:,0]*sg>-.02)&(n<R+.35); t=np.log1p(np.exp((R-n)/.045))*.045*min(1,g*5); V[out]+=(d[out]/(n[out][:,None]+1e-6)*A_([1,.9,.8]))*t[out][:,None]   # the cheek is pushed out
    setv(HD,V)
    for o,p,an,i,sg,up,q in TE:
        u=max(g for a_,b_,g in G if a_==up and b_==sg); w=max(0,(i-1)/3.)*u; put(o,p+A_([sg*.10*w,-.05*w,(.16 if not up else -.16)*w]),(.28*w*q[0],.42*w*sg*(1 if up else -1)+.2*w*q[1],an+.3*w*q[2]))
