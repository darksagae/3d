# he lies on his back: saliva pools, the tongue falls back, little air. Turned on his side (56-104): saliva runs out, the tongue falls forward, he breathes. 0-219
exec(open(HERE+'/lib.py').read()); C0=A_([0,-95,1385.]); K=1/52.; W3=lambda P:(A_(P,float)-C0)*K; BR=organ('brain'); LU=organ('lungs'); E=empty(); q=R3(3)
def add(o): o.parent=E; return o
bm=vmat('brv',rough=.40,bump=.16,ns=3,coat=.4,mott=.10); LG=[]
for k,(V,F) in BR.items():
    if k=='wm': continue
    st=k in('pons','med','mid'); c=np.tile(A_([.82,.54,.48]) if not st else A_([.90,.72,.58]),(len(V),1))*(1+.05*nz(V,.2,3))[:,None]; add(cmesh(k,W3(V),F,c,bm))
lm=vmat('luv',rough=.45,bump=.25,ns=9,coat=.3,mott=.16); am=F_('air_',(.88,.76,.66),bump=.2,nscale=6)
for k,(V,F) in LU.items():
    if k in('tra','bro'): inst(data(W3(V),F,am),par=E); continue
    LG.append((add(cmesh(k,W3(V),F,np.tile(A_([.84,.52,.48]),(len(V),1))*(1+.10*nz(V,.10,4))[:,None],lm)),W3(V)))
inst(tubedr(W3(_PI([0,.5,1],A_([[0,-76,1482],[0,-68,1440],[0,-58,1370]]))(np.linspace(0,1,40))),6.5*K*np.linspace(1,.92,40),F_('cord',(.90,.76,.62),bump=.1),14),par=E)
# throat and mouth, cut open on the patient's right half so that the inside is seen
TH=A_([[0,-98,1412],[0,-96,1432],[0,-97,1452],[0,-108,1470],[0,-134,1477],[0,-162,1474],[0,-182,1470]]); t_=np.linspace(0,1,70); TP=_PI(np.linspace(0,1,7),TH)(t_); rad=np.interp(t_,[0,.2,.45,.7,1],[9,11,14,16,15]); T_=np.gradient(TP,axis=0); T_/=np.linalg.norm(T_,axis=1)[:,None]; N1=np.cross(T_,[1.,0,0])
g=np.linspace(0,np.pi,34); VV=lambda d:(TP[:,None]+(rad+d)[:,None,None]*(np.cos(g)[None,:,None]*N1[:,None]+np.sin(g)[None,:,None]*A_([1.,0,0])[None,None])).reshape(-1,3); tm=F_('phx',(.82,.40,.38),bump=.25,nscale=4,coat=.5); add(obj(W3(VV(0)),grid(70,34),tm)); add(obj(W3(VV(3)),grid(70,34)[:,::-1],F_('phy',(.80,.52,.46),bump=.2,nscale=4,coat=.3)))
for s_ in (0,-1): a_=TP+(rad)[:,None]*N1*(1 if s_==0 else -1); b_=TP+(rad+3)[:,None]*N1*(1 if s_==0 else -1); add(obj(W3(np.stack([a_,b_],1).reshape(-1,3)),grid(70,2),F_('phz',(.90,.66,.58),coat=.3)))
tg=inst(ball(F_('tng',(.70,.16,.18),bump=.35,nscale=7,coat=.45),4,(.20,.46,.19),b=.04),par=E)
sm_=F_('sal',(.80,.84,.70),rough=.12,coat=.8,mottled=.05); sb=ball(sm_,3); SA=[(inst(sb),q.uniform(),q.normal(0,1,3),q.uniform(.035,.065)) for _ in range(46)]
o2=O2(.040); o2.materials[0]=see('air2',(.66,.86,1.),.45,rough=.15,coat=.6); AI=[(inst(o2),q.uniform(),q.normal(0,1,3),int(q.integers(2))) for _ in range(30)]
c_=kit.camera(46); world(bg=(.030,.012,.016)); c_.data.dof.use_dof=False; cyc.area('k',(-5,-13,9),(0,0,0),6,2300,(1,.95,.9)); cyc.area('f',(8,-13,-3),(0,0,0),8,1100,(.9,.92,1)); cyc.area('r',(4,8,9),(0,0,0),5,1500,(1,.68,.56))
bed=obj(A_([[-14,-30,0],[14,-30,0],[14,12,0],[-14,12,0]]),[[0,1,2,3]],F_('mat_',(.20,.17,.24),rough=.8,bump=.1,coat=0)); BZ=-2.75; bed.location=(0,0,BZ)
base=A_([[0,0,-1],[1,0,0],[0,-1,0]],float)   # columns: where the body's x, y, z go (head to the left, front up)
def rx(a): c,s=math.cos(a),math.sin(a); return A_([[1,0,0],[0,c,-s],[0,s,c]],float)
def body(f): u=ss(f,56,104); R=rx(u*np.pi/2*.84)@base; return R,A_([.05,-.2,-.35*math.sin(np.pi*u)*-1-.35]),u
PTH=W3(TP)
q_=R3(9).uniform(0,1,60)
def frame(f):
    R,T,u=body(f); E.matrix_world=Matrix([[*R[0],T[0]],[*R[1],T[1]],[*R[2],T[2]],[0,0,0,1]]); w_=lambda p:R@A_(p)+T
    z_=ss(f,4,46); kit.look(c_,(-.4-.9*z_,-19.5+8.6*z_,3.0-.3*z_),(-.2-.85*z_,-.2,-.9+.35*z_),(0,0,1))
    put(tg,W3((2,-143+17*(1-u),1467-4*(1-u))),(.35*(1-u),0,0))
    dp=.12*(1-u)+.0; v=max(0.,math.sin(2*np.pi*(f-104)/100.))**1.1*ss(f,104,136) if f>104 else .10*max(0,math.sin(f*.25))
    for o,V in LG: cx=V[:,0].mean()*.35; p0=A_([cx,V[:,1].mean(),V[:,2].max()]); setv(o,p0+(V-p0)*A_([1+.075*v,1+.10*v,1+.085*v]))
    for i,(o,a,n,s_) in enumerate(SA):   # saliva: pooled in the throat, then out through the mouth and down
        k0=int((.18+.26*a)*69); pool=PTH[k0]+A_([.07*n[0]*.7-.08,(rad[k0]*K*(.35+.35*q_[i])),.05*n[2]]); t0=96+58*(1-a)*.8+6*(i%3); e=ss(f,t0,t0+26); k=int(np.clip((.18+.26*a)+(1.02-(.18+.26*a))*e,0,1)*69); lp=PTH[k]*1.0; lo=PTH[k]+A_([-.12*rad[k]*K,.30*rad[k]*K*(1-e),.05*n[2]]); p=w_(pool*(1-ss(f,60,100))+(PTH[k0]+A_([-.12*rad[k0]*K,.30*rad[k0]*K,.05*n[2]]))*ss(f,60,100)) if f<t0 else w_(lo); g_=max(0,f-t0-24)/10.
        zf=p[2]-1.1*g_**2; fl=BZ+.05; put(o,(p[0]-.10*min(g_,3)*abs(n[0]),p[1]-.15*min(g_,2),max(zf,fl)),s=(s_*(1+.9*(zf<fl)),s_*(1+.9*(zf<fl)),s_*(1-.55*(zf<fl))))
    s0=v*1.15
    for i,(o,a,n,sd) in enumerate(AI):   # air waits at the mouth, then flows with the breath
        s=np.clip(s0-.35*a,0,1) if u>.98 else 0; top=PTH[-1]+A_([.34*n[0],-.45-1.3*a,.34*n[2]]); L_=[top,PTH[-1]+A_([.05*n[0],0,.03]),PTH[30],PTH[2],W3((3*n[0],-98,1330)),W3(((40 if sd else -40)+10*n[0],-112,1270+14*n[2]))]; L_=A_(L_); kd=np.r_[0,np.cumsum(np.linalg.norm(np.diff(L_,axis=0),axis=1))]; put(o,w_(_PI(kd/kd[-1],L_)(s))+.03*A_([math.sin(f*.1+i),0,math.cos(f*.09+i)]),(f*.03+i,i,0))
