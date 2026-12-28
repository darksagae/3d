# a bile duct in the liver. MODE=fas: Fasciola eats through the liver (0-86), enters the duct (86-120), stays; the duct thickens and the bile stops (120-219)
# MODE=clo: small Clonorchis in the duct (0-90), the lining becomes uneven, then cancer (90-199)
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','fas'); FA=MD=='fas'; r=R3(9); xs=np.linspace(-4.4,4.4,480); zs=np.linspace(-7.2,5.6,640); X,Z=np.meshgrid(xs,zs,indexing='ij'); P2=np.column_stack([X.ravel(),Z.ravel()]); from scipy.spatial import cKDTree
cz=lambda x:-.55+.10*np.sin(np.asarray(x)*.7+.4); R0=1.15 if FA else 1.0; WL=.10
q=[]
for i,x in enumerate(np.arange(-5,5,.46)):
    for z in np.arange(-8,6.4,.50): q.append((x+r.normal(0,.045),z+.25*(i%2)+r.normal(0,.045)))
q=A_(q); kd=cKDTree(q); dd,ii=kd.query(P2,k=2); edge=dd[:,1]-dd[:,0]; rid=ii[:,0]; C0=np.tile(A_([.70,.36,.27]),(len(P2),1))*(1+.09*r.normal(0,1,len(q))[rid]+.07*nz(P2,7,3))[:,None]; C0=paint(C0,edge<.045,(.46,.17,.14)); sx=np.abs(((P2[:,0]+5+.23)/(.46*3))%1-.5)>.462; C0=paint(C0,sx*1.,(.62,.10,.09)); C0=paint(C0,dd[:,0]<.115,(.36,.14,.30)); Y0=-1.0-.06*np.sqrt(np.clip(edge/.3,0,1)); G=grid(480,640); SM_=vmat('lvm',rough=.40,bump=.20,ns=9,coat=.40,mott=.06)
va=np.abs(P2[:,1]-cz(P2[:,0]))-R0; hole=va<-.03; FC=cmesh('lv',np.column_stack([P2[:,0],Y0,P2[:,1]]),G[~hole[G].any(1)],C0,SM_)
# the duct: a trough lined with columnar cells
ux=np.linspace(-5,5,420); ua=np.linspace(0,np.pi,96); UX,UA=np.meshgrid(ux,ua,indexing='ij'); qd=np.column_stack([UX.ravel(),UA.ravel()]); cell=(np.maximum(np.abs(((UX*5.2)%1)-.5),np.abs(((UA*6.3+.5*(np.floor(UX*5.2)%2))%1)-.5))).ravel(); CD=np.tile(A_([.86,.66,.44]),(len(qd),1))*(1+.06*nz(qd,4,3))[:,None]; CD=paint(CD,cell>.44,(.60,.38,.24)); hx=np.hypot((((UX*5.2)%1)-.5).ravel(),(((UA*6.3+.5*(np.floor(UX*5.2)%2))%1)-.5).ravel()); CD=paint(CD,hx<.17,(.42,.20,.30)); DU=cmesh('duct',np.zeros((len(qd),3)),grid(420,96),CD,vmat('dum',rough=.28,bump=.2,ns=9,coat=.6,mott=.05))
def ductv(R,bmp=0): return np.stack([UX,-1.0+R*np.sin(UA)*1.1,cz(UX)+R*np.cos(UA)],-1).reshape(-1,3)
bilem=see('bilf',(.72,.62,.06),.34,rough=.06,coat=1.); bb=ball(F_('bdr',(.66,.56,.06),rough=.15,bump=.05,coat=.9),2,(1.2,1,1)); BD=[(inst(bb),r.uniform(),r.uniform(0,np.pi),r.uniform()**.5,r.uniform(.035,.09)) for _ in range(210)]
n=90; t=np.linspace(0,1,n); WM_=vmat('flk',rough=.30,bump=.20,ns=12,coat=.55,mott=.08); em=eggmesh(.13,.075,'none' if False else 'end',2)
def egm(): v,f=ico(3); return data(v*A_([.13,.075,.075]),f,F_('fegg',(.72,.50,.16),rough=.25,coat=.7))
EGm=egm(); EGG=[(inst(EGm),r.uniform(),r.normal(0,1,3)) for _ in range(46)]
if FA:
    FL=[]
    for k in range(2): FL.append(cmesh(f'fl{k}',np.zeros((n*66,3)),grid(n,66),leafc(n),WM_))
    ROAD=sp([(-3.9,6.2),(-2.6,4.3),(-1.0,3.55),(.55,2.75),(1.35,1.6),(.85,.55),(-.35,-.35),(-1.4,-.52)],400); RL=np.r_[0,np.cumsum(np.linalg.norm(np.diff(ROAD,axis=0),axis=1))]
    INF=[(eos(.17,k%5+2),r.uniform(),r.normal(0,1,3)) for k in range(26)]
else:
    FL=[cmesh(f'cl{k}',np.zeros((n*66,3)),grid(n,66),leafc(n,body=(.70,.40,.22),gut=(.34,.14,.08)),WM_) for k in range(5)]
    tv,tf=ico(5); TUM=[]
    for k,(x,s,t0) in enumerate(((.7,1.0,118),(1.75,.72,132),(-.25,.62,140))):
        c=np.tile(A_([.84,.58,.50]),(len(tv),1))*(1+.16*nz(tv,3.2,4+k)+.10*nz(tv,8,5))[:,None]; c=paint(c,np.clip(nz(tv,4,8+k)-.7,0,1),(.50,.06,.05)); TUM.append((cmesh(f'tm{k}',tv*(1+.17*nz(tv,3.0,4+k)+.06*nz(tv,8,5))[:,None],tf,c,vmat('tumm',rough=.35,bump=.4,ns=8,coat=.5,mott=.12)),x,s,t0))
    TC=[]; tb_=ball(F_('tcl',(.70,.36,.44),bump=.3,coat=.3),3,b=.08,fr=2); tn=ball(F_('tcn',(.32,.10,.30)),2)
    for k in range(80): o=inst(tb_); inst(tn,(.12,-.72,.05),s=(.62,.45,.62),par=o); TC.append((o,r.normal(.75,.75),r.uniform(),r.uniform(.10,.17)))
view=std((2.0,-13.6,2.4),(0,0,-.60),fs=4.5,lens=44)
def frame(f):
    c=C0.copy(); y=Y0.copy(); th=ss(f,122,205) if FA else ss(f,60,150); R=R0*(1+(.18 if FA else .12)*th); w=.12+(.62 if FA else .5)*th*(1+.18*np.sin(P2[:,0]*2.3)); v_=va-(R-R0)*0; cu=(1-sm((va-w)/.09)); c=paint(c,cu,mix((.92,.84,.76),(.78,.64,.56),.5+.5*np.sin(va*36+np.sin(P2[:,0]*3)))); y=y-.04*cu*th
    sg=th; Rr=R0*np.ones(UX.shape); Rr=Rr-(.16*sg*np.abs(np.sin(UX*3.1+2*np.sin(UA*2)))*(.5+.5*np.sin(UA*3+UX))) ; setv(DU,ductv(Rr)); cd=CD.copy()
    if FA: cd=paint(cd,ss(f,100,150)*.45*np.clip(.5+.5*nz(qd,2.4,7),0,1),(.78,.20,.14))
    else: cd=paint(cd,ss(f,70,120)*np.exp(-((qd[:,0]-.75)/1.5)**4)*np.clip(.35+.6*nz(qd,2.6,7),0,1)*.8,(.60,.16,.24))
    setc(DU,cd); DU.data.update()
    if FA:
        d=np.interp(f,[0,86,122,150,219],[1.35,RL[-1]-2.3,RL[-1]-.35,RL[-1],RL[-1]]); L=1.15+.75*ss(f,90,170); s=np.maximum(d-L*t,0); Q=np.column_stack([np.interp(s,RL,ROAD[:,0]),0*t-1.22,np.interp(s,RL,ROAD[:,1])]); ind=ss(d-L*.4,RL[-1]-2.6,RL[-1]-1.6); Q[:,2]+=.07*np.sin(t*6-f*.16)*(.4+t*.6); Q[:,1]-=.12*ind; setv(FL[0],leafv(Q,(.15,-1,.10),(.30+.28*ss(f,90,170)),.075,rip=.16,ph=-f*.3,cone=1.))
        u=ss(f,128,176); Q2=np.column_stack([1.1+4.6*(1-u)+1.75*t,0*t-1.10,cz(1.1+1.75*t)-.34+.08*np.sin(t*6-f*.14+2)]); setv(FL[1],leafv(Q2,(-.1,-1,.35),.50,.075,rip=.16,ph=-f*.27+2,cone=1.)); FL[1].hide_render=u<=0
        tr=ROAD[RL<=d]; k=cKDTree(tr[::3]); dt,jt=k.query(P2); age=(d-RL[::3][np.minimum(jt,len(tr[::3])-1)]); nw=(.32+.07*np.sin(jt*.9))*(1-.55*np.clip(age/7.,0,1)); m=(1-sm((dt-nw)/.10))*(va>.05); y=y+.36*m*(1-.8*np.clip(age/6.,0,1)); c=paint(c,m,mix((.42,.03,.03),(.62,.40,.30),np.clip(age/6.,0,1))); c=paint(c,(1-sm((dt-nw-.05)/.35))*(1-m)*(va>.05)*.45,(.60,.10,.08))
        for C,q_,v in INF: i=int(q_*len(ROAD)*.8); t0=np.interp(RL[i],[1.35,RL[-1]-2.3],[0,86])+14; g=ss(f,t0,t0+26); o_=A_([ROAD[i,0]+.34*np.sign(v[0])+.10*v[0],-1.14,ROAD[i,1]+.22*v[2]]); C.at(o_+A_([1.2*(1-g)*np.sign(v[0]),-.2*(1-g),0]),(0,v[1]*3+.1*math.sin(f*.1),0),max(g,1e-3)); hide(C.e,g<=.01 or abs(o_[2]-float(cz(o_[0])))<R0+.2)
    else:
        for k,o in enumerate(FL): x0=(-3.6,-2.4,-1.25,2.3,3.4)[k]; zz=(-.35,.30,-.22,.36,-.30)[k]; Q=np.column_stack([x0+.95*t+.10*np.sin(f*.05+k),0*t-1.0+(.25,.5,.1,.5,.2)[k],cz(x0+t)+zz+.10*np.sin(t*5-f*.13+k*2)]); setv(o,leafv(Q,(.1*k-.2,-1,.2),.17,.045,rip=.12,ph=-f*.25+k))
        for o,x,s,t0 in TUM: g=ss(f,t0,192); put(o,(x,-.55,float(cz(x))-.80*R0+.30*g),s=(max(.02,.85*s*g),max(.02,.62*s*g),max(.02,.80*s*g)),hide=g<=.02)
        for o,x,q_,s in TC: g=ss(f,140+44*q_,152+44*q_); put(o,(x,-1.13,float(cz(x))-R0-.10-1.5*q_*(1-.35*abs(x-.75))),(0,x*5,0),max(s*g,1e-3),hide=g<=0)
        c=paint(c,np.exp(-((P2[:,0]-.75)/1.5)**2)*(va<1.4*ss(f,134,195))*(P2[:,1]<cz(P2[:,0]))*ss(f,134,190)*.7,(.70,.34,.36))
    setv(FC,np.column_stack([P2[:,0],y,P2[:,1]])); setc(FC,c); FC.data.update()
    fl=(1-.93*ss(f,130,190)); adv=f if f<130 else 130+(f-130)*(1-.93*ss(f,130,190)*.75); 
    if not FA: adv=f if f<130 else 130+(f-130)*(1-.7*ss(f,130,195))
    for o,q_,a,w,s in BD: x=-5+10*((q_+adv/130.)%1); rr_=R0*.80*w; put(o,(x,-.92+rr_*math.sin(a)*.9,float(cz(x))+rr_*math.cos(a)),(q_*6+f*.03,0,0),s)
    for o,q_,v in EGG: x=-5+10*((q_+adv/150.)%1); put(o,(x,-1.0-.1*abs(v[1]),float(cz(x))+.62*R0*np.clip(v[2]*.7,-1,1)),(f*.03+v[0],v[1],v[2]),hide=(FA and f<150+40*q_) or not FA and q_>.55)
    view()
