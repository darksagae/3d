# front slice through the real brain inside the skull (slice from film 57). MODE press 0-199: swelling closes grooves and ventricles, the brainstem is pushed down through the hole
# MODE base 0-219: tuberculosis: thick jelly at the base, small strokes, the ventricles swell
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','press')
BR=organ('brain'); C0=A_([0,-92,1572.]); K=1/17.; W3=lambda P:(A_(P,float)-C0)*K
YC=-98.; GY=[(v,f) for k,(v,f) in BR.items() if k not in('wm','cbl','pons','med','mid')]; X,Z,H=capface(GY+[BR['wm']],1,YC,(-68,68),(1520,1634),(620,520)); g=np.any(H[:-1],0); w=H[-1]
from scipy.ndimage import binary_closing,binary_fill_holes,gaussian_filter,distance_transform_edt
al=binary_fill_holes(binary_closing(g|w,iterations=9)); _X,_Z=np.meshgrid(X,Z,indexing='ij'); al=al|(((_X/46)**2+((_Z-1576)/33)**2<1)&(_Z>1550-.10*np.abs(_X))); sul=distance_transform_edt(g&~w)
Xg,Zg=np.meshgrid(X,Z,indexing='ij'); sy=np.abs(Xg); gm_=gaussian_filter((g&~w).astype(float),1.); wt=gaussian_filter(w.astype(float),1.)
el=lambda cx,cz,a,b,t=0:(((sy-cx)*math.cos(t)+(Zg-cz)*math.sin(t))/a)**2+((-(sy-cx)*math.sin(t)+(Zg-cz)*math.cos(t))/b)**2<1
c=np.tile(A_([.93,.84,.76]),(X.size*Z.size,1)); c=paint(c,(gm_*(1-wt)).ravel(),(.76,.50,.46)); c=paint(c,(~(g|w)&al).ravel()*(el(0,1575,47,34).ravel()==0),(.80,.56,.50)); deep=el(9,1571,8,11,.2)|el(24,1571,6.5,12,-.25)|el(13,1590,3.6,6,.5); c=paint(c,deep.ravel(),(.72,.47,.45)); vent=el(5.5,1586,4.8,7,-.7)|el(0,1571,1.4,8); c=paint(c,vent.ravel(),(.13,.09,.13)); cc_=(np.abs(Zg-1596-.012*sy**2)<3.2)&(sy<20); c=paint(c,cc_.ravel(),(.97,.92,.86)); gap=(sy<.8)&(Zg>1599); c=paint(c,gap.ravel(),(.20,.08,.09)); c=c*(1+.03*nz(np.column_stack([Xg.ravel(),Zg.ravel()]),.35,3))[:,None]
G=grid(620,520); G=G[al.ravel()[G].all(1)]; P0=np.column_stack([Xg.ravel(),np.full(Xg.size,YC),Zg.ravel()]); BC=A_([26,1570.]); fc=cmesh('sl',W3(P0),G,c,vmat('slv',rough=.42,bump=.10,ns=5,coat=.35,mott=.06)); cm=F_('ctx',(.80,.52,.46),bump=.14,nscale=3,coat=.4)
for V,F in GY: V,F=clipmesh(V,F,1,YC,1); obj(W3(V),F,cm) if len(F) else None
c=np.clip(c,0,1); mt=fc.data.materials[0]; nt=mt.node_tree; a=nt.nodes.new('ShaderNodeAttribute'); a.attribute_name='g'; P_=nt.nodes['Principled BSDF']; nt.links.new(a.outputs['Color'],P_.inputs['Emission Color']); P_.inputs['Emission Strength'].default_value=1.0; fc.data.color_attributes.new('g','FLOAT_COLOR','POINT')
hot=A_([1.,.20,.03]); th_=gaussian_filter(el(9,1571,8,11,.2).astype(float),2.5).ravel(); gmr=gaussian_filter(((g&~w)&(np.hypot(sy/62,(Zg-1577)/50)>.62)&(Zg>1548)).astype(float),1.5).ravel()
c_=kit.camera(46); world(bg=(.030,.012,.016)); c_.data.dof.use_dof=False; cyc.area('k',(-6,-13,9),(0,0,0),6,2400,(1,.95,.9)); cyc.area('f',(8,-12,-5),(0,0,0),8,900,(.9,.92,1)); cyc.area('r',(5,8,9),(0,0,0),5,1500,(1,.68,.56)); kit.look(c_,(-1.4,-18.6,1.4),(0,0,-.55),(0,0,1))
c0_=c.copy(); PX,PZ=Xg.ravel(),Zg.ravel()
def glowset(G,k=.55): e=np.clip(G,0,1); setc(fc,paint(c0_,e*.75,(.85,.22,.05))); fc.data.color_attributes['g'].data.foreach_set('color',np.column_stack([(e*k)[:,None]*hot,np.ones(len(e))]).astype(np.float32).ravel()); fc.data.update()

# skull: a bony ring round the slice, open below for the brainstem
TBM=MD=='base'; CZ=1583.; m_=al.reshape(X.size,Z.size); th=np.linspace(-np.pi/2+.30,1.5*np.pi-.30,240); R_=[]
for t in th:
    rr=np.linspace(5,110,400); xi=np.round((rr*np.cos(t)-X[0])/(X[1]-X[0])).astype(int); zi=np.round((CZ+rr*np.sin(t)-Z[0])/(Z[1]-Z[0])).astype(int); ok=(xi>=0)&(xi<X.size)&(zi>=0)&(zi<Z.size); v=np.zeros(400,bool); v[ok]=m_[xi[ok],zi[ok]]; R_.append(rr[v].max() if v.any() else 40.)
R_=gaussian_filter(np.maximum(gaussian_filter(A_(R_),3),A_(R_)*.985),4)+4.2; k_=np.linspace(0,1,16); tk=np.interp(np.abs(th-np.pi/2),[0,1.6,2.9],[8.5,7.5,6.]); BNV=np.stack([(R_[:,None]+tk[:,None]*k_[None])*np.cos(th)[:,None],np.full((240,16),YC-1.4),CZ+(R_[:,None]+tk[:,None]*k_[None])*np.sin(th)[:,None]],-1).reshape(-1,3); bc=np.tile(A_([.90,.82,.68]),(len(BNV),1)); sp_=np.exp(-((np.tile(k_,240)-.5)/.24)**4); bc=paint(bc,np.clip(.35+.9*nz(BNV,.22,4),0,1)*sp_*.7,(.60,.24,.18)); bvm=vmat('skl',rough=.5,bump=.2,ns=6,coat=.15,mott=.08); cmesh('skull',W3(BNV),grid(240,16),bc,bvm)
for rr_,fl in ((R_,0),(R_+tk,1)): V=np.stack([np.repeat((rr_*np.cos(th))[:,None],2,1),np.repeat(A_([[YC-1.4,YC+55]]),240,0),np.repeat((CZ+rr_*np.sin(th))[:,None],2,1)],-1).reshape(-1,3); cmesh('skb',W3(V),grid(240,2) if fl else grid(240,2)[:,::-1],np.tile(A_([.84,.74,.60]),(480,1)),bvm)
stm=vmat('stm',rough=.42,bump=.15,ns=4,coat=.4,mott=.08); LOW=[]
for k in ('mid','pons','med','cbl'):
    V_,F_l=BR[k]; V_=A_(V_,float); V_=V_+A_([0,0 if k=='cbl' else 3.,0]); cc=np.tile(A_([.90,.74,.62]) if k!='cbl' else A_([.74,.44,.40])*(1),(len(V_),1))*(1+.05*nz(V_,.2,3))[:,None]
    if k=='cbl': cc=cc*(1+.09*np.sin(V_[:,2]*1.9+.3*np.abs(V_[:,0])))[:,None]
    v_=W3(V_); LOW.append((cmesh('low'+k,v_,F_l,cc,stm),v_))
F0=W3(np.column_stack([PX,np.full(len(PX),YC-.0),PZ])); F0v=A_([v.co[:] for v in fc.data.vertices]); vc=A_([0,1588.]); rd=np.hypot(PX/1.25,PZ-vc[1]); ang=np.arctan2(PZ-CZ,PX); rin=np.interp(np.mod(ang+np.pi/2,2*np.pi)-np.pi/2,th,R_); rel=np.clip(np.hypot(PX,PZ-CZ)/rin,0,1.2)
glm=gaussian_filter(((g&~w)&(np.hypot(sy/62,(Zg-1577)/50)>.62)).astype(float),1.5).ravel()
def warp(a,sw):   # a>0 ventricles grow, a<0 they are squeezed; sw 0..1 the surface moves out to the bone
    e=np.exp(-(rd/24.)**2)*a; dx=PX*e; dz=(PZ-vc[1])*e; k=sw*np.clip(rel,0,1)**4*np.clip(rin-np.hypot(PX,PZ-CZ)-.6,0,5)*.9; dx=dx+np.cos(ang)*k; dz=dz+np.sin(ang)*k-sw*3.0*np.exp(-((PZ-1536)/16.)**2); V=F0v.copy(); V[:,0]+=dx*KK; V[:,2]+=dz*KK; return V
KK=float((W3(A_([[1.,0,0]]))-W3(A_([[0.,0,0]])))[0,0]); q=R3(5)
if TBM:
    jm=F_('jel',(.74,.72,.42),rough=.25,bump=.35,nscale=6,coat=.7); JL=[]
    for i in range(46):
        t=q.uniform(-1,1); p=A_([t*34,YC-1.5-q.uniform(0,2.5),1534-5*abs(t)*1.2+q.normal(0,3.2)-(4 if abs(t)<.3 else 0)]); JL.append((inst(ball(jm,3,(1.25,.7,.85),b=.14,fr=3,seed=i)),W3(p[None])[0],q.uniform(3.4,7.2)*KK,20+60*(abs(t))+q.uniform(0,20)))
    INF=[(-24,1572,6.5),(27,1565,5.5),(-31,1557,4.)]
LTOP=max(V[:,2].max() for o,V in LOW)-2*KK
def frame(f):
    if TBM:
        j=ss(f,96,206); s=ss(f,70,150); C=c.copy()
        for x_,z_,r_ in INF: C=paint(C,s*.85*(1-sm((np.hypot(PX-x_,PZ-z_)+1.5*nz(np.column_stack([PX,PZ]),.2,3)-r_)/2.)),(.40,.14,.14))
        C=paint(C,.45*ss(f,30,90)*np.exp(-((PZ-1534)/9.)**2)*(np.abs(PX)<42),(.72,.30,.20)); c0_[:]=C; glowset(0*PX); setv(fc,warp(.95*j,.35*j)); [put(o,p,s=r*max(ss(f,t,t+44),.01),hide=f<t) for o,p,r,t in JL]
    else:
        s=ss(f,30,150); d=ss(f,120,190); c0_[:]=paint(paint(c,.42*s*(glm>.3),(.78,.24,.20)),.35*s*(glm<=.3),(.70,.58,.66)); glowset(0*PX); setv(fc,warp(-.52*s,1.*s))
        for o,V in LOW: W=V.copy(); W[:,2]-=8.5*KK*d*np.clip((LTOP-V[:,2])/(26*KK),0,1); setv(o,W)
    kit.look(c_,(-1.0,-19.6,1.0),(0,0,-.75),(0,0,1))
