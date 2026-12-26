# front slice through the real brain (slice from film 57). MODE thal 0-119 loop: thalamus and cortex send one beat back and forth | quiet 0-119: the beat fades
# MODE cyst 0-179: tapeworm cysts, one dies, the brain around it swells and begins to fire
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','thal')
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
if MD!='cyst':
    fb=F_('fib',(.96,.86,.66),coat=.3); sg=ball(glow('spk',(1.,.62,.20),2.4),2); FB=[]
    for s in (1,-1):
        for tx,tz in ((9,1619),(27,1613),(43,1600),(53,1583),(52,1566)):
            t=np.linspace(0,1,50); P=_PI([0,.45,1],A_([[s*11,YC-.8,1573],[s*(11+.45*(tx-11)+3),YC-1.,1573+.52*(tz-1573)+4],[s*tx,YC-.8,tz]]))(t); inst(tubedr(W3(P),np.full(50,.030),fb,8)); FB.append((W3(P),[inst(sg) for _ in range(2)]))
    def frame(f):
        k=1. if MD=='thal' else 1-ss(f,30,96); ph=2*np.pi*f/40.; a_=(.5+.5*math.cos(ph))**1.5; b_=(.5-.5*math.cos(ph))**1.5
        glowset((th_*(.25+.75*a_)+gmr*.95*(.10+.90*b_))*k)
        for i,(P,S) in enumerate(FB):
            u=(f%40)/40.; up=u*2 if u<.5 else 2-2*u
            for j,o in enumerate(S): v=np.clip(up-.10*j*(1 if u<.5 else -1),0,1); put(o,P[int(v*49)]+A_([0,-.07,0]),s=.10*k*(1 if j==0 else .7)*(.35+.65*math.sin(np.pi*np.clip(up,.02,.98)))+1e-4,hide=k<.02)
else:
    CY=[(-31,1596,5.2),(37,1605,4.6),(47,1571,5.4),(-49,1569,4.2),(-13,1609,3.6)]; fl=see('cyf',(.70,.80,.84),.30,rough=.15,coat=.7); wl=F_('cyw',(.86,.84,.76),coat=.4); sc_=F_('sco',(.95,.92,.82),coat=.4); dk=F_('cyd',(.16,.12,.15),rough=.6); O=[]; a_=np.linspace(0,2*np.pi,60)
    for i,(x,z,r_) in enumerate(CY): v,f_=ico(4); p=W3((x,YC-.3,z)); O.append(((inst(data(v*A_([1,.22,1]),f_,dk),p),.97),(inst(ball(fl,4,(1,.55,1)),p),1.),(inst(ball(sc_,3,(1,.8,1.25)),p+A_([.35*r_*K,-.30*r_*K-.03,-.3*r_*K])),.26),(inst(tubed(np.column_stack([np.cos(a_),0*a_-.06,np.sin(a_)]),.07,wl,8),p),1.))); [put(o,s=m*r_*K) for o,m in O[-1]]
    D0=CY[2]; dd=np.hypot(PX-D0[0],PZ-D0[1])+2.2*nz(np.column_stack([PX,PZ]),.16,5)
    def frame(f):
        k=ss(f,30,86); q_=paint(c,k*(1-sm((dd-D0[2]*1.25)/3)),(.66,.16,.13)); c0_[:]=paint(q_,.55*k*sm((dd-D0[2]*1.2)/2.5)*(1-sm((dd-(7+13*k))/6)),(.52,.42,.62)); s_=ss(f,92,160); glowset(s_*(.80+.20*math.sin(2*np.pi*f/18.))*np.clip(gmr*1.2+.15,0,1)*(1-sm((dd-(6+30*s_))/8))*sm((dd-D0[2]*1.1)/2)); [put(o,s=m*D0[2]*K*(1-.16*k)) for o,m in O[2]]
