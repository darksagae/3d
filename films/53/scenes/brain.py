# the real brain at work. MODE wake: quick restless sparks; calm: slow broad waves of deep sleep. Loop 0-119
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','wake'); BR=organ('brain'); C0=A_([0,-92,1572.]); K=1/17.; W3=lambda P:(A_(P,float)-C0)*K; O=[]; q=R3(5)
m=vmat('brv',rough=.40,bump=.16,ns=3,coat=.4,mott=.10); nt=m.node_tree; a=nt.nodes.new('ShaderNodeAttribute'); a.attribute_name='g'; P_=nt.nodes['Principled BSDF']; nt.links.new(a.outputs['Color'],P_.inputs['Emission Color']); P_.inputs['Emission Strength'].default_value=1.7 if MD=='wake' else .8
for k,(V,F) in BR.items():
    if k=='wm': continue
    st=k in('pons','med','mid'); c=np.tile(A_([.82,.54,.48]) if not st else A_([.88,.74,.64]),(len(V),1))*(1+.05*nz(V,.2,3))[:,None]
    if k=='cbl': c=c*A_([.92,.84,.84])*(1+.07*np.sin(V[:,2]*1.9+.3*np.abs(V[:,0])))[:,None]
    o=cmesh(k,W3(V),F,c,m); o.data.color_attributes.new('g','FLOAT_COLOR','POINT'); O.append((o,V,st or k=='cbl'))
cx=np.vstack([V for o,V,s in O if not s]); cx=cx[(cx[:,0]>8)]; T_=cKDTree(cx); SP=[]
for i in range(46): p=cx[q.integers(len(cx))]; SP.append((p,q.uniform(0,120),q.uniform(5,9),q.uniform(.7,1.3)))
warm,cool=A_([1.,.52,.14]),A_([.30,.50,1.])
c_=kit.camera(42); world(bg=(.030,.012,.016)); c_.data.dof.use_dof=False; k_=.55 if MD=='wake' else .42
for n,l,s_,e,c in (('k',(13,-5,12),6,2300,(1,.95,.90)),('f',(15,-13,-2),8,900,(.9,.92,1)),('r',(-9,5,9),5,1500,(1,.68,.56))): cyc.area(n,l,(0,0,0),s_,e*k_,c)
def frame(f):
    w=2*np.pi*f/120; ang=.40*math.sin(w); kit.look(c_,(22.5*math.cos(ang-.12),22.5*math.sin(ang-.12)-1.,2.6),(0,0,-1.1),(0,0,1))
    for o,V,s in O:
        g=np.zeros(len(V))
        if MD=='wake':
            if not s:
                for p,t0,r_,a_ in SP:
                    for sh in (0,60):   # each point fires twice in the loop
                        u=((f-t0-sh)%120)
                        if u<16: d2=((V-p)**2).sum(1); g+=a_*math.sin(np.pi*u/16)*np.exp(-d2/(r_*(.6+.06*u))**2)
            C=np.clip(g,0,1.3)[:,None]*warm
        else:
            if not s: y=V[:,1]; g=.42*np.clip(np.sin(2*w+(y+92)/34.+.15*nz(V,.05,2)),0,1)**2
            C=g[:,None]*cool
        o.data.color_attributes['g'].data.foreach_set('color',np.column_stack([C,np.ones(len(C))]).astype(np.float32).ravel()); o.data.update()
