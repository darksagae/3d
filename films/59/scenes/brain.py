# the real brain, side view (from film 56). MODE hsv 0-179: herpes simplex in the temporal lobe: red, swollen, small bleeds, then unrest spreads
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','hsv'); BR=organ('brain'); C0=A_([0,-92,1572.]); K=1/17.; W3=lambda P:(A_(P,float)-C0)*K; O=[]; q=R3(5)
m=vmat('brv',rough=.40,bump=.16,ns=3,coat=.4,mott=.10); nt=m.node_tree; a=nt.nodes.new('ShaderNodeAttribute'); a.attribute_name='g'; P_=nt.nodes['Principled BSDF']; nt.links.new(a.outputs['Color'],P_.inputs['Emission Color']); P_.inputs['Emission Strength'].default_value=1.5
for k,(V,F) in BR.items():
    if k=='wm': continue
    st=k in('pons','med','mid'); c=np.tile(A_([.82,.54,.48]) if not st else A_([.88,.74,.64]),(len(V),1))*(1+.05*nz(V,.2,3))[:,None]
    if k=='cbl': c=c*A_([.92,.84,.84])*(1+.07*np.sin(V[:,2]*1.9+.3*np.abs(V[:,0])))[:,None]
    o=cmesh(k,W3(V),F,c,m); o.data.color_attributes.new('g','FLOAT_COLOR','POINT'); O.append((o,V,st or k=='cbl',c,k))
cx=np.vstack([V for o,V,s,_,_ in O if not s]); SP=[]
for i in range(150 if MD=='rest' else 90): p=cx[q.integers(len(cx))]; SP.append((p,q.uniform(0,120),q.uniform(3.5,6),q.uniform(.4,.8)))
warm,hot,cool=A_([1.,.52,.14]),A_([1.,.17,.02]),A_([.45,.62,1.])
MS=BR['72662'][0]; h_=MS[np.argmin(np.abs(MS[:,2]-1607)-.55*MS[:,0])]; T_=A_([64,-92,1548.]); OC=A_([30,-14,1585.])
c_=kit.camera(42); world(bg=(.030,.012,.016)); c_.data.dof.use_dof=False
for n,l,s_,e,c in (('k',(13,-5,12),6,2300,(1,.95,.90)),('f',(15,-13,-2),8,900,(.9,.92,1)),('r',(-9,5,9),5,1500,(1,.68,.56)),('t',(2,-14,14),7,900,(1,.95,.9))): cyc.area(n,l,(0,0,0),s_,e*.55,c)
def beat(f,per=16): return .80+.20*math.sin(2*np.pi*f/per)
nzv=[nz(V,.09,7) for _,V,_,_,_ in O]
def frame(f):
    w=2*np.pi*f/(160 if MD=='temp' else 128 if MD=='gen' else 120)
    if MD in('rest','calm'): ang=.40*math.sin(w)-.12; L_=A_([22.5*math.cos(ang),22.5*math.sin(ang)-1.,2.6])
    elif MD=='temp': ang=.02+.62*ss(f,80,106)*(1-ss(f,134,158)); L_=A_([22.5*math.cos(ang),22.5*math.sin(ang)-1.,.8])
    elif MD=='gen': ang=-1.25+.22*math.sin(w); L_=A_([15*math.cos(ang),15*math.sin(ang),15.])
    else: u=ss(f,112,176); ang=-.15-.85*u; L_=A_([(22.5-6*u)*math.cos(ang),(22.5-6*u)*math.sin(ang)-1.,3.2+10.5*u])
    if MD=='hsv': ang=-.30+.10*math.sin(2*np.pi*f/180); L_=A_([20.5*math.cos(ang),20.5*math.sin(ang)-1.,-1.2])
    kit.look(c_,L_,(0,0,-1.1),(0,0,1))
    for (o,V,s,c,k),n in zip(O,nzv):
        g=np.zeros(len(V)); C=None
        if MD in('rest','calm'):
            if not s:
                for p,t0,r_,a_ in SP:
                    for sh in (0,60) if MD=='rest' else (0,):
                        u=(f-t0-sh)%120
                        if u<18: g+=a_*math.sin(np.pi*u/18)*np.exp(-((V-p)**2).sum(1)/r_**2)
            C=np.clip(g,0,1)[:,None]*cool
        elif MD=='focal':
            if not s:
                L=V[:,0]>0; d=np.linalg.norm(V-h_,axis=1)+4*n; strip=(k=='72662'); R0=8*ss(f,4,24)+(52*ss(f,28,96) if strip else 0); R1=8*ss(f,4,24)+145*ss(f,92,150)
                g=np.where(L,1-sm((d-max(R0,R1))/9),0)*(f>3); d2=np.linalg.norm(V-A_([-12,-95,1625.]),axis=1)+4*n; g=np.maximum(g,np.where(~L,1-sm((d2-140*ss(f,146,186))/10),0)*(f>146)); g=g*beat(f)*ss(f,2,14)*(1-ss(f,204,226))
                q_=ss(f,206,236); setc(o,paint(c*(1-.38*q_)+A_([.40,.40,.56])*.38*q_,g*.8,(.80,.20,.05)))
            C=(np.clip(g,0,1)*.42)[:,None]*hot
        elif MD=='hsv':
            d=np.linalg.norm((V-T_)*A_([1,.62,1.2]),axis=1)+3.5*n; L=V[:,0]>0; k_=np.where(L&(not s),1-sm((d-(6+20*ss(f,10,96)))/8),0)*(f>8); sp=np.clip(3.2*(nz(V,.55,9)-.18),0,1); setc(o,paint(paint(c,k_*.80,(.62,.10,.10)),k_*sp*ss(f,50,120),(.24,.02,.03))); g=np.where(L&(not s),(1-sm((d-(26+30*ss(f,100,165)))/9))*(1-k_)*ss(f,96,130),0)*beat(f,24)*.75
            C=(np.clip(g,0,1)*.40)[:,None]*hot
        elif MD=='temp':
            if not s:
                a1=ss(f,8,30)*(1-ss(f,76,96)); a2=ss(f,92,112)*(1-ss(f,136,156)); L=V[:,0]>0; g=np.where(L,a1*(1-sm((np.linalg.norm((V-T_)*A_([1,.75,1.25]),axis=1)+3*n-(10+18*ss(f,20,74)))/9))+a2*(1-sm((np.linalg.norm(V-OC,axis=1)+3*n-(8+16*ss(f,98,134)))/9)),0)*beat(f)
                setc(o,paint(c,g*.8,(.80,.20,.05)))
            C=(np.clip(g,0,1)*.42)[:,None]*hot
        else:
            if not s: g=np.clip(.55+.45*math.sin(2*np.pi*f/32)+.10*n,0,1)*np.clip((V[:,2]-1535)/45,0,1); setc(o,paint(c,g*.8,(.80,.20,.05)))
            C=(g*.36)[:,None]*hot
        o.data.color_attributes['g'].data.foreach_set('color',np.column_stack([C,np.ones(len(C))]).astype(np.float32).ravel()); o.data.update()
