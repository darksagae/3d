# one kidney cell cut open. MODE swell (0-240: energy fails, it swells, blisters, ribosomes fall off), heal (starts where swell ends, goes back), burst (starts where swell ends: calcium, broken lysosomes, the nucleus shrinks, breaks, fades; the membrane tears)
MD=os.environ.get('MODE','swell'); r=R3(14); RC=2.45; view=std((.5,-14.2,1.5),(0,0,.1),fs=2.4); CY0=-.33*RC; collagen(100,(-8,8),(2.6,5),(-6.8,6.8),4)
def fadem(n,col,**k):
    m=F_(n,col,**k); nt=m.node_tree; a=nt.nodes.new('ShaderNodeAttribute'); a.attribute_name='al'; nt.links.new(a.outputs['Fac'],nt.nodes['Principled BSDF'].inputs['Alpha']); return m
C=Cell(RC,5,mem=fadem('cmem',(.62,.36,.40),bump=.4,nscale=4),cyt=fadem('ccyt',(.86,.66,.62),rough=.55,bump=.3,coat=.1),nuc=(),l=6,rough=.035,squash=(1.,.8,1.06))
AL=[]
for o,V in C.M: at=o.data.attributes.new('al','FLOAT','POINT'); at.data.foreach_set('value',np.ones(len(V),np.float32)); AL.append((o,V,nz(V,3.2,4),nz(V,9,7)))
YF=CY0*.8
# nucleus: cut open, with clumps and a nucleolus
NE=empty((.25,YF+.10,.35)); NU=Cell(.88,8,par=NE,mem=F_('nem',(.42,.22,.46),bump=.3),cyt=F_('nec',(.62,.42,.66),rough=.55,bump=.35,coat=.1),nucm=F_('nol',(.30,.08,.30),bump=.35),nuc=((.22,-.12,.25,.24,0),),gran=((F_('het',(.36,.14,.42),bump=.3),34,.05,.11),),l=5,rough=.03)
PY=inst(ball(F_('pyk',(.13,.03,.15),bump=.3,coat=.35),4,(1,.8,.95),b=.06),(.25,YF-.10,.35)); FRG=[(inst(ball(F_('pyk'),3,(1,.8,.9),b=.12,seed=i)),A_([math.cos(i*2.4)*(.10+.42*math.sqrt(i/13)),-.05*(i%3),math.sin(i*2.4)*(.10+.42*math.sqrt(i/13))]),r.uniform(.10,.21),r.uniform()) for i in range(13)]
# mitochondria: cut capsules with folds
mo=F_('mito',(.78,.36,.16),bump=.25,coat=.35); mi=F_('mitc',(.93,.66,.42),rough=.5,coat=.15); mc=F_('mcr',(.70,.26,.10),coat=.35); MT=[]; x_=np.linspace(-.80,.80,120); crt=tubed(np.column_stack([x_*.95,0*x_-.045,.33*np.sqrt(np.clip(1-(x_/.92)**2,0,1))*np.sign(np.sin(x_*22))*np.abs(np.sin(x_*22))**.45]),.030,mc,7); base=Cell(1.,3,mem=mo,cyt=mi,nuc=(),l=4,rough=.02,squash=(1,.55,.46)); hide(base.e,True)
for x,z,a in ((-1.45,.75,.9),(-1.62,-.45,1.5),(-.95,-1.45,2.4),(.10,-1.85,.05),(1.15,-1.45,.7),(1.75,-.55,1.4),(1.62,1.05,2.1),(.75,1.90,2.9),(-.55,1.75,.35),(-.62,-.62,.5)):
    e=empty(); e.parent=C.e; [inst(o.data,par=e) for o,_ in base.M]; inst(crt,(0,-.33*.55-.015,0),par=e); MT.append((e,A_([x,YF-.02,z]),a,r.uniform(.40,.47),r.uniform()))
# rough membranes with ribosomes around the nucleus
er=F_('er',(.52,.40,.70),bump=.2,coat=.35); rb=ball(F_('rib',(.30,.16,.42),coat=.3),2); ER=[]; RI=[]
for k,(q,a0,a1) in enumerate(((1.08,2.2,4.3),(1.25,2.3,4.1),(1.42,2.45,3.9),(1.10,-.9,.75),(1.27,-.75,.6))):
    a=np.linspace(a0,a1,80); w=q+.05*np.sin(a*7+k); P=np.column_stack([.25+w*np.cos(a),0*a+YF-.02,.35+w*np.sin(a)]); inst(tubed(P,.042,er,8),par=C.e)
    for i in range(1,80,3):
        for s in (-1,1): n=A_([math.cos(a[i]),0,math.sin(a[i])]); RI.append((inst(rb,par=C.e),P[i]+n*s*.062+A_([0,-.02,0]),r.normal(0,1,3),r.uniform()))
LY=[]; lm=F_('lys',(.86,.46,.10),bump=.25,coat=.45); lb=ball(lm,3,b=.05); acid=ball(glow('acid',(1.,.62,.12),.8),2)
for x,z in ((-1.05,1.30),(1.20,.05),(-1.0,-.05),(.75,-1.05),(-.25,-1.32)): LY.append((inst(lb,par=C.e),A_([x,YF-.06,z]),r.uniform(.12,.16),[(inst(acid,par=C.e),r.normal(0,1,3)) for _ in range(12)]))
atp=ball(glow('atp',(1.,.80,.22),1.3),2); AT=[(inst(atp),i%10,r.uniform(0,2*np.pi),r.uniform(),r.uniform(.5,1.3)) for i in range(110)]
ca=ball(glow('ca',(.25,.85,.80),1.1),2); CA=[(inst(ca),r.uniform(0,2*np.pi),r.uniform(),r.uniform(.2,.9)) for _ in range(110)]; ox=O2(.075); OX=[(inst(ox),r.uniform(0,2*np.pi),r.uniform(),r.uniform(0,6,3)) for _ in range(46)]
pm=[ball(F_('lk%d'%i,c_,bump=.2,coat=.35),2,b=.1) for i,c_ in enumerate(((.86,.30,.30),(.30,.56,.80),(.92,.72,.30),(.52,.74,.44)))]; TE=(.62,2.55,4.35,5.4); LK=[(inst(pm[i%4]),TE[i%4]+r.normal(0,.10),r.uniform(),r.uniform(.05,.09)) for i in range(150)]
BL=[(t,r.uniform(.24,.42),r.uniform(.05,.11),r.uniform()) for t in (.25,.95,1.7,2.35,3.05,3.75,4.6,5.35,5.95)]
col=lambda f:0
def state(f):
    if MD=='swell': return dict(sw=ss(f,78,205),bl=ss(f,112,222),en=1-ss(f,38,92),rib=ss(f,116,206))
    if MD=='heal': return dict(sw=1-ss(f,62,182),bl=1-ss(f,40,130),en=ss(f,52,104),rib=1-ss(f,110,196))
    return dict(sw=1+.22*ss(f,0,100)-.42*ss(f,112,200),bl=1-.9*ss(f,108,165),en=0.,rib=1.)
def frame(f):
    q=state(f); br=MD=='burst'; g=1+.17*q['sw']; te=ss(f,102,140) if br else 0; jit=math.sin(f*.06)*.012
    def fn(V):
        d=V/np.linalg.norm(V,axis=1)[:,None]; a=np.arctan2(d[:,2],d[:,0])%(2*np.pi); b=0
        for t,h,w,u in BL: da=np.abs((a-t+np.pi)%(2*np.pi)-np.pi); k=ss(q['bl'],u*.35,u*.35+.65); b=b+h*1.25*k*np.exp(-(da/.115)**4-(d[:,1]/.42+.35)**2)
        rr=np.hypot(V[:,0],V[:,2])/RC; W=V*(g*(1+jit*np.sin(3*a)))[:,None] if np.ndim(jit) else V*g*(1+jit*np.sin(3*a))[:,None]; return W+d*A_([1,.2,1])*(b*np.clip(rr,0,1)**5)[:,None] if True else W
    C.deform(fn)
    if br:
        for o,V,n,n2 in AL:
            a=np.arctan2(V[:,2],V[:,0]); rr=np.hypot(V[:,0],V[:,2])/RC; h=np.ones(len(V))
            for t in (TE if te>0 else ()): da=np.abs((a-t+np.pi)%(2*np.pi)-np.pi); h=np.minimum(h,sm((da-(.22*te)*(1+.25*n2)*np.clip((rr-(1-.62*te))/.25,0,1))/.03))
            h=np.minimum(h,1-sm((.55*n+.35*n2+1.9*ss(f,150,236)-1.25)/.12)*.92); o.data.attributes['al'].data.foreach_set('value',np.asarray(h,np.float32)); o.data.update()
    # nucleus
    py=ss(f,58,100) if br else 0; kr=ss(f,112,146) if br else 0; ly=ss(f,162,214) if br else 0; put(NE,(.25*g,YF*g+.10,.35*g),(0,.02*math.sin(f*.05),0),s=max(1e-3,(1+.05*q['sw'])*(1-.60*py))); hide(NE,py>=.97); put(PY,(.25*g,YF*g-.10,.35*g),s=max(1e-3,(.88-.40*py)*ss(py,.35,.9)*(1-kr)),hide=py<=.35 or kr>=.98)
    for o,p,s,u in FRG: k=ss(kr,.0+.3*u,.55+.4*u); put(o,A_([.25*g,YF*g-.14,.35*g])+p*(.55+1.25*k),(u*6,u*3,f*.004),s=max(1e-3,s*k*(1-ss(ly,.35*u,.6+.4*u))),hide=k<=0 or ly>=.99)
    for e,p,a,s,u in MT: k=q['sw']; put(e,p*A_([g,1,g])+A_([0,YF*(g-1)-.02,0])+.02*np.sin(f*.05+u*A_([6,9,7])),(0,a+.05*math.sin(f*.04+u*6),0),s=(s*(1+.05*k),s*(1+.25*k),s*(1+.62*k)))
    for o,p,w,u in RI: k=ss(q['rib'],u*.55,u*.55+.45); put(o,p*A_([g,1,g])+A_([0,YF*(g-1)-.03,0])+w*A_([.17,.02,.17])*k+.02*np.sin(f*.06+w*5)*k,s=.034)
    for o in C.e.children:
        if o.data and o.data.name.startswith('t') and o.type=='MESH' and len(o.data.vertices)>500 and abs(o.scale[0]-1)<.5: o.scale=(g,1,g); o.location=(0,YF*(g-1),0)
    for o,p,s,A in LY:
        b=ss(f,62+10*s*10,80+10*s*10) if br else 0; put(o,p*A_([g,1,g])+A_([0,YF*(g-1),0]),s=max(1e-3,s*(1+.25*math.sin(np.pi*b))*(1-b)),hide=b>=.98); k=ss(f,72+10*s*10,130) if br else 0
        for h,w in A: put(h,p*A_([g,1,g])+A_([0,YF*(g-1)-.08,0])+w/np.linalg.norm(w)*A_([1,.05,1])*(.10+.75*k),s=.038*(1-ss(f,130,176))*(k>0)+1e-3,hide=k<=0 or f>=176)
    for o,i,a,u,sp in AT:
        e,p,_,_,_=MT[i]; k=(f/46.+u)%1; en=q['en']*(1 if True else 0); d=A_([math.cos(a),0,math.sin(a)]); put(o,p*A_([g,1,g])+A_([0,YF*(g-1)-.16,0])+d*(.18+.85*sp*k),s=.040*min(1,6*k,4*(1-k))*en+1e-3,hide=en<=.02)
    for o,a,u,v in CA:
        k=ss(f,2+52*u,44+52*u) if br else 0; R0=(3.6+u)*(1-k)+(.35+1.7*v)*k; put(o,(R0*math.cos(a),YF*g-.22-.2*(1-k),R0*math.sin(a)+.05*math.sin(f*.1+u*9)),s=.042*min(1,k*8)*(1-ss(f,150,190))+1e-3,hide=k<=0 or f>=190)
    for o,a,u,rt in OX:
        k=((f-10)/60.-u) if MD=='heal' else -1; k=k%1 if 0<k and f<190 else -1; put(o,((3.9-2.4*k)*math.cos(a),YF*g-.35,(3.9-2.4*k)*math.sin(a)),rt+f*.04,s=min(1,8*max(k,0),5*(1-k))+1e-3,hide=k<0)
    for o,t,u,s in LK:
        k=((f-108)/70.-u*1.1) if br else -1; a=t+(.12+.12*max(k,0))*math.sin(u*40); R0=(1.2+2.6*max(k,0)**.8)*g; put(o,(R0*math.cos(a),YF*g-.15,R0*math.sin(a)-.25*max(0,k)**2),(f*.03,u*6,0),s=s*min(1,max(k,0)*6)*(1-ss(k,1.0,1.5))+1e-3,hide=k<=0 or k>=1.5)
