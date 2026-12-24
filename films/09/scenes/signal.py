# erythropoietin joins two receptors on a young red cell; JAK2 lights up inside and the message runs to the nucleus. 0-160
exec(open(HERE+'/lib.py').read()); r=R3(7); M_=Mem(h=.17,r=.088,col=(.42,.50,.80)); XC=(.15,-3.1,3.3); YC_=(-1.05,.9,1.2); D0=(0,26,48)
ra=F_('rec',(.24,.58,.54),bump=.3,nscale=7,coat=.35); PA=[]; BL=[n for n in range(1)]
ec=beads([[0,0,.26],[.03,0,.52],[-.02,.02,.80],[-.08,0,1.06],[-.20,0,1.24]],[.17,.19,.21,.20,.15],ra); tm=beads([[0,0,.08],[0,0,-.10],[0,0,-.28],[0,0,-.44]],[.12,.11,.11,.13],ra)
def mirror(me): d=me.copy(); v=np.zeros(len(d.vertices)*3); d.vertices.foreach_get('co',v); v[0::3]*=-1; d.vertices.foreach_set('co',v); d.flip_normals(); return d
ecm=mirror(ec); jk0=F_('jak',(.62,.40,.76),bump=.3,nscale=6,coat=.3); pg=ball(glow('pho',(1.,.62,.10),.7),3,(.075,)*3); ep=blob(glow('epo',(.98,.64,.14),.12),12,.27,5,.62); tl=lambda s_:tubed(np.column_stack([s_*np.array([0,.03,.10,.06,.14,.10]),0*np.arange(6),-.44-np.arange(6)*.42]),.055,ra,8)
for c in range(3):
    jm=jk0.copy(); P=jm.node_tree.nodes['Principled BSDF']; P.inputs['Emission Color'].default_value=(.98,.42,.10,1); g=[]
    for s_ in (-1,1):
        e=empty(); inst(ec if s_>0 else ecm,par=e); inst(tm,par=e); inst(tl(s_),par=e); j=inst(blob(jm,7,.26,3+c,.55),(s_*.16,0,-.98),par=e); ph=[inst(pg,(s_*(.10+.0*k)-s_*.14,-.10,-1.45-.42*k),par=e,s=1e-3) for k in range(3)]; g.append((e,s_,ph))
    PA.append((g,P,inst(ep),A_([r.uniform(-1.2,1.2),-.6,4.6+c*.3])))
FR=[(inst(ep,s=.62 if i%2 else .5),r.uniform(-4.5,4.5),r.uniform(.8,3.2),r.uniform(1.8,5.6),r.uniform(0,6,3)) for i in range(9)]
# nucleus below, seen from above, and the messengers running to it
v,f_=ico(5); nm=F_('snuc',(.40,.17,.46),bump=.45,nscale=2.2,mottled=.3); NP=nm.node_tree.nodes['Principled BSDF']; NP.inputs['Emission Color'].default_value=(.98,.42,.16,1); inst(data(v*(1+.03*nz(v,5,2))[:,None]*A_([4.3,2.6,3.0]),f_,nm),(.1,1.0,-6.1)); por=ball(F_('por',(.24,.09,.30)),2,(1,1,.5))
for _ in range(60): d=r.normal(0,1,3); d[1]=-abs(d[1]); d[2]=abs(d[2]); d/=np.linalg.norm(d); inst(por,d*A_([4.3,2.6,3.0])+A_([.1,1.0,-6.1]),s=.09)
st=blob(F_('stat',(.92,.50,.30),coat=.3),6,.17,8,.6); SS=[(inst(st,s=1e-3),i%3,(-1)**i,r.uniform(-.5,.5),i) for i in range(18)]
view=std((.8,-12.0,2.2),(0,0,-.75))
def frame(f):
    act=0
    for c,(g,P,h,p0) in enumerate(PA):
        t=f-D0[c]; a=ss(t,4,42); b=ss(t,42,70); on=ss(t,72,92); act=max(act,on); y=YC_[c]; gap=.95*(1-b)+.37
        for e,s_,ph in g:
            put(e,(XC[c]-s_*(-1)*gap*(1 if True else 0),y,0),(0,s_*.06*(1-b),0))
            for k,q in enumerate(ph): put(q,s=max(1e-3,ss(t,80+7*k,90+7*k)),hide=t<80)
        P.inputs['Emission Strength'].default_value=.55*on*(1+.15*math.sin(f*.35))
        q1=A_([XC[c]+(.95+.37)-.36,y-.02,1.36]); q2=A_([XC[c],y-.02,1.36]); p=p0+A_([XC[c],y+1,0]); put(h,(p*(1-a)+q1*a)*(1-b)+q2*b,(f*.04*(1-a),f*.03*(1-a),0))
    for o,x,y,z,ph in FR: put(o,(x+.25*math.sin(f*.04+ph[0]),y,z+.22*math.cos(f*.05+ph[1])),ph+f*.02)
    for o,c,s_,dx,i in SS:
        t=f-D0[c]-92-i*2.6; u=t/44.; 
        if u<=0: put(o,hide=True); continue
        h=u%1; put(o,(XC[c]+s_*.35+dx*2.2*h,YC_[c]-.25-.35*math.sin(np.pi*h),-1.6-2.6*h),(i,f*.05,0),s=max(1e-3,min(1,h*8)*min(1,(1-h)*7)),hide=False)
    NP.inputs['Emission Strength'].default_value=.10*ss(f,112,160)
