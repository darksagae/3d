# one red cell from start to end (0-240): large and blue, divides twice, fills with haemoglobin, throws out the nucleus (150-186), the macrophage eats it, the rest becomes a hollow disc (190-236)
exec(open(HERE+'/lib.py').read()); r=R3(8); M0=A_([1.62,.1,2.55])
MC=macrophage(1.75,3,rough=.05,feet=(((-.8,0,-.55),.42,.05),((.7,0,.75),.3,.05),((-.6,0,.8),.35,.06),((.5,0,-.85),.3,.05)),gran=((F_('mg',(.52,.30,.50)),26,.03,.065),),nuc=((.28,.30,.34,.26,.5),)); put(MC.e,M0)
PR=[proto(blast(1,1)),proto(eryth(0)),proto(eryth(1)),proto(eryth(2)),proto(myelo())]
for a,k,s in ((1.1,0,.52),(1.75,1,.46),(2.4,2,.40),(.35,1,.46),(-.35,2,.40),(-.95,2,.38)): d=1.75*1.06+s*.95; clone(PR[1+k],M0+A_([math.cos(a)*d,-.55,math.sin(a)*d]),(0,a,0),s)
P,ks=pack(190,r.uniform(.42,.54,190),(-4.8,4.8),(-7.5,7.5),6,it=250); [clone(PR[r.choice(5,p=[.1,.2,.3,.25,.15])],(P[i,0]*1.25,5.6,P[i,1]*1.2),(0,r.uniform(0,6),0),.52) for i in ks]
def mk():   # cell with its own materials, whose colours follow the stage
    C=Cell(1,3,mem=F_('rmem',(.5,.5,.5),bump=.2),cyt=F_('rcyt',(.5,.5,.5),rough=.5,coat=.1),nuc=((.03,.02,.64,.62,0),),rough=.025,nucm=F_('rnuc',(.36,.14,.42),bump=.4,nscale=4,mottled=.3),l=5); return C
TW=[Twin(mk),Twin(mk)]; MT=[F_('rmem'),F_('rcyt'),F_('rnuc')]; RP=[[n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements for m in MT]
KT=[0,60,120,150,200,240]; KC=[[(.22,.30,.66),(.28,.34,.64),(.50,.24,.30),(.60,.12,.11),(.52,.03,.025),(.46,.010,.010)],[(.34,.44,.84),(.40,.44,.76),(.66,.34,.38),(.70,.20,.18),(.54,.035,.03),(.46,.010,.010)],[(.40,.17,.46),(.36,.14,.42),(.27,.10,.34),(.20,.06,.26),(.18,.05,.24),(.18,.05,.24)]]
fog(4.6,.55); view=std((.7,-11.8,1.6),(0,0,.55),fs=.55); S=A_([-1.02,-1.0,.62]); XS=[]
nx=inst(data(ico(4)[0],ico(4)[1],F_('rnuc')),s=1e-3); rim=inst(data(ico(4)[0],ico(4)[1],see('rim',(.62,.10,.09),.35)),s=1e-3)
def bic(V,k,R):   # sphere to hollow disc, axis along y, rim radius R
    q=np.hypot(V[:,0],V[:,2]); L_=np.linalg.norm(V,axis=1)+1e-9; u=np.clip(q/L_,0,1); h=.5*np.sqrt(np.clip(1-u**2,0,1))*(.31+1.44*u**2-.65*u**4)*1.35*R; D=np.column_stack([V[:,0]/L_*R*1.18,np.sign(V[:,1])*h,V[:,2]/L_*R*1.18]); return V*(1-k)+D*k
def frame(f):
    for E_,K in zip(RP,KC):
        c=A_([np.interp(f,KT,[q[i] for q in K]) for i in range(3)]); E_[0].color=[*(c*.80),1]; E_[1].color=[*c,1]
    R0=np.interp(f,[0,24,60,90,126,150],[1.22,1.26,1.04,1.06,.88,.86]); wob=A_([0,0,.03*math.sin(f*.11)])
    d1=ss(f,26,62); d2=ss(f,90,126); en=ss(f,152,184); hol=ss(f,186,206); nsc=np.interp(f,[0,60,120,150],[1,.92,.74,.62])
    # first division: the second daughter drifts away down and to the left, the second division the same to the right
    a1,a2=-2.35,-.55; el1=.98*d1*R0; el2=.98*d2*R0; w1=ss(f,60,100); w2=ss(f,124,160)
    def shrink(C):
        for o,q in C.nuc: 
            pass
    for T,on,el,an,w,off in ((TW[0],f<76,el1,a1,w1,A_([-1.6,.6,-2.6])),(TW[1],f>=76,el2,a2,w2,A_([2.0,.8,-2.9]))):
        u=A_([math.cos(an),0,math.sin(an)]); cc=S+wob
        # b is the daughter that goes; a stays with the camera
        T.go(cc,el,an,R0,ca=cc-u*el*(1-w),cb=cc+u*el+off*w); hide(T.a.e,not on); 
        if T is TW[1] and f<76: hide(T.b.e,True)
        if T is TW[1] and not on: continue
    # nucleus shrinks inside the cell
    for T in TW:
        for C in (T.a,T.b):
            o,q=C.nuc[0]; m=q.mean(0); V=(q-m)*nsc+m; g=(-1 if C is T.a else 1); T_=T
            el=el1 if T is TW[0] else el2; an=a1 if T is TW[0] else a2; u=A_([math.cos(an),0,math.sin(an)]); W=V*R0; t=W@u*g; tt=np.where(t<-el,-el,t) if el>=1e-3 else t; setv(o,W+((tt-t)*g)[:,None]*u)
    if f>=76:
        C=TW[1].a; e=A_([.62,0,.78]); cc=A_(C.e.location)
        if f>=140:
            k1=ss(f,140,156); body=.72*(1-.10*en)
            def fn(V):
                W=V*R0*(1-.08*en); fr=V[:,1]>-10; s_=ss(f,176,196); # the flat face fills out into a whole, closed cell
                rr=np.clip(1-(V[:,0]**2+V[:,2]**2)/1.02,0,1)**.5; Y=np.where(np.abs(V[:,1]+.33)<.05,-.33-(rr-.33).clip(0)*s_,V[:,1]); W=np.column_stack([W[:,0],Y*R0*(1-.08*en),W[:,2]]); t=W@e; bul=np.exp(-((W-e*.70)**2).sum(1)/.16)*math.sin(np.pi*min(1,en*1.05))*.45 if en>0 and en<.95 else 0*t; W=W+bul[:,None]*e; return bic(W,ss(f,200,236),.80) if f>200 else W
            for o,q in C.M:
                if o is not C.nuc[0][0]: setv(o,fn(q))
            tilt=ss(f,200,236); C.e.rotation_euler=(.55*tilt,0,-.45*tilt)
        if f>=150:
            C.nuc[0][0].hide_render=True; p0=cc+A_([.02,-.24,.01]); p1=cc+e*1.46+A_([0,-.25,0]); p2=M0+A_([-.62,-.52,-.35]); g=ss(f,178,214); p=p0*(1-en)+p1*en if f<178 else p1*(1-g)+p2*g; sz=np.interp(f,[150,214,240],[.62*.63*R0,.42,.24]); put(nx,p,s=sz,hide=False); put(rim,p,s=sz*(1+.16*en)*(1-ss(f,214,230))+1e-3,hide=en<.6 or f>228)
        else: C.nuc[0][0].hide_render=False; put(nx,hide=True); put(rim,hide=True)
    else: put(nx,hide=True); put(rim,hide=True)
    # the macrophage reaches out and closes around the nucleus
    rc=ss(f,172,200)*(1-ss(f,214,236)); v0=A_([-.80,0,-.45]); v0=v0/np.linalg.norm(v0)
    def mf(V): t=np.clip(V@v0,0,None)/1.75; s2=np.exp(-((V/1.75-v0*(V@v0)[:,None]/1.75)**2).sum(1)/.10); return V+v0*(1.05*rc*t**3*s2)[:,None]
    MC.deform(mf)
