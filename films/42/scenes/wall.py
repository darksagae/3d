# MODE: shield (0-119 loop), thin (NSAID: mucus thins and blood flow falls), ulcer (0-160 deepens), bleed, perf, heal (0-160 closes)
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','shield'); AC=Acid(110); BC=ball(F_('bic',(.40,.66,.96),coat=.4),2,(.05,.05,.05)); r=R3(4); BI=[(inst(BC),r.uniform(-4.5,4.5),r.uniform(),r.uniform(-1.7,0)) for _ in range(70)]; view=std((1.4,-13.6,4.6),(.05,0,-1.35),fs=1.5); LS=[None]; rb=[(inst(rbcd(.15)),r.normal(0,1,3),r.uniform(),r.uniform(0,6,3)) for _ in range(150)] if MD=='bleed' else []
vs=F_('vs',(.72,.07,.06),coat=.4); X_=np.linspace(-6,6,90); ZV=-4.35 if MD!='bleed' else -3.95
[tube(np.column_stack([X_,-1.32+0*X_,z+.10*np.sin(X_*1.4+k)]),R,m,10) for k,(z,R,m) in enumerate(((ZV,.13,vs),(-4.72,.12,F_('vb',(.24,.22,.52),coat=.4))))]
CP=[tubed(np.column_stack([.05*np.sin(np.linspace(0,5,40)),0*np.linspace(0,1,40),np.linspace(ZV,-.45,40)]),.028,vs,6)]; CO=[(inst(CP[0],(i*1.02+.02,-1.32,0)),i*1.02) for i in range(-5,6)]
def state(f):
    if MD=='shield': return dict(),.85,.25
    if MD=='thin': return dict(I=.5*ss(f,40,110)),.85-.70*ss(f,5,90),.25+.4*ss(f,20,110)
    if MD=='ulcer': return dict(U=1.42*ss(f,10,150),I=.6+.4*ss(f,0,60)),.16,1.
    if MD=='bleed': return dict(U=1.30,I=1.),.16,.8
    if MD=='perf': return dict(U=1.42+.72*ss(f,10,60),I=1.),.16,1.
    return dict(U=1.42*(1-ss(f,30,150)),I=1-.9*ss(f,10,120)),.16+.7*ss(f,60,150),1-.85*ss(f,0,50)
def frame(f):
    s,h,a=state(f)
    if MD!='shield' or LS[0] is None: 
        if LS[0]: [bpy.data.objects.remove(o) for o in LS[0]]
        LS[0]=wall(s)
    mucus(s,h,f); AC.go(f,.25+.75*a); w=s.get('U',0)
    for o,x,u,y in BI: k=(f/120+u)%1; put(o,(x,y,-.05+(h*.95)*k),hide=(abs(x-.1)<1.9 and w>.05) or u>(1 if MD in('shield','heal') else h*1.1))
    for o,x in CO: o.scale=((1,1,1) if MD!='thin' else (1-.5*ss(f,10,90),)*2+(1,)); o.hide_render=abs(x-.1)<1.8 and w>.12
    if MD=='perf':
        for i,(o,x,y,z,ph) in enumerate(AC.o): 
            u=((f-50)/70.+i*.137)%1.6
            if f>50 and u<1.6: put(o,(.1+.55*math.sin(ph[0])*(1+u),-1.5,1.2-9.*u/1.6*1.0),hide=False)
    for o,v,u,rt in rb: k=((f-16*u*3)/60.); k=k%1 if k>0 else -1; put(o,A_([.1,-1.45,ZV+.1])+A_([v[0]*(.25+1.1*k),v[1]*.15-.2*k,(6.4*k-2.2*k*k*1.2)*(.75+.25*abs(v[2]))]),rt+f*.06,hide=k<0)
