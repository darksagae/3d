# one eye close up, small pupil. 0-60 a bright light comes: they do not change; 70-150 a finger comes near: the eye turns in and the pupil gets smaller. 0..160
exec(open(HERE+'/lib.py').read()); r=R3(4); EX=1.52; ZE=.95; RE=1.02; NX,NZ=760,900; X=np.linspace(-.6,3.6,NX); Z=np.linspace(-3.,5.2,NZ); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); x,z=Xg.ravel(),Zg.ravel()-ZE; q=np.column_stack([x,z]); n=nz(q,1.6,3); n2=nz(q,12,4); ax_=np.abs(x)-EX; ux=ax_/.98
up=.50*np.sqrt(np.clip(1-np.abs(ux)**2.2,0,1))-.04*ux; lo=-.40*np.sqrt(np.clip(1-np.abs(ux)**2.2,0,1))-.04*ux; opn=(np.abs(ux)<1)&(z<up)&(z>lo)
de=np.hypot(ax_/1.35,(z-.03)/1.0); H=.62*np.exp(-(de/.80)**4)*(1-.0*z)-.35*np.exp(-((de-1.12)/.30)**2)*sm(np.clip((.75-z)/.5,0,1))+.50*np.exp(-((z-1.15-.10*np.cos(ax_*1.5))/.34)**2)*np.exp(-(ax_/1.35)**4)+.55*np.exp(-(x/.62)**2)*np.clip((1.9-z)/2.6,0,1)+.35*np.exp(-((z-3.)/1.9)**2); rr2=ax_**2+z**2; sph=np.sqrt(np.clip(RE**2-rr2,0,None))-.30+.075; H=.09*np.logaddexp(H/.09,np.where(rr2<RE**2,sph,-9)/.09); fold=np.exp(-((z-up-.17*(np.abs(ux)<1.05))/.035)**2)*(np.abs(ux)<1.02); H=H-.07*fold-.045*np.exp(-((z-lo+.16)/.03)**2)*(np.abs(ux)<.95); H=H+.016*n+.004*n2
c=mix((.36,.20,.13),(.52,.31,.21),np.clip(.5+.30*n+.35*(H-.4),0,1))*(1+.05*n2)[:,None]; rimd=np.minimum(np.abs(z-up),np.abs(z-lo)); c=paint(c,(np.abs(ux)<1.0)*(rimd<.035),(.30,.13,.11)); c=paint(c,fold*.5,(.20,.10,.07)); g=grid(NX,NZ); FA=cmesh('fac',np.column_stack([x,-H,z+ZE]),g[(~opn)[g].all(1)],c,vmat('skn',rough=.50,bump=.20,ns=14,coat=.18))
hr=F_('hair',(.025,.018,.015),rough=.5,coat=.3); H2=H.reshape(NX,NZ); hat=lambda a,b:H2[int(np.clip((a+.6)/4.2*(NX-1),0,NX-1)),int(np.clip((b+ZE+3.)/8.2*(NZ-1),0,NZ-1))]
def hair(p,d,L,w): t=np.linspace(0,1,7)[:,None]; return tubedr(A_(p)+A_(d)*L*t,np.linspace(w,w*.25,7),hr,5)
for s in (1,):
    for i in range(210): t=r.uniform(-1,1); a_=t*1.12; b_=1.22+.17*(1-t**2)+r.normal(0,.075)*(1.1-.5*t); xx=s*(EX+a_); inst(hair((xx,-hat(xx,b_)-.005,b_+ZE),(s*(.75+.2*t),-.16,.30-.55*(t+1)/2+r.normal(0,.12)),.20,.0125))
    for i in range(46):
        t=-.94+1.88*i/45; a_=t*.98; u_=.50*(1-abs(t)**2.2)**.5-.04*t; l_=-.40*(1-abs(t)**2.2)**.5-.04*t; xx=s*(EX+a_); inst(hair((xx,-hat(xx,u_+.03)-.0,u_+ZE+.02),(s*.45*t,-.85,.55),.20,.012)); 
        if i%2: inst(hair((xx,-hat(xx,l_-.03)-.0,l_+ZE-.02),(s*.4*t,-.8,-.35),.11,.009))
v,f_=ico(6); th=np.arccos(np.clip(-v[:,1],-1,1)); al=np.arctan2(v[:,2],v[:,0]); IR=.44; fib=nz(np.column_stack([np.cos(al)*7,np.sin(al)*7+th*1.5]),1.5,5); vs=(np.abs(np.sin(al*8+2*np.sin(th*6+al*2)))<.045)*(th>.60); base=np.tile(A_([.94,.91,.87]),(len(v),1)); base=paint(base,vs*.55,(.80,.26,.22)); IRC=mix((.10,.045,.02),(.34,.17,.07),np.clip(.5+.7*fib,0,1)); base=paint(base,th<IR,IRC); base=paint(base,(th<IR+.015)*(th>IR-.05),(.05,.03,.025)); EY=[]
for s in (1,):
    e=empty((s*EX,.30,ZE)); o=cmesh('ey%d'%s,v*RE,f_,base,vmat('eym',rough=.12,bump=.02,coat=.9)); o.parent=e; k=th<IR+.10; w=obj(v*(RE*1.004+.10*np.clip(1-(th/(IR+.10))**2,0,1))[:,None],f_[k[f_].all(1)],see('cor',(.94,.97,1.),.10,rough=.03,coat=1.)); w.parent=e; EY.append((e,o,s))
gl=glow('lamp',(1.,.95,.80),14.); LA=inst(ball(gl,4,(.09,)*3)); bpy.data.lights.new('sp','AREA'); ld=bpy.data.lights['sp']; ld.size=.5; ld.color=(1.,.94,.82); lo_=bpy.data.objects.new('sp',ld); scn.collection.objects.link(lo_)
fm=F_('fgr',(.46,.27,.18),bump=.35,nscale=14,coat=.2); t=np.linspace(0,1,40); FN=empty(); inst(tubedr(np.column_stack([0*t,0*t,-5.2*t]),.30*np.sqrt(np.clip(1-(1-np.clip(t/.055,0,1))**2,.002,1))+.05*np.exp(-((t-.30)/.05)**2)+.05*t,fm,22),par=FN); nv,nf=ico(4); inst(data(nv*A_([.17,.05,.24]),nf,F_('nail',(.86,.66,.58),rough=.2,coat=.8,bump=.05)),(0,.26,-.34),par=FN)
view=std((EX+.1,-13.5,1.2),(EX,0,.80),lens=88,fs=5.)
def frame(f):
    li=ss(f,8,30)*(1-ss(f,56,70)); LA.location=(3.1-.75*li,-1.9,ZE+1.7-.95*li); hide(LA,li<.01); LA.scale=(max(li,1e-3),)*3; ld.energy=130*li; lo_.location=(2.6,-3.0,ZE+1.0); lo_.rotation_euler=(Vector((EX,0,ZE))-lo_.location).to_track_quat('-Z','Y').to_euler()
    nr=ss(f,78,132); pr=.150-.070*nr; FN.location=(.55,-2.6,-3.4+3.15*ss(f,74,118)); FN.scale=(.62,)*3; FN.rotation_euler=(.10,0,0)
    for e,o,s in EY: e.rotation_euler=(-.05*nr,0,-s*.24*nr+.012*math.sin(f*.11)); irr=(th/IR); c_=paint(base,sm(np.clip((pr-th)/.018+.5,0,1)),(.004,.004,.005)); setc(o,c_)
