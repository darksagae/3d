# fertilisation. 0-70 sperm reach the coat; 70-118 one drills through; 118 it joins the egg; 120-150 packets under the coat empty in a wave and the coat hardens; 150-200 the two nuclei meet
exec(open(HERE+'/lib.py').read()); r=R3(12); CP=A_([.30,.2,.75]); R=1.62; RZ=2.12
C=Cell(R,4,mem=F_('om',(.98,.76,.50),bump=.2,nscale=5,coat=.4),cyt=F_('oc',(.99,.86,.66),rough=.5,bump=.18,coat=.15),nuc=(),gran=((F_('yo',(.98,.74,.40)),110,.012,.026),),rough=.010,cut=-.25); C.at(CP); YF=CP[1]+C.cut
zf=F_('zf',(.80,.90,.98),rough=.18,bump=.12,nscale=7,coat=.8,mottled=.05); a=np.linspace(0,2*np.pi,241); q=np.linspace(0,1,14); A,Q=np.meshgrid(a,q,indexing='ij'); rr=(R+.075)+(RZ-R-.075)*Q.ravel(); wv=1+.006*np.sin(A.ravel()*7); ZV=np.column_stack([rr*wv*np.cos(A.ravel()),YF-CP[1]-.06*np.sin(np.pi*Q.ravel()),rr*wv*np.sin(A.ravel())])+CP; ZC0=mix((.80,.90,.98),(.90,.95,1.),.5+.5*nz(ZV,5,3)); ZO=cmesh('zo',ZV,grid(241,14)[:,::-1],ZC0,vmat('zom',rough=.16,bump=.10,ns=6,coat=.8))
v,f=ico(5); k=v[:,1]>-.10; inst(data(v*RZ,f[k[f].all(1)],zf),CP); 
cg=ball(F_('cg',(.86,.30,.36),coat=.4),2,(.045,)*3); CG=[(inst(cg),t) for t in np.linspace(0,2*np.pi,96,endpoint=False)]; cd=ball(glow('cgd',(.98,.42,.40),.5),2,(.022,)*3); CD=[(inst(cd),t,r.normal(0,1,3)) for t in np.linspace(0,2*np.pi,150,endpoint=False)]
cm=F_('cum',(.96,.72,.50),bump=.3,coat=.25); me=[ball(cm,3,(.20,.17,.20),b=.10,fr=5,seed=i) for i in range(4)]; nm=ball(F_('nu',(.34,.12,.30)),2,(.085,.06,.085)); CO=[]
for _ in range(9000):
    t=r.uniform(0,2*np.pi); d=RZ+.20+r.uniform(0,1)**1.4*1.05; p=A_([d*math.cos(t),r.uniform(-.25,.5),d*math.sin(t)])+CP
    if abs((t-np.radians(205)+np.pi)%(2*np.pi)-np.pi)<.20 or any(np.linalg.norm(p-w)<.37 for w,*_ in CO): continue
    e=empty(p); inst(me[len(CO)%4],par=e); inst(nm,(0,-.13,0),par=e); CO.append((p,e,r.uniform(0,6)))
    if len(CO)>74: break
ME=spermd(1.05); SP=[]
for i in range(19): t=np.radians(205) if i==0 else np.radians([228,182,250,160,276,138,300,112,330,86,20,60,214,192,240,172,262,310][i-1]+r.uniform(-4,4)); SP.append((inst(ME[0]),t,r.uniform(0,34) if i else 6.,r.normal(0,1,3),i))
pn=F_('pn',(.62,.44,.78),bump=.15,rough=.3,coat=.4); PF,PM=inst(ball(pn,4,(.30,.16,.30),b=.03)),inst(ball(F_('pm2',(.44,.56,.82),bump=.15,rough=.3,coat=.4),4,(.30,.16,.30),b=.03)); ch=[tubedr(np.column_stack([np.linspace(-.075,.075,9),0*np.linspace(0,1,9),.02*np.sin(np.linspace(0,3,9)+j)]),.018,F_('chr',(.24,.10,.44)),6) for j in range(3)]; CHR=[(inst(ch[i%3]),i%2,r.uniform(-1,1,3)) for i in range(26)]
view=std((.4,-13.0,1.6),(0,0,.45),fs=2.6); E0=np.radians(205)
def frame(f):
    C.deform(lambda V:V*(1+.004*math.sin(f*.12)))
    w=np.pi*1.05*ss(f,121,152); da=lambda t:abs((t-E0+np.pi)%(2*np.pi)-np.pi); dz=np.clip((w-np.abs((A.ravel()-E0+np.pi)%(2*np.pi)-np.pi))/.35,0,1)*(f>120); setc(ZO,ZC0*(1-.75*dz)[:,None]+(.75*dz)[:,None]*A_([.96,.74,.50]))
    for o,t in CG: g=np.clip((w-da(t))/.22,0,1) if f>120 else 0; put(o,CP+A_([(R-.075+.07*g)*math.cos(t),YF-CP[1]-.03,(R-.075+.07*g)*math.sin(t)]),s=float(1-g)+1e-3,hide=g>.98)
    for o,t,v_ in CD: g=np.clip((w-da(t))/.9,0,1) if f>120 else 0; put(o,CP+A_([(R+.03+.42*g)*math.cos(t+.04*v_[0]),YF-CP[1]-.10,(R+.03+.42*g)*math.sin(t+.04*v_[0])]),s=float(1-ss(g,.6,1))+1e-3,hide=g<=0 or g>=1)
    for p,e,ph in CO: d=p-CP; d=d/np.linalg.norm(d); e.location=tuple(p+d*.05*math.sin(f*.05+ph)+d*.25*ss(f,20,120)); 
    for o,t,t0,v_,i in SP:
        u=ss(f,t0,t0+52); d0=5.2; wob=.10*math.sin(f*.25+i); 
        if i==0: R_=d0*(1-u)+(RZ+.11)*u; R_-=(RZ-R+.06)*ss(f,72,118)+.62*ss(f,119,150); tl=1-ss(f,119,131)
        else: R_=d0*(1-u)+(RZ+.11)*u-.20*ss(f,t0+55,t0+95)*(1 if f<125 else 1)+(.55+.9*abs(v_[0])*.5)*ss(f,150+6*abs(v_[1]),200) ; tl=1
        th=t+wob*(1-u)*.5; c=A_([math.cos(th),0,math.sin(th)]); act=1 if f<128 else max(.25,1-(f-128)/60.); beat(o,ME,f if f<128 else 128+(f-128)*act,i*.19,1.5); put(o,CP+c*R_+A_([0,YF-CP[1]-.16,0]),(0,math.pi-th+.10*math.sin(f*.3+i)*u,0),s=1. if i else (1,1,1)); 
        if i==0: o.scale=(1-.55*ss(f,121,148),)*3; hide(o,f>149)
    pin=CP+A_([math.cos(E0),0,math.sin(E0)])*(R-.62-.0); y=YF-.10; u=ss(f,158,199); cf,cmn=CP+A_([.72,0,.72]),CP+A_([.02,0,.02]); g=ss(f,144,162); pm=A_([pin[0],y,pin[2]])*(1-u)+A_([cmn[0]-.22,y,cmn[2]-.12])*u; pf=A_([cf[0],y,cf[2]])*(1-u)+A_([cmn[0]+.24,y,cmn[2]+.14])*u; g2=ss(f,128,152); put(PM,pm,s=max(g,1e-3),hide=g<.02); put(PF,pf,s=max(.42+.58*g2,1e-3))
    for o,m,v_ in CHR: b=pm if m else pf; s_=g if m else .42+.58*g2; put(o,b+A_([.17*v_[0],-.16,.17*v_[2]])*s_,(0,v_[1]*3+f*.01,0),s=max(s_,1e-3)*.8,hide=s_<.05)
