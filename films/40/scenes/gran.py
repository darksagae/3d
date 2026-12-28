# the granuloma in section (idea from film 22, rebuilt). MODE:
# form: 0..150 macrophages and T cells gather around the rods, 110..200 the centre dies; hold
# sleep: loop 0..119: a finished wall, a few rods inside, signals keep it standing
# wake: 0..90 T cells leave and the wall thins, 40..150 the centre melts and rods multiply, 130..240 it empties into an airway and leaves a cavity
# heal: 0..110 the rods disappear, 60..220 the hole shrinks and fibres close it
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','sleep'); r=R3(9); O0=A_([-.25,0,.35]) if MD in('wake','heal') else A_([0,0,.45]); AB=math.radians(48)
ep=F_('ep',(.80,.54,.56),bump=.3,nscale=5); epc=F_('epc',(.92,.70,.68),rough=.55,bump=.25); cells=[]
bk=obj(A_([[-12,5,-14],[12,5,-14],[12,5,14],[-12,5,14]],float),A_([[0,1,2,3]]),F_('bk',(.52,.23,.21),bump=.6,nscale=1.2,mottled=.4,coat=0,rough=.9)); collagen(40,(-7,7),(1.8,4.2),(-6,6),3,r=(.02,.05),col=(.84,.60,.54))
def giant(k): return Cell(.80,20+k,mem=ep,cyt=epc,nuc=[(.62*math.cos(q),.62*math.sin(q),.15,.12,q) for q in np.linspace(-1.9,1.9,12)],rough=.07,l=4)
def epi(k): return Cell(.42,k,mem=ep,cyt=epc,nuc=((0,0,.52,.25,0),),squash=(1.45,1,.80),rough=.07,l=3)
GP=[]
for k,a in enumerate((1.9,3.5,5.35)): p=A_([1.92*math.cos(a),-.25,1.92*math.sin(a)]); GP.append(p); cells.append((giant(k),p,a,'g'))
P=[]
for _ in range(9000):
    a,q=r.uniform(0,2*np.pi),r.uniform(1.42,2.62); p=A_([q*math.cos(a),r.uniform(-.15,.2),q*math.sin(a)])
    if all(np.hypot(*(p-g)[[0,2]])>1.05 for g in GP) and all(np.hypot(*(p-u)[[0,2]])>.53 for u in P): P.append(p); cells.append((epi(len(P)*7),p,a,'e'))
    if len(P)>=52: break
L_=[]
for _ in range(9000):
    a,q=r.uniform(0,2*np.pi),r.uniform(2.78,3.55); p=A_([q*math.cos(a),r.uniform(-.25,.2),q*math.sin(a)])
    if all(np.hypot(*(p-u)[[0,2]])>.45 for u in L_): L_.append(p); cells.append((lymphocyte(.235,len(L_)*3,l=3),p,a,'l'))
    if len(L_)>=64: break
# centre: dry cheese; its melted twin; the hollow behind it
v,f_=ico(5); nec=F_('nec',(.88,.80,.62),rough=.8,bump=.9,nscale=5,coat=0,mottled=.30); sh=(1+.09*nz(v,3.5,2)+.05*nz(v,10,3))[:,None]; core=obj(v*A_([1.30,.62,1.30])*sh,f_,nec); liq=F_('liq',(.86,.74,.36),rough=.16,bump=.25,nscale=3,coat=1.,mottled=.25)
kb=v[:,1]>-.02; cav=obj(v,f_[kb[f_].all(1)][:,::-1],F_('cav',(.40,.13,.11),bump=.8,nscale=4,mottled=.4,coat=.35)); an=np.linspace(0,2*np.pi,161); cr=np.column_stack([np.cos(an),0*an,np.sin(an)]); cw=(1+.07*nz(cr,3.2,6))[:,None]; b9=np.linspace(0,2*np.pi,9); CRM=obj(np.zeros((161*9,3)),grid(161,9),F_('crm',(.90,.80,.52),bump=.6,nscale=7,coat=.5))
ro=tbrod(.17,.032,.03); NR=dict(form=16,sleep=9,wake=150,heal=40)[MD]; RO=[(inst(ro),r.uniform(0,2*np.pi),r.uniform(0,1)**.5,r.uniform(0,np.pi),r.uniform(),r.normal(0,1,3)) for _ in range(NR)]
sg=ball(glow('ifn',(.30,.80,1.),.45),2,(.040,)*3); SG=[(inst(sg),r.uniform(0,2*np.pi),r.uniform(),r.uniform(1.6,2.4),r.normal()) for _ in range(90 if MD in('sleep','form') else 40)]
if MD in('wake','heal'):   # small airway, cut open, that comes to lie against the wall
    d=A_([math.cos(AB),0,math.sin(AB)]); n=A_([-d[2],0,d[0]]); aw=F_('awl',(.90,.52,.46),bump=.35,nscale=4,coat=.6); s=np.linspace(2.55,11,90); A2=np.linspace(0,np.pi,30); RR=.62+.03*np.sin(s*7); obj((O0+d*s[:,None]+A_([0,-.10,0]))[:,None].repeat(30,1).reshape(-1,3)+(RR[:,None,None]*(np.cos(A2)[None,:,None]*n+np.sin(A2)[None,:,None]*A_([0,1,0]))).reshape(-1,3),grid(90,30),aw)
    for k in (1,-1): tube(O0+d*s[:,None]+A_([0,-.10,0])+n*(k*(RR+.07))[:,None],.085,F_('awr',(.96,.70,.62),coat=.4),9); [inst(ball(F_('car',(.80,.86,.88),bump=.1,coat=.4),3,(.30,.12,.09)),O0+d*x+n*k*.86+A_([0,-.05,0]),(0,-AB,0)) for x in np.arange(3.6,8,.85)]
    PUS=[(inst(ball(liq,3,b=.12,seed=i)),r.uniform(134,214),r.normal(0,1,3),r.uniform(.13,.27)) for i in range(46)] if MD=='wake' else []; o2=O2(.055); AI=[(inst(o2),r.uniform(0,6.28),r.uniform(0,1)**.5,r.uniform(0,1),r.normal(0,1,3)) for _ in range(34)]
FIB=[(obj(np.zeros((60*7,3)),grid(60,7),F_('fib',(.95,.80,.72),rough=.5,bump=.2)),r.uniform(0,2*np.pi),r.uniform(.5,1.),r.uniform(.9,2.0),r.uniform(-.5,.5),r.uniform(.020,.045)) for _ in range(58)] if MD=='heal' else []; b7=np.linspace(0,2*np.pi,7)
CAPS=[tube(O0+np.column_stack([np.cos(an)*q*(1+.015*np.sin(an*5+q*9)),0*an+y,np.sin(an)*q*(1+.015*np.sin(an*5+q*9))]),w,F_('cap',(.92,.74,.66),bump=.2),7) for q,y,w in ((3.78,.05,.05),(3.90,-.05,.04),(4.02,.1,.06),(4.12,0,.035))] if MD in('sleep',) else []
view=std((.4,-13.4,1.4),(0,0,.25),fs=30.)
def frame(f):
    cy=2*np.pi*f/60.; W=MD=='wake'; H=MD=='heal'
    dead=dict(form=ss(f,105,195),sleep=1.,wake=1.,heal=0.)[MD]; melt=ss(f,36,120) if W else 0.; emp=ss(f,136,222) if W else (1. if H else 0.); hl=ss(f,60,215) if H else 0.; gro=1+.42*(ss(f,40,150) if W else (1-0.) if H else 0.)
    Rc=1.30*gro*(1-.80*hl)
    core.data.materials[0]=liq if melt>.02 else nec
    if W: a_=np.arctan2(v[:,2],v[:,0]); dA=np.abs(np.angle(np.exp(1j*(a_-AB)))); ton=ss(f,96,136)*(1-.6*ss(f,205,226)); k=1+.95*ton*np.exp(-(dA/.30)**2)*np.clip(np.hypot(v[:,0],v[:,2]),0,1)**3; wob=1+.02*melt*np.sin(cy*2+a_*4); lev=(1-.80*emp); V=v*A_([Rc,.62*(1-.55*emp),Rc])*(sh*(1-melt)+melt*(1+.03*nz(v,3.5,2))[:,None])*(k*wob)[:,None]; V[:,2]=np.where(V[:,2]>-Rc+2*Rc*lev,-Rc+2*Rc*lev+.03*np.sin(V[:,0]*4+cy),V[:,2]) if emp>.02 else V[:,2]; V[:,1]+=.35*emp; setv(core,V+O0)
    elif H: core.hide_render=True
    else: setv(core,v*A_([Rc,.62,Rc])*sh*max(dead,.02)+O0+A_([0,.0,0])); core.hide_render=dead<.03
    cav.hide_render=CRM.hide_render=not(W and f>60 or H and hl<.985)
    if not cav.hide_render: setv(cav,v*A_([Rc*1.02,.9*Rc/1.3,Rc*1.02])*(1+.07*nz(v,3.2,6)*0)[:,None]+O0+A_([0,.06,0])); q=cr*Rc*1.03*(cw if 1 else 1); setv(CRM,(q[:,None]+O0+A_([0,.02,0])+.09*max(1-hl,.1)*(np.cos(b9)[None,:,None]*cr[:,None]+np.sin(b9)[None,:,None]*A_([0,1,0])[None,None])).reshape(-1,3))
    for i,(c,p,a,t) in enumerate(cells):
        q=np.hypot(p[0],p[2]); dr=A_([math.cos(a),0,math.sin(a)]); mv=.025*A_([math.sin(cy+i),0,math.cos(cy+i*2)]); rot=-a if t=='g' else -a+np.pi/2 if t=='e' else 0; s=1.; hd=False
        if t=='g': rot=-a+np.pi
        pos=p+mv
        if MD=='form': t0=(i*7%29)*1.5+dict(g=52,e=6,l=70)[t]; u=ss(f,t0,t0+62); pos=p+mv+dr*(1-u)*6.2+A_([-dr[2],0,dr[0]])*(1-u)*math.sin(i)*1.3; hd=u<=0
        if W or H:
            out=(gro-1)*1.30*.92*(1-hl) -.80*1.30*hl*.95 if W is False else (gro-1)*1.30*.92; da=abs(np.angle(np.exp(1j*(a-AB)))); 
            op=(ss(f,92,134) if W else 1-.9*hl); side=np.sign(np.angle(np.exp(1j*(a-AB)))) or 1; aa=a+side*op*.46*math.exp(-(da/.42)**2); dr2=A_([math.cos(aa),0,math.sin(aa)]); pos=O0*0+dr2*(q+out)+A_([0,p[1],0])+mv
            if t=='l':
                go=(i*13%64)/64.; k=ss(f,4+go*70,60+go*70) if W else (0. if go>.72 else ss(f,60+go*60,110+go*60)); lv=(go<.72) if W else (go<.72)
                if W and lv: pos=pos+dr*5.*k; hd=k>=.99
                if H and lv: pos=pos+dr*5.*(1-k); hd=k<=0
            if t=='e' and W: go=(i*17%52)/52.; 
        c.at(O0+pos,(0,rot+.05*math.sin(cy+i),0),s); hide(c.e,hd)
    for o,a,q,ro_,u,vv in RO:
        if MD=='form': p=O0+A_([.55*q*math.cos(a),-.72-.02*u,.55*q*math.sin(a)]) if dead>.5 else O0+A_([.55*q*math.cos(a),-.30-.45*ss(f,105,150),.55*q*math.sin(a)]); hd=False
        elif MD=='sleep': p=O0+A_([.85*q*math.cos(a),-.70+.18*q*q,.85*q*math.sin(a)]); hd=False
        elif W:
            on_=u<.07 or f>44+u*88; hd=not on_; g=ss(f,44+u*88,60+u*88) if u>=.07 else 1; p=O0+A_([Rc*.88*q*math.cos(a),-.70*(1-.45*emp)+.30*q*q+.35*emp,Rc*.88*q*math.sin(a)]); zl=O0[2]-Rc+2*Rc*(1-.80*emp)
            if emp>.02 and p[2]>zl:   # carried out with the pus
                k=min(1,max(0,(f-(150+60*(1-(p[2]-O0[2]+Rc)/(2*Rc))))/30.)); p=p*(1-k)+(O0+d*(3.4+u*2)+A_([0,-.35,0]))*k; hd=hd or k>=1
        else: p=O0+A_([Rc*.92*math.cos(a),-.05,Rc*.92*math.sin(a)]); g=1-ss(f,8+u*85,26+u*85); hd=g<=.01
        gg=g if (W or H) else 1; put(o,p+A_([.02*math.sin(cy+a),0,.02*math.cos(cy+a)]),(0,ro_+.15*math.sin(cy+a)*(1 if W else .3),0),s=max(gg,1e-3)*(1.25 if W or H else 1.35),hide=hd)
    for o,a,u,q0,w in SG:
        k=(u+f/60.)%1; act=dict(form=ss(f,100,150),sleep=1.,wake=1-ss(f,0,70),heal=0)[MD]; q=3.15-(3.15-q0)*k; put(o,O0+A_([q*math.cos(a+.1*math.sin(k*5+w)),-.62,q*math.sin(a+.1*math.sin(k*5+w))]),s=max(min(k*6,(1-k)*6,1)*act,1e-3),hide=act<.02)
    if W or H:
        for o,t0,vv,s in (PUS if W else []): k=(f-t0)/44.; x=1.2+7.2*max(k,0)**1.25; put(o,O0+d*x+n*.26*np.clip(vv[0],-1.4,1.4)*min(1,x/2.5)+A_([0,-.25+.12*vv[1],0]),(k*4,vv[2],k*3),s=(s*1.35,s,s),hide=k<=0 or k>1)
        for o,a,q,u,vv in AI:
            en=ss(f,196,232) if W else 1.; br=math.sin(cy)
            if u<.40: x=3.2+u*9+.5*br; p=O0+d*x+n*.42*q*math.cos(a)+A_([0,-.15,0]); hd=False
            else: p=O0+A_([Rc*.75*q*math.cos(a),-.02,Rc*.75*q*math.sin(a)+.05*br])*A_([1,1,1]); hd=en<.02+u*.6 or (H and hl>.80); 
            put(o,p,vv+.5*np.sin(cy+vv),s=max(ss(en,.02+u*.6,.3+u*.6),1e-3) if (W and u>=.4) else (1-hl*.6 if H and u>=.4 else 1.),hide=hd)
    for o,a,w0,L,y,rr in FIB:   # threads of scar draw across the hole
        g=ss(f,70+60*(w0-.5)*2,170+60*(w0-.5)*2-20); t=np.linspace(-1,1,60); R1=1.9*(1-.35*hl); off=y*1.6*(1-.4*hl); X=t*R1*L*.62*g; Zz=off+.10*np.sin(t*5+a*3)+.12*np.cos(t*2+a); C=O0+np.column_stack([X*math.cos(a)-Zz*math.sin(a),-.42-.12*np.cos(t*1.4)+0*t,X*math.sin(a)+Zz*math.cos(a)]); w=rr*max(g,.001); setv(o,(C[:,None]+w*(np.cos(b7)[None,:,None]*A_([-math.sin(a),0,math.cos(a)])[None,None]+np.sin(b7)[None,:,None]*A_([0,1,0])[None,None])).reshape(-1,3)); o.hide_render=g<.02
