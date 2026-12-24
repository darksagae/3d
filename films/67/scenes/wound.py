# skin and muscle of the leg, cut open. MODE=bite: the tooth goes in (4-48), out (58-92), virus stays in the muscle (to 200)
# MODE=wash: water and soap tear the viruses open and carry them out (10-160), iodine (172-215). MODE=shot: needle (4-40), antibodies hold the viruses (44-130), the body's own follow (140-215)
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','bite'); r=R3(9); TOP=2.55; ZB=-1.7; BOT=-6.4; YW=1.25
def W(z,w): return w*np.clip((z-ZB)/(TOP-ZB),0,1.2)**.55
def disp(V,w,s): V=V.copy(); V[:,0]+=s*W(V[:,2],w)*np.sqrt(np.clip(1-(V[:,1]/YW)**2,0,1))*np.exp(-np.abs(V[:,0])/.95); return V
def top(x,y): return TOP+.05*np.sin(x*1.3+1)+.05*nz(np.stack([np.ravel(x),np.ravel(y)],-1),1.2,2).reshape(np.shape(x))
def laycol(P):
    x,z=P[:,0],P[:,2]; d=TOP-z+.10*nz(P[:,[0,2]],1.1,5); n=nz(P[:,[0,2]],3.,6); c=np.tile(A_([.13,.055,.032]),(len(P),1)); c=paint(c,sm((d-.26-.10*np.sin(x*7))/.05),(.70,.36,.30)); c=c*(1+.10*n)[:,None]
    fat=sm((d-1.35)/.12)*(1-sm((d-2.55)/.10)); L=nz(P[:,[0,2]],2.6,11); c=paint(c,fat,mix((.86,.66,.28),(.96,.82,.46),np.clip(.5+.6*L,0,1)))
    mu=sm((d-2.55)/.10); b=(z+.10*np.sin(x*.9))/.42; e=np.abs((b%1)-.5)*2; st=.5+.5*np.sin(x*44+3*np.floor(b)); m=mix((.50,.08,.065),(.66,.15,.12),st*.8); m=m*(1-.45*sm((e-.80)/.2))[:,None]; return paint(c,mu,m)
SM_=vmat('wsk',rough=.5,bump=.22,ns=10,coat=.25,mott=.06); S=[]
for s in (1,-1):
    x=np.r_[np.linspace(0,1.2,60),np.linspace(1.24,4.6,110)]; z=np.linspace(0,1,300)
    X,Z=np.meshgrid(x,z,indexing='ij'); t=top(X*s,0*X); Zz=BOT+(t-BOT)*Z; d=TOP-Zz; b=(Zz+.10*np.sin(X*s*.9))/.42; Y=-.13*np.sqrt(np.clip(1-((b%1)*2-1)**2,0,1))*sm((d-2.6)/.12)-.06*np.clip(nz(np.stack([X.ravel()*s,Zz.ravel()],-1),2.6,11).reshape(X.shape),-1,1)*sm((d-1.35)/.1)*(1-sm((d-2.5)/.1)); V=np.stack([X*s,Y,Zz],-1).reshape(-1,3); S.append((cmesh('f',V,grid(170,300)[:,::s],laycol(V),SM_),V,s))
    y=np.linspace(0,6,60); X,Yy=np.meshgrid(x,y,indexing='ij'); V=np.stack([X*s,Yy,top(X*s,Yy)],-1).reshape(-1,3); c=np.tile(A_([.20,.085,.048]),(len(V),1))*(1+.16*nz(V,5,3)+.10*nz(V,14,4))[:,None]; S.append((cmesh('t',V,grid(170,60)[:,::-s],c,SM_),V,s))
    y=YW*np.sin(np.linspace(0,np.pi/2,24)); Yy,Zz=np.meshgrid(y,np.linspace(ZB,top(np.zeros(1),np.zeros(1))[0],70),indexing='ij'); V=np.stack([0*Yy+s*1e-3,Yy,Zz],-1).reshape(-1,3); c=paint(laycol(V)*.75,.75,(.42,.03,.025)); S.append((cmesh('w',V,grid(24,70)[:,::s],c,SM_),V,s))
TP=[k for k,(o,V,s) in enumerate(S) if o.name.startswith('t')]; TC=[None]*len(S)
for k in TP: V=S[k][1]; q=np.zeros(len(V)); TC[k]=np.tile(A_([.20,.085,.048]),(len(V),1))*(1+.16*nz(V,5,3)+.10*nz(V,14,4))[:,None]
nv=F_('nyl',(.92,.76,.36),bump=.25,coat=.35); 
for P,ra in (([(3.0,-.30,-6.8),(2.75,-.34,-5.4),(2.35,-.36,-4.3),(1.75,-.34,-3.55),(1.25,-.30,-3.05)],(.17,.09)),([(2.35,-.36,-4.3),(2.5,-.34,-3.4),(2.3,-.30,-2.6)],(.10,.05)),([(1.75,-.34,-3.55),(1.0,-.34,-3.75),(.35,-.30,-3.6)],(.08,.04))): Q=np.array(kit.spline(P,60)) if hasattr(kit,'spline') else None; from scipy.interpolate import CubicSpline as CS; Q=CS(np.linspace(0,1,len(P)),A_(P))(np.linspace(0,1,60)); inst(tubedr(Q,np.linspace(ra[0],ra[1],60),nv,14)); inst(ball(nv,3,(ra[1]*1.9,ra[1]*1.2,ra[1]*1.6)),P[-1])
BM=bullet_me(.085,.31); FL=ball(F_('frg',(.80,.58,.28)),2,(.07,.02,.05),b=.3); view=std((2.4,-14.6,4.0),(0,0,-1.05),fs=4.,lens=44)
def inw(k,n): q=(k+.5)/n; z=ZB+.05+(TOP-ZB-1.4)*q; return z
VI=[]; NV=56 if MD!='shot' else 34
for k in range(NV):
    if k%3 or MD=='wash': z=r.uniform(ZB+.1,1.4 if MD=='wash' else .3); p=A_([r.uniform(-1,1),-.12-.30*r.uniform(),z]); inside=True
    else: p=A_([r.uniform(-1.2,1.2),-.34,r.uniform(-2.9,-1.7)]); inside=False
    VI.append((inst(BM),p,inside,r.uniform(0,6,3),r.uniform(),r.normal(0,1,3)))
if MD=='bite':
    iv=F_('ivo',(.93,.87,.72),rough=.22,bump=.12,nscale=5,mottled=.12,coat=.6); t=np.linspace(0,1,80); TT=empty(); P=np.column_stack([.85*t**2,0*t,4.4*t]); inst(tubedr(P,.56*np.clip(t,1e-4,1)**.62+.012,iv,36),par=TT); g=ball(F_('gum',(.56,.17,.17),rough=.25,bump=.2,coat=.7),4,(1.1,.95,.75),b=.10,fr=2); inst(g,(.90,.1,4.75),par=TT); [inst(tubedr(np.column_stack([x+.2*t**2,.35+0*t,3.0+1.7*t]),.36*np.clip(t,1e-4,1)**.5+.01,iv,24),par=TT) for x in (-.65,2.05)]; inst(ball(F_('gum'),4,(3.4,1.2,1.1),b=.08,fr=2),(1.0,.9,5.4),par=TT)
    sal=see('sal',(.80,.86,.88),.30,rough=.08,coat=1); SD=[(inst(ball(sal,3,(1,.8,1.25),b=.08),(P[k][0]+.50*t[k]**.62*math.cos(a),-.45*t[k]**.62-.03,P[k][2]),par=TT),0) for k,a in zip(r.integers(8,52,16),r.uniform(-1,1,16))]
    for o,_ in SD: o.scale=(r.uniform(.06,.13),)*3
if MD=='wash':
    wt=see('wat',(.70,.84,.92),.26,rough=.04,coat=1.); wb=ball(wt,2); bb=ball(see('bub',(.92,.94,.97),.30,rough=.05,coat=1.),3); WD=[(inst(wb),r.uniform(),r.uniform(-.16,.16),r.normal(0,1,3),r.uniform(.05,.12)) for _ in range(150)]; BU=[(inst(bb),r.uniform(),r.normal(0,1,3),r.uniform(.07,.20)) for _ in range(120)]; FR=[(inst(FL),k%NV,r.normal(0,1,3),r.uniform(0,6,3)) for k in range(NV*3)]; ST=[None]
if MD=='shot':
    stl=F_('stl',(.72,.74,.78),rough=.2,bump=0,mottled=0,coat=.2); stl.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.95; ND=empty(); inst(tubedr([[0,0,.0],[0,0,.10],[0,0,.30],[0,0,8]],A_([.004,.045,.085,.085]),stl,16),par=ND); inst(tubedr([[0,0,5.0],[0,0,5.05],[0,0,6.2],[0,0,6.25]],A_([.09,.26,.32,.32]),F_('hub',(.30,.55,.80),coat=.4),20),par=ND); ND.rotation_euler=(math.radians(16),math.radians(27),0); TIP=A_([.55,-.62,-1.35])
    def yab(col,s=1.): 
        n=f'ab{col}'; V=[];F=[];o=0
        for q in ([[0,0,-.17],[0,0,0]],[[0,0,0],[.12,0,.13]],[[0,0,0],[-.12,0,.13]]):
            me=tubed(q,.030,F_(n,col,coat=.4),7); v=A_([w.co[:] for w in me.vertices]); f=[list(p.vertices) for p in me.polygons]; V.append(v); F+= [[i+o for i in p] for p in f]; o+=len(v)
        T=[t for p in F for t in ([p[0],p[1],p[2]],[p[0],p[2],p[3]])] if len(F[0])==4 else F; return data(np.vstack(V),A_([t[:3] for t in T]),F_(n))
    Y1,Y2=yab((.30,.62,.86)),yab((.96,.76,.26)); AB=[(inst(Y1),k%NV,2*np.pi*(k//NV)/4+r.uniform(-.3,.3),r.uniform(),r.normal(0,1,3)) for k in range(NV*4)]; FA_=[(inst(Y1),A_([r.uniform(-2.2,2.2),-.42,r.uniform(-3.0,.2)]),r.uniform(0,6),r.uniform(),r.normal(0,1,3)) for _ in range(46)]
    PL=[plasma(.42,k+4,l=4) for k in range(3)]; PP=[A_([-2.35,-.55,-3.9]),A_([-1.45,-.55,-4.6]),A_([-2.5,-.55,-2.75])]; OW=[(inst(Y2),k%3,A_([r.uniform(-1.6,1.4),-.55,r.uniform(-3.0,.4)]),r.uniform(0,6),r.uniform(),r.normal(0,1,3)) for k in range(60)]
def frame(f):
    if MD=='bite': w=.46*ss(f,8,48)*(1-.74*ss(f,60,96))-.05*ss(f,120,190); z0=6.4-7.75*ss(f,4,48)+8.6*ss(f,58,94); put(TT,(0,-.12,z0),(0,-.06,0))
    elif MD=='wash': w=.40
    else: w=.24
    for o,V,s in S: setv(o,disp(V,w,s))
    for k,(o,p,ins,rt,q,v) in enumerate(VI):
        x=p[0]*W(p[2],w)*.72 if ins else p[0]; e=A_([x,p[1],p[2]]); s=1.; h=False
        if MD=='bite':
            t0=30+26*q; u=ss(f,t0,t0+30); st=A_([.10*p[0]+.12*(z0+1.6),-.55,z0+.6+1.6*q]); g=ss(f,100+40*q,196) if k%2 else 0; far=A_([1.15*np.sign(v[0])*abs(v[0])**.5*.9+.3,-.36,-2.3-.75*q]); e=e*(1-g)+far*g; e=st*(1-u)+e*u; h=f<16+10*q; e=e+A_([.03*math.sin(f*.13+q*6),0,.03*math.cos(f*.11+q*6)])
        if MD=='wash': t0=34+100*(1-(p[2]-ZB)/3.2)*.8+22*q; u=ss(f,t0,t0+10); s=1-u; e=e+.03*v*math.sin(f*.5+q*6); h=u>.97; VI[k][3][0]=rt[0]
        if MD=='shot': g=(1-ss(f,40+30*q,70+30*q)); e=e+A_([.05*math.sin(f*.15+q*6),0,.05*math.cos(f*.12+q*5)])*(.15+.85*g)
        put(o,e,(rt[0]*.2,rt[1],rt[2]*.2+.2*math.sin(f*.05+q)),max(s,1e-3),h); VI[k]=(o,p,ins,rt,q,v); o['e']=[float(i) for i in e]
    if MD=='wash':
        on=ss(f,8,22)*(1-ss(f,160,176)); z=np.linspace(0,1,60); 
        if ST[0]: bpy.data.objects.remove(ST[0]); ST[0]=None
        if on>.02: zz=6.6-(6.6-(ZB+.5))*z*min(1,on*1.0) if f<22 else 6.6-(6.6-(ZB+.5))*z; P=np.column_stack([.05*np.sin(z*9-f*.9)+.35*(1-z)**2,-.30+.04*np.cos(z*7-f*.8),zz]); ST[0]=inst(tubedr(P,(.30-.10*z)*on*(1+.10*np.sin(z*22-f*1.3)),wt,18))
        for o,q,x,v,s in WD: b=(f/24.+q)%1; born=f-b*24; a=1 if v[0]>0 else -1; h=born<14 or born>164; p=A_([a*(.25+2.9*b)*(.5+.5*abs(v[1])**.3),-.5-.9*b*abs(v[2])*.5,TOP+.15+1.7*b*(1-b)*2.2*(.6+.4*q)-.5*b]) if v[1]>-.4 else A_([x*2,-.42,ZB+.5+(TOP-ZB)*b]); put(o,p,s=s*(1-.4*b),hide=h)
        for o,q,v,s in BU: b=(f/70.+q)%1; born=f-b*70; h=born<10 or born>122; z=ZB+.5+(TOP-ZB-.30+.45*abs(v[2])*s*5*.5)*min(1,b*1.7); wx=W(np.array(min(z,TOP)),w)*.8; side=max(0,b-.55)*5.; put(o,(np.clip(v[0],-1,1)*wx+np.sign(v[0])*side*(.6+.4*abs(v[1])),-.45-.25*abs(v[2])*.6,z+.05*math.sin(f*.2+q*9)-.25*max(0,b-.6)),s=s*math.sin(math.pi*min(1,.1+b*.9))**.4,hide=h)
        for o,k,v,rt in FR:
            q=VI[k][4]; p=VI[k][1]; t0=40+100*(1-(p[2]-ZB)/3.2)*.8+22*q; b=(f-t0)/34.; e=A_(VI[k][0]['e']); c=float(np.clip(b,0,1)); z=e[2]+(TOP+.4-e[2])*c**1.3; put(o,(e[0]+v[0]*.12*min(1,c*5)+np.sign(v[0])*max(0,c-.7)*7,-.5+.06*v[1],z),rt+f*.1,1.,hide=not 0<b<1)
        io=ss(f,176,210)
        for k in TP: V=S[k][1]; d=np.hypot(V[:,0],V[:,1]*.8); setc(S[k][0],paint(TC[k],io*(1-sm((d-2.3-.3*nz(V,2,3))/.3))*.85,(.62,.20,.004))); S[k][0].data.update()
    if MD=='shot':
        u=ss(f,4,38)*(1-ss(f,134,164)); M=rot(ND.rotation_euler); ax=M[:,2]; put(ND,TIP+ax*6.2*(1-u)); ND.location=tuple(TIP+ax*6.2*(1-u))
        for o,k,a,q,v in AB: t0=46+58*q; u=ss(f,t0,t0+32); e=A_(VI[k][0]['e']); d=A_([math.cos(a),-.25,math.sin(a)]); b=e+d*.215; st=TIP; m=A_([0,-.3,0])+.5*v*A_([1,.2,1]); put(o,st*(1-u)+b*u+m*math.sin(math.pi*u)*.8,(0,math.atan2(-d[0],-d[2])*u+v[0]*3*(1-u),0),min(1,.2+u*2),hide=u<=0)
        for o,p,a,q,v in FA_: t0=50+66*q; u=ss(f,t0,t0+36); put(o,TIP*(1-u)+p*u+A_([.05*math.sin(f*.07+a),0,.05*math.cos(f*.06+a)])*u,(0,a+.3*math.sin(f*.04+a),0),min(1,.2+u*2),hide=u<=0)
        for c,p,k in zip(PL,PP,range(3)): u=ss(f,128+8*k,160+8*k); c.at(p+A_([-3.2,-.3,-.8])*(1-u),(0,.1*math.sin(f*.08+k),0)); hide(c.e,u<=0)
        for o,k,p,a,q,v in OW: t0=164+34*q; u=ss(f,t0,t0+34); put(o,PP[k]*(1-u)+p*u+A_([.05*math.sin(f*.07+a),0,.05*math.cos(f*.06+a)]),(0,a+.3*math.sin(f*.04+a),0),min(1,.1+u*2),hide=u<=0)
    view()
