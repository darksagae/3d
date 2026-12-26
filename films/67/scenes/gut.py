# lining of the gut. MODE=in: poliovirus arrives (0-50), enters (44-84), multiplies, cells burst (90-150), virus leaves with the stool above and into the blood below (150-239)
# MODE=vac: weak vaccine virus grows and leaves antibodies on the surface (0-110); the real virus comes and cannot settle (120-219); antibodies in the vessel close the road
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','in'); r=R3(6); PM=polio_me(.105)
NC_=9; WC=.98; X0=-(NC_-1)/2*WC; BASE=-1.55; TOPZ=.85
me_=F_('ent',(.86,.56,.50),bump=.2,nscale=7,mottled=.12,coat=.35); nm_=F_('enu',(.46,.20,.40),bump=.3,nscale=7); mv=F_('mvl',(.93,.66,.58),bump=.05,coat=.35)
# each cell: a tall block, open at the front, with a brush border
def cellmesh(m,w=WC*.485,z0=BASE,z1=TOPZ,y0=-.55,y1=.60,bul=.05):
    a=np.linspace(0,2*np.pi,72); sq=lambda c:np.sign(c)*np.abs(c)**.32; z=np.linspace(z0,z1,30); e=np.clip(np.minimum(z-z0,z1-z)/.13,0,1); f=.80+.20*np.sqrt(1-(1-e)**2); A,Z=np.meshgrid(a,z,indexing='xy'); k=f[:,None]; V=np.stack([w*k*sq(np.cos(A)),(y0+y1)/2+(y1-y0)/2*k*sq(np.sin(A)),Z],-1); n0=len(V.reshape(-1,3)); V=np.vstack([V.reshape(-1,3),[[0,(y0+y1)/2,z0],[0,(y0+y1)/2,z1]]]); F=grid(30,72); F=np.vstack([F[:,[0,1,2]],F[:,[0,2,3]]]); j=np.arange(71); return data(V,np.vstack([F,np.column_stack([j+1,j,0*j+n0]),np.column_stack([j+29*72,j+1+29*72,0*j+n0+1])]),m)
CM=cellmesh(me_); mvm=tubed([[0,0,0],[0,0,.15],[0,0,.27]],.030,mv,6); NU=ball(nm_,3,(.22,.15,.30),b=.03); CE=[]; INF=[1,3,4,6] if MD=='in' else [2,5]
for i in range(NC_):
    for row,y in ((0,0.),(1,1.25),(2,2.5)):
        x=X0+i*WC+(.12*row); zf=lambda x:-.045*x*x*0
        e=empty((x,y,0)); o=inst(CM,par=e); nu=inst(NU,(0,-.50,-.70),par=e)
        for px in np.linspace(-.40,.40,7):
            for py in np.linspace(-.44,.46,6): inst(mvm,(px,py,TOPZ-.02),(r.normal(0,.05),r.normal(0,.05),0),r.uniform(.9,1.1),par=e)
        if row==0: CE.append((e,o,nu))
# under the lining: loose tissue, lymph cells, a vessel
mem_=F_('bm',(.92,.74,.52),bump=.2); obj(np.stack([np.repeat(np.linspace(-6,6,60)[:,None],14,1),np.repeat(np.linspace(-.6,3.4,14)[None],60,0),BASE-.09+0*np.zeros((60,14))],-1).reshape(-1,3),grid(60,14)[:,::-1],mem_); collagen(34,(-6,6),(.3,2.6),(-5.6,BASE-.3),5)
LY=[(lymphocyte(.33,k+2,l=3),A_([x,-.45,z])) for k,(x,z) in enumerate(((-2.6,-2.25),(-1.75,-2.45),(-.8,-2.2),(.35,-2.5),(1.3,-2.25),(2.3,-2.45),(-2.2,-3.0),(1.9,-3.05)))]; VZ=-4.15; TB=Tube((-7,7),z=VZ,y=.35,n=24,Rc=.31,sp=1.5,seed=4)
def cell(i): return A_([X0+i*WC,0,0])
VR=[]; N0=len(INF)
if MD=='in':
    for k in range(9): VR.append(dict(o=inst(PM),k='go' if k<N0 else 'by',c=INF[k] if k<N0 else 0,t=4*k,v=r.normal(0,1,3),rt=r.uniform(0,6,3)))
    for k in range(230): c=k%N0; VR.append(dict(o=inst(PM),k='new',c=INF[c],t=74+46*r.uniform(),v=r.normal(0,1,3),rt=r.uniform(0,6,3),p=A_([r.uniform(-.37,.37),-.60-.05*r.uniform(),r.uniform(-1.4,.72)]),w=r.choice([0,1,2],p=[.50,.22,.28]),q=r.uniform()))
yb=lambda n,col:F_(n,col,coat=.4)
def ymesh(m,sc=1.):
    V=[];F=[];o=0
    for q in ([[0,0,-.17],[0,0,0]],[[0,0,0],[.12,0,.13]],[[0,0,0],[-.12,0,.13]]):
        me=tubed(A_(q)*sc,.030*sc,m,7); v=A_([w.co[:] for w in me.vertices]); V.append(v)
        for p in me.polygons: l=list(p.vertices); F+= [[l[0]+o,l[i]+o,l[i+1]+o] for i in range(1,len(l)-1)]
        o+=len(v)
    return data(np.vstack(V),A_(F),m)
def yme2(m):   # surface antibody: two joined back to back
    a=ymesh(m,.85); v=A_([w.co[:] for w in a.vertices]); f=A_([list(p.vertices) for p in a.polygons]); u=v+[0,0,.16]; d=u*[1,1,-1]; return data(np.vstack([u,d]),np.vstack([f,f[:,::-1]+len(v)]),m)
if MD=='vac':
    WK=vmat('wk',rough=.45,bump=.15,ns=14,coat=.3,mott=.05); WM=PM.copy(); 
    ca=WM.color_attributes[0]; n=len(ca.data); q=np.zeros(n*4,np.float32); ca.data.foreach_get('color',q); q=q.reshape(-1,4); g=q[:,:3].mean(1,keepdims=True); q[:,:3]=np.clip(g*A_([.55,1.25,.70]),0,1); ca.data.foreach_set('color',q.ravel())
    for k in range(4): VR.append(dict(o=inst(WM),k='go',c=INF[k%2],t=2+6*k,v=r.normal(0,1,3),rt=r.uniform(0,6,3)))
    for k in range(34): VR.append(dict(o=inst(WM),k='new',c=INF[k%2],t=40+24*r.uniform(),v=r.normal(0,1,3),rt=r.uniform(0,6,3),p=A_([r.uniform(-.37,.37),-.62,r.uniform(-1.4,.72)]),w=0,q=r.uniform()))
    IG=yme2(yb('iga',(.95,.74,.24))); IA=[(inst(IG),i,r.uniform(),r.normal(0,1,3)) for i in range(64)]; IC=ymesh(yb('igb',(.34,.64,.88))); IB=[(inst(IC),r.uniform(),r.uniform(-.42,.42),r.uniform(0,6),r.uniform(-.55,.0)) for _ in range(34)]
    PL=[plasma(.36,k+4,l=4) for k in range(4)]; PP=[A_([x,-.62,z]) for x,z in ((-1.95,-2.62),(-.35,-2.75),(1.05,-2.6),(2.35,-2.85))]
    HV=[dict(o=inst(PM),x=x,t=118+7*k,v=r.normal(0,1,3)) for k,x in enumerate((-2.5,-1.55,-.7,.2,1.1,2.0,2.8,-.2))]; HA=[(inst(IG),h,j) for h in range(8) for j in range(4)]
if MD=='vac': BV=[(inst(PM),q,dz,[inst(IC) for _ in range(4)]) for q,dz in ((.05,.12),(.27,-.2),(.48,.18),(.70,-.12),(.90,.15))]
view=std((2.2,-15.2,3.6),(0,0,-.95),fs=4.,lens=44)
def frame(f):
    TB.set(lambda x:.66+0*x if hasattr(x,'shape') else .66,f)
    for c,p in LY: c.at(p+A_([.03*math.sin(f*.06+p[0]),0,.03*math.cos(f*.05+p[0])]),(0,.05*math.sin(f*.05+p[0]),0)); hide(c.e,MD=='vac')
    for i,(e,o,nu) in enumerate(CE):
        if i in INF:
            k=INF.index(i); sw=ss(f,86,122+4*k) if MD=='in' else .35*(ss(f,40,64)-ss(f,84,108)); br=ss(f,124+7*k,150+7*k) if MD=='in' else 0; e.scale=(1+.07*sw-.42*br,1,1+.03*sw-.74*br); e.location[2]=(1-e.scale[2])*(BASE); nu.scale=(1-.45*br,)*3; nu.hide_render=br>.9
    for R in VR:
        o,c=R['o'],cell(R['c']); 
        if R['k'] in('go','by'):
            t=f-R['t']; u=ss(t,0,40); w=ss(t,40,72); s0=A_([-5+1.2*R['v'][0],-.9,3.4+.4*R['v'][1]]); a_=c+A_([.1*R['v'][0],-.62,TOPZ+.36]); b_=c+A_([.1*R['v'][0],-.62,-.1])
            if R['k']=='by': a_=A_([4.5+R['v'][0],-.9,2.6+.4*R['v'][1]]); u=float(np.clip(t/110.,0,1)); w=0
            p=s0*(1-u)+a_*u; p=p*(1-w)+b_*w; put(o,p+.03*R['v']*math.sin(f*.1),R['rt']+f*.02,hide=(R['k']=='go' and t>78) or (R['k']=='by' and t>112))
        else:
            t=f-R['t']; g=ss(t,0,14); p=c+R['p']; v=R['v']; 
            if MD=='in':
                k=INF.index(R['c']); tb=126+7*k+18*R['q']; b=(f-tb)
                if b>0:
                    if R['w']==0: q=min(b/64.,1.4); p=p+A_([v[0]*.5*sm(min(1,q*2))+5.5*max(0,q-.25)**1.5,-.25*abs(v[1]),(2.7+.55*v[2]-p[2])*sm(min(1,q*1.8))])
                    elif R['w']==1: q=ss(b,0,46); p=p*(1-q)+A_([p[0]+.35*v[0],-.75,-2.6+.40*v[2]])*q
                    else: q=ss(b,0,48); tgt=A_([p[0]*.8+.3*v[0],-.05-.12*abs(v[1]),VZ+.34*np.clip(v[2],-1.2,1.2)]); p=p*(1-q)+tgt*q; p=p+A_([.040*max(0,b-48),0,0]); 
                put(o,p+.02*v*math.sin(f*.12+R['q']*9),R['rt'],max(g,1e-3),hide=g<=0 or abs(p[0])>6)
            else: b=(f-76-22*R['q'])/40.; q=float(np.clip(b,0,1)); p=p+A_([v[0]*.4*q+4*max(0,q-.5)**2*4,-.2*q,(2.6+.4*v[2]-p[2])*sm(q)]); put(o,p,R['rt'],max(g*(1-ss(b,.8,1.)),1e-3),hide=g<=0 or b>=1)
    if MD=='vac':
        for c,p,k in zip(PL,PP,range(4)): u=ss(f,52+6*k,84+6*k); c.at(p+A_([0,0,-1.1])*(1-u),(0,.08*math.sin(f*.07+k),0),max(1e-3,u)); hide(c.e,u<=0)
        for o,i,q,v in IA: t0=80+34*q; u=ss(f,t0,t0+34); x=-3.6+7.2*(i+.5)/64; e=A_([x,-.72-.10*abs(v[1]),TOPZ+.50+.16*abs(v[2])]); s0=PP[i%4]; pt=s0*(1-u)+e*u; put(o,pt+A_([.04*math.sin(f*.06+i),0,.04*math.cos(f*.07+i)]),(0,v[0]*1.2+.15*math.sin(f*.05+i),0),max(min(1,u*3),1e-3),hide=u<=0)
        for o,q,dz,a,y in IB: u=ss(f,96+40*q,116+40*q); x=-6+((q*12+f*.045)%12); put(o,(x,y,VZ+dz),(0,a+f*.02,0),max(u,1e-3),hide=u<=0)
        for h,R in enumerate(HV):
            t=f-R['t']; u=ss(t,0,40); w=ss(t,60,104); a_=A_([R['x'],-.95,TOPZ+1.02+.08*R['v'][2]]); p=A_([R['x']-2.5,-1.1,4.4])*(1-u)+a_*u; p=p+A_([4.*w**1.6,0,.9*w])+A_([.03*math.sin(f*.13+h),0,.03*math.cos(f*.12+h)]); put(R['o'],p,(f*.02,h,0),1.35,hide=u<=0); R['p']=p
        for o,h,j in HA: t=f-HV[h]['t']; u=ss(t,26+3*j,48+3*j); a=1.57*j+.6; d=A_([math.cos(a),-.2,math.sin(a)]); p=HV[h]['p']; put(o,(p+d*.36)*u+A_([HV[h]['x']+.3*d[0],-.8,TOPZ+.55])*(1-u),(0,math.atan2(d[0],d[2]),0),.9,hide=u<=0)
        for o,q,dz,Y in BV:   # virus that slipped into the blood is held there too
            u=ss(f,150,162); p=A_([-7+((q*14+(f-150)*.05)%14),-.62,VZ+dz]); put(o,p,(f*.03,q*9,0),1.25*max(u,1e-3),hide=u<=0)
            for j,y in enumerate(Y): w=ss(f,162+4*j,176+4*j); a=1.57*j+.5; d=A_([math.cos(a),-.2,math.sin(a)]); put(y,p+d*(.30+.5*(1-w)),(0,math.atan2(-d[0],-d[2]),0),.85*max(w,1e-3),hide=w<=0)
    view()
