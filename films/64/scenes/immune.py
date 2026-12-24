# skin under the microscope. MODE=tt: defence cells wall the germs in (0-110), the germs die (100-170), the small nerve beside it is damaged (150-210).
# MODE=ll: macrophages fill with fat and living rods (0-120); then type two reaction: complexes settle in a vessel, neutrophils come (140-235)
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','tt'); r=R3(8); collagen(46,(-6,6),(1.6,3.4),(-7.5,7),2,r=(.03,.08)); view=std((2.6,-15.,2.0),(0,0,-.6),fs=3.,lens=44)
def pack(n,R,cx,cz,d,seed,ex=()):   # even, close packing
    q=R3(seed); P=[]
    for k in range(30000):
        w,a=R*q.uniform()**.5,q.uniform(0,6.283); p=(cx+w*math.cos(a),cz+w*math.sin(a))
        if all(math.hypot(p[0]-x,p[1]-z)>d for x,z in P) and all(math.hypot(p[0]-x,p[1]-z)>e for x,z,e in ex): P.append(p)
        if len(P)>=n: break
    return P
if MD=='tt':
    C0=(-.55,.55); G=inst; gi=Cell(1.0,4,mem=F_('gm',(.74,.42,.52),bump=.35),cyt=F_('gc',(.88,.62,.68),rough=.55),nuc=tuple((.70*math.cos(q),.70*math.sin(q),.15,.12,.3) for q in np.linspace(-2.6,1.4,11)),rough=.05,l=5)
    MP=[(p,macrophage(.55,k%5+3,l=4,feet=(((.9,-.1,.3*(k%3-1)),.28,.08),((-.8,0,.4),.22,.07)))) for k,p in enumerate(pack(17,2.15,*C0,.93,5,((*C0,1.38),)))]
    LP=[]; 
    for k in range(44): a=2*np.pi*k/44+r.normal(0,.05); w=2.85+.42*(k%2)+r.uniform(0,.22); LP.append(((C0[0]+w*math.cos(a),C0[1]+w*1.02*math.sin(a)),lymphocyte(.23,k%5+2,l=3)))
    RD=[(inst(lep(.20,.045,.03)),r.normal(0,.42,2),r.uniform(0,6),.98 if k<2 else r.uniform()) for k in range(13)]
    # small nerve: three wrapped fibres
    nx=2.62; NF=[]; ax=F_('nax',(.45,.52,.76),coat=.3); my=F_('nmy',(.92,.80,.55),coat=.35,mottled=.2); z=np.linspace(-9,8,120)
    for k,dx in enumerate((-.24,.02,.27)): 
        P=np.column_stack([nx+dx+.12*np.sin(z*.8+k*.2),-.10*k+.1+0*z,z]); inst(tubed(P,.055,ax,10)); 
        for j,z0 in enumerate(np.arange(-8.6,8,1.35)): q=np.linspace(z0,z0+1.27,30); e=np.minimum(q-z0,z0+1.27-q).clip(0,.16)/.16; c=A_([nx+dx+.12*math.sin((z0+.63)*.8+k*.2),-.10*k+.1,z0+.63]); NF.append((inst(tubedr(np.column_stack([nx+dx+.12*np.sin(q*.8+k*.2),-.10*k+.1+0*q,q])-c,.062+.072*np.sqrt(e),my,14)),c,k,j,r.normal(0,1,3)))
    sg=glow('sg',(1.,.88,.45),2.5); SG=[inst(ball(sg,2,(.10,.09,.24))) for _ in range(3)]
    NL=[(lymphocyte(.23,k%4+2,l=3),A_([nx+(-.42 if k%3 else .50),-.38,z0]),k) for k,z0 in enumerate(np.linspace(-1.5,2.4,10))]
    def frame(f):
        gi.at((C0[0],-.12,C0[1]),(0,.04*math.sin(f*.05),0),.25+.75*ss(f,24,92)); hide(gi.e,f<24)
        for k,(p,c) in enumerate(MP): a=math.atan2(p[1]-C0[1],p[0]-C0[0]); u=ss(f,1.5*k-14,1.5*k+52); w=5.5*(1-u); c.at((p[0]+w*math.cos(a),-.2-.5*(1-u),p[1]+w*math.sin(a)),(0,.08*math.sin(f*.09+k)+.8*(1-u),0))
        for k,(p,c) in enumerate(LP): a=math.atan2(p[1]-C0[1],p[0]-C0[0]); t0=30+(k*7)%44; u=ss(f,t0-12,t0+36); w=5.5*(1-u); c.at((p[0]+w*math.cos(a),-.28-.5*(1-u),p[1]+w*math.sin(a)),(0,k+.1*math.sin(f*.12+k),0)); hide(c.e,u<=0)
        for o,q,a,l in RD: d=ss(f,96+60*l,122+60*l) if l<.97 else 0; m=1-.45*ss(f,30,90); put(o,(C0[0]+q[0]*m*(1.5),-.62-.1*l,C0[1]+q[1]*m*1.5),(0,a+.15*math.sin(f*.05+a*3),0),max(1-d,1e-3),hide=d>.97)
        for o,c,k,j,v in NF: z0=c[2]; d=0. if not -2.2<z0<3.2 else ss(f,158+6*k+4*abs(z0-.5),192+6*k+4*abs(z0-.5)); put(o,c+A_([.22*v[0],-.18*abs(v[1]),.10*v[2]])*d,v*.35*d,(1-.55*d,1-.55*d,1-.35*d))
        for k,o in enumerate(SG): z1=-7+15*((f/46.+k*.33)%1); c=z1>-1.6 and f>172+4*k; put(o,(nx+(-.24,.02,.27)[k]+.12*math.sin(z1*.8+k*.2),-.10*k-.06,z1),hide=bool(c))
        for c,p,k in NL: u=ss(f,128+3*k,160+3*k); s0=A_([C0[0]+2.9,-.7,C0[1]+.5*(p[2]-.5)]); c.at(s0*(1-u)+p*u,(0,k+.1*math.sin(f*.2+k),0),max(1e-3,min(1,u*4))); hide(c.e,u<=0)
        view()
else:
    VZ=-2.55; vac=ball(F_('fat',(.96,.88,.74),rough=.2,bump=.05,coat=.6),3,(1,.7,1)); MP=[]; rod_=lep(.21,.042,.03)
    P=[p for p in pack(16,3.6,0,1.05,1.62,12) if p[1]>-1.55 and abs(p[0])<2.95]
    for k,p in enumerate(P):
        c=Cell(.86,k%6+2,mem=F_('fm',(.80,.58,.56),bump=.3),cyt=F_('fc',(.93,.80,.72),rough=.5),nuc=((-.42,.40,.24,.20,.4),),rough=.05,l=4,gran=()); V_=[]; Q=[]
        for _ in range(4000):
            w,a=.74*r.uniform()**.5,r.uniform(0,6.28); q=(w*math.cos(a),w*math.sin(a)); s=r.uniform(.07,.15)
            if math.hypot(q[0]+.36,q[1]-.34)<.24+s or math.hypot(q[0]-.12,q[1]+.14)<.27+s: continue
            if all(math.hypot(q[0]-x,q[1]-z)>(s+t)*.98 for x,z,t in Q): Q.append((*q,s))
            if len(Q)>16: break
        V_=[(inst(vac,(x,-.29,z),par=c.e),s,r.uniform()) for x,z,s in Q]; B=[]
        for j in range(9): B.append((inst(rod_,(.12+r.normal(0,.07),-.36-.02*j,-.14+.052*(j-4)),(r.normal(0,.12),.35+r.normal(0,.14)+k,0),par=c.e),j))
        MP.append((p,c,V_,B))
    FR=[(inst(rod_),A_([r.uniform(-3.1,3.1),-.5,r.uniform(-1.2,4.4)]),r.uniform(0,6),r.uniform()) for _ in range(22)]; TL=[(lymphocyte(.25,k+2,l=3),p) for k,p in enumerate(((-2.95,3.9),(2.9,-.95),(-3.0,-1.2),(3.05,3.1)))]
    T=Tube((-7,7),z=VZ,y=.5,n=26,Rc=.30,sp=1.6,seed=3); ig=F_('igg',(.95,.76,.28),coat=.4)
    def ab(): e=empty(); [inst(tubed(q,.032,ig,6),par=e) for q in ([[0,0,-.17],[0,0,0]],[[0,0,0],[.12,0,.13]],[[0,0,0],[-.12,0,.13]])]; return e
    fr=ball(F_('frag',(.74,.16,.30)),2,(.065,.05,.05),b=.2); CX=[]
    for k in range(34): e=ab(); inst(fr,(.13,0,.17),par=e); inst(fr,(-.13,0,.17),r.uniform(0,6,3),par=e); CX.append((e,r.uniform(-3.1,3.1),r.choice([-1,1]),r.uniform(),r.normal(0,1,3)))
    NE=[(neutrophil(.40,k%5+1,l=4),x,k) for k,x in enumerate((-2.7,-1.9,-1.0,-.15,.75,1.55,2.4,2.95,-2.3,1.1))]; haze=inst(ball(soft('red',(.80,.10,.06),.30,2.6),4,(5.2,.5,1.9)),(0,1.3,VZ)); hm=bpy.data.materials.get('red')
    def frame(f):
        T.set(lambda x:.62+0*x if hasattr(x,'shape') else .62,f)
        for k,(p,c,V_,B) in enumerate(MP):
            u=ss(f,2*k-20,2*k+30); g=ss(f,18+2.5*k,92+2.5*k); a=math.atan2(p[1]-1,p[0]+.01); w=3.5*(1-u); c.at((p[0]+w*math.cos(a),-.1-.6*(1-u),p[1]+w*math.sin(a)),(0,.05*math.sin(f*.05+k),0),.70+.30*g)
            for o,s,q in V_: b=float(np.clip((g-.75*q)/.25,0,1)); o.scale=(max(s*b,1e-3),)*3; hide(o,b<=.01)
            for o,j in B: b=1. if j in (3,4) and u>.6 else float(np.clip((g-.1-.09*j)/.12,0,1)); o.scale=(max(b,1e-3),)*3; o.hide_render=b<=.01
        for o,p,a,q in FR: b=ss(f,-10+40*q,10+40*q)*(1-.0); put(o,p+A_([.08*math.sin(f*.04+a),0,.08*math.cos(f*.05+a)]),(0,a,0),max(b,1e-3))
        for c,p in TL: c.at((p[0]+.08*math.sin(f*.05+p[0]),-.3,p[1]+.08*math.cos(f*.04)),(0,.05*math.sin(f*.06),0))
        for e,x,s,q,v in CX:
            t0=134+34*q; u=ss(f,t0,t0+34); en=A_([x,.30-.42*abs(v[1])*.4-.25,VZ+s*(.50+.05*v[2]*.3)]); st=A_([x-6.5*(1 if q<.5 else 1),.05,VZ+.25*v[2]*.5]); put(e,st*(1-u)+en*u,v*2+f*.05*(1-u),hide=u<=0)
        for c,x,k in NE:
            t0=158+4*((k*3)%10); u=ss(f,t0,t0+34); m=ss(f,t0+30,t0+58) if k%2 else 0; s=1 if k%3 else -1; a=A_([x,-.30,VZ+s*.30]); b=A_([x+.2,-.55,VZ+s*1.02]); st=A_([-6.,-.1,VZ]); c.at((st*(1-u)+a*u)*(1-m)+b*m,(0,f*.04*(1-u)+k,0)); hide(c.e,u<=0)
        if hm: 
            b=ss(f,160,215); haze.hide_render=b<=.01; haze.scale=(1,1,.4+.6*b)
        view()
