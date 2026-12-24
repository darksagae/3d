# a mast cell armed with IgE; venom pieces pull two antibodies together; histamine granules burst. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(5); C0=A_([0,0,.35]); R=1.75; c=mastcell(R,5,n=112); c.at(C0)
ie=igY(F_('ige',(.95,.62,.20),coat=.3),1.5); rc=beads([[0,0,-.06],[0,0,.04],[.05,0,.12],[-.05,0,.12]],[.05,.05,.055,.055],F_('fce',(.30,.62,.66),coat=.4),l=2); NI=26; I=[]
for i in range(NI):
    a=2*np.pi*i/NI+.06; b=c.bd[int(a/2/np.pi*219)]; d=A_([math.cos(a),0,math.sin(a)]); p=A_([b[0],-.40*R,b[2]]); inst(rc,p+d*.02,(0,np.pi/2-a,0),1.15,par=c.e); I.append((inst(ie,par=c.e),p,a))
vm=beads([[0,0,0],[.11,0,.04],[-.11,0,.04],[0,.05,.12],[.03,-.03,-.10]],[.12,.09,.09,.09,.08],F_('ven',(.42,.74,.26),bump=.4,coat=.4),l=2); V=[]
for k in range(NI//2):
    a=2*np.pi*(2*k+.5)/NI+.06; b=c.bd[int((a%(2*np.pi))/2/np.pi*219)]; d=A_([math.cos(a),0,math.sin(a)]); V.append((inst(vm),C0+A_([b[0],-.42*R,b[2]])+d*.62,d,14+44*r.uniform(),r.normal(0,1,3)))
FV=[(inst(vm),A_([r.uniform(-3.6,3.6),r.uniform(.5,2.5),r.choice([-1,1])*r.uniform(2.9,5.2)]),r.uniform(0,6,3)) for _ in range(16)]
h=ball(glow('hs',(.98,.30,.56),.35),2); H=[]
for g in c.G:
    for _ in range(4): H.append((inst(h),g[1],g[3],r.normal(0,1,3),r.uniform(.045,.07)))
collagen(60,(-8,8),(1.9,5),(-6.6,6.6),3); view=std((.4,-13.0,1.1),(0,0,.05)); T0=84
def frame(f):
    a_=2*np.pi*f/120; wb=.03*math.sin(a_); c.e.location=tuple(C0+A_([wb,0,wb]))
    for i,(o,p,a) in enumerate(I):
        t0=V[(i//2)%len(V)][3]; k=ss(f,t0+20,t0+40); s_=1 if i%2==0 else -1; a2=a+s_*k*(np.pi/NI*.42); q=A_([math.cos(a2),0,math.sin(a2)])*np.hypot(p[0],p[2]); d=A_([math.cos(a2),0,math.sin(a2)]); put(o,A_([q[0],p[1],q[2]])+d*.36,(0,np.pi/2-a2+.10*math.sin(a_+i)*(1-k)+s_*.18*k,0))
    for o,p,d,t0,v in V: k=ss(f,t0-14,t0+26); put(o,p+(d*2.6+v*.7)*(1-k)+A_([wb,0,wb]),v*(1-k)*2,s=min(1,max(.001,(f-t0+16)/8)),hide=f<t0-15)
    for o,p,rt in FV: put(o,p+.2*A_([math.sin(f*.03+rt[0]),0,math.cos(f*.025+rt[1])]),rt+f*.01)
    c.deform(lambda V_:V_*(1+.0*V_)) if f<0 else None
    for o,p,s,q in c.G: d=p*[1,0,1]; n=d/np.linalg.norm(d); u=ss(f,T0+44*q,T0+20+44*q); put(o,p+n*max(0,R*.99-np.linalg.norm(d))*u,s=s*(1-ss(f,T0+18+44*q,T0+25+44*q))+1e-4)
    for o,p,q,v,s in H: d=p*[1,0,1]; n=d/np.linalg.norm(d); u=(f-T0-18-44*q)/40; put(o,C0+n*R*.99+A_([0,p[1],0])+(n*2.3+v*.8)*max(u,0)**.75,s=s*min(1,max(u,0)*6+.05),hide=u<=0)
