# osteoblast shows RANK ligand; it fits RANK on the young cell; decoys (OPG) or MODE=deno antibodies catch it. 0..160
MD=os.environ.get('MODE','norm'); up=Mem(col=(.42,.52,.78)); lo=Mem(col=(.76,.46,.52)); r=R3(4); kc=F_('rkl',(.95,.60,.12),coat=.35); rc_=F_('rnk',(.16,.50,.46),coat=.35); op=F_('opg',(.50,.36,.72),coat=.35); ab=F_('igg',(.92,.80,.30),coat=.35)
for m,z,s in ((up,2.55,-1),(lo,-2.35,1)):
    for o,*_ in m.o: pass
eu,el=empty((0,0,2.5)),empty((0,0,-2.3)); eu.rotation_euler=(np.pi,0,np.pi)
for o,*_ in up.o: o.parent=eu
for o,*_ in lo.o: o.parent=el
for i,q in enumerate(up.o): q[0].location=(q[1],-q[2],q[3]) if False else (q[1],2.9-q[2]-1.4,q[3])
K_=beads([[0,0,.0],[0,0,.22],[0,0,.44],[.17,0,.70],[-.17,0,.70],[0,.12,.72]],[.08,.08,.08,.19,.19,.19],kc); R_=beads([[0,0,-.4],[0,0,-.15],[0,0,.1],[0,0,.35],[.16,0,.56],[-.16,0,.56],[.24,0,.76],[-.24,0,.76]],[.09,.09,.09,.10,.11,.11,.11,.11],rc_); D_=beads([[0,0,0],[.15,0,.16],[-.15,0,.16],[.24,0,.36],[-.24,0,.36]],[.13,.12,.12,.12,.12],op); Y_=beads([[0,0,-.42],[0,0,-.22],[0,0,-.02],[.16,0,.14],[.30,0,.30],[-.16,0,.14],[-.30,0,.30]],[.10,.10,.10,.10,.12,.10,.12],ab)
XS=[(-2.4,-.9),(-.8,-.8),(.8,-.9),(2.3,-.8),(-1.6,.7),(1.5,.8),(0.,1.9)]; RK=[inst(R_,(x,y,-2.3)) for x,y in XS]; LG=[inst(K_) for _ in XS]; DC=[(inst(Y_ if MD=='deno' else D_),i,r.normal(0,1,3)) for i in range(7)]; view=std((.5,-12.5,.4),(0,0,.05)); sg=ball(glow('sgn',(1.,.55,.12),1.8),2,(.07,)*3); SG=[(inst(sg),i,r.uniform(),r.normal(0,1,3)) for i in range(7) for _ in range(5)]
def frame(f):
    for i,((x,y),o) in enumerate(zip(XS,LG)):
        cap_=i in((1,3,4,6) if MD=='norm' else range(7)); t0=26+i*6; tc=(84 if MD=='norm' else 20)+i*7; u=ss(f,t0,t0+36)
        if cap_: u=u*(1-ss(f,tc,tc+20)) if MD=='norm' else 0
        top_=2.45; z=top_-.0-2.95*u*.93; put(o,(x+.05*math.sin(f*.09+i),y-.05,z),(np.pi,0,0)); d,_,v=DC[i]; w=ss(f,tc,tc+26) if cap_ else 0; h=A_([x,y-.05,z-.92]); p0=A_([x+v[0]*1.2,-1.1+.3*v[1],-.2+.9*v[2]]); put(d,p0*(1-w)+(h-A_([0,0,.30 if MD!='deno' else .35]))*w+.08*np.sin(f*.07+v*3)*(1-w),(0,(1-w)*(v[0]+f*.02),0))
    for o,i,u,v in SG: cap_=i in((1,3,4,6) if MD=='norm' else range(7)); on=f>66+i*6 and (not cap_ or (MD=='norm' and f<84+i*7)); k=(f/34.+u)%1; x,y=XS[i]; put(o,(x+v[0]*.7*k,y-.1,-2.8-2.4*k),hide=not on)
