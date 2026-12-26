# red cells burst inside a vessel (0-180): the skin gives way, haemoglobin spills out, an empty pale skin is left. the healthy ones flow on
exec(open(HERE+'/lib.py').read()); r=R3(9); Z0=.7
TV=Tube(x=(-7,7),z=Z0,y=0,wall=.18,m=F_('ti',(.84,.40,.34),bump=.3,nscale=4),m2=F_('to',(.80,.50,.44),bump=.3,nscale=4)); TV.set(lambda x:2.75+.06*np.sin(x*.9)); nu_=F_('enu',(.42,.17,.38),bump=.3)
for x,s in ((-4.4,1),(-1.6,1),(1.4,1),(4.2,1),(-3,-1),(0,-1),(3,-1)): inst(ball(nu_,3,(.5,.22,.10)),(x,-.1,Z0+s*2.80))
hb=beads([[.09,.05,.05],[-.09,-.05,.05],[-.09,.05,-.05],[.09,-.05,-.05]],[.105]*4,F_('hbx',(.62,.035,.045),bump=.3,coat=.25),l=2)
BC=[(RC(.95),A_([-1.15,-.7,1.75]),A_([.5,.3,0]),22,A_([.75,-.45,-.45])),(RC(.90),A_([1.25,-.5,-.05]),A_([.3,-.5,0]),58,A_([-.55,-.55,.62])),(RC(.86),A_([-1.1,-.2,-.85]),A_([.7,.2,.4]),92,A_([.7,-.5,.45])),(RC(.8),A_([1.5,.6,2.35]),A_([.4,.5,0]),118,A_([-.7,-.6,-.2]))]
HB=[]
for c,p,rt,t0,d in BC:
    d=d/np.linalg.norm(d)
    for i in range(75): v=d*.9+r.normal(0,1,3)*A_([.55,.35,.55]); HB.append((inst(hb),p,d,v/np.linalg.norm(v),t0+r.uniform(0,34),r.uniform(.5,1.5),r.uniform(0,6,3),c))
FL=[(inst(rbcd(.72)),r.uniform(-8,8),r.uniform(1.0,1.9),r.uniform(-1.1,2.5),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(15)]
view=std((.6,-12.0,1.9),(0,0,.55),fs=1.6); GH=A_([.80,.50,.47])
def frame(f):
    for c,p,rt,t0,d in BC:
        sw=ss(f,t0-20,t0); op=ss(f,t0-1,t0+7); em=ss(f,t0,t0+44); V=DISC*(1-.62*sw*(1-em))+SPH*.86*.62*sw*(1-em); dr=d; Rm=A_(Euler(tuple(rt+f*.004)).to_matrix()); u=Rm.T@dr; n=V/(np.linalg.norm(V,axis=1)[:,None]+1e-9); g=np.exp((n@u-1)/.05)
        V=V*(1-.10*em)-u[None]*(.42*op*g)[:,None]+(.05*em*np.sin(V[:,0]*7+c.R*9)*np.cos(V[:,2]*6))[:,None]*n; c.shape(V); c.put(p+A_([.006*(f-60),.0,.05*math.sin(f*.05+t0)]),rt+f*.004); hole=np.exp(-((n@u-.93)/.05)**2)*op*0
        c.col(RCOL[None]*(1-em*.92)+GH[None]*em*.92*(.92+.08*np.sin(V[:,0]*9))[:,None])
    for o,p,d,v,t0,sp,ph,c in HB:
        t=f-t0; e_=max(0,t); q=p+A_([.006*(f-60),0,0])+d*.55*c.R+v*sp*3.0*(1-math.exp(-e_/45.))+A_([.010*e_,0,0])+.05*A_([math.sin(f*.07+ph[0]),0,math.cos(f*.06+ph[1])]); rr=math.hypot(q[2]-Z0,max(q[1],0)); 
        if rr>2.45: q[2]=Z0+(q[2]-Z0)*2.45/rr
        q[1]=max(q[1],-1.75); put(o,q,ph+f*.02,s=.72*ss(t,0,6)+1e-3,hide=t<0)
    for o,x,y,z,rt,sp in FL: X_=-8+(x+8+f*.055*sp)%16; put(o,(X_,y,z),rt+X_*.5)
