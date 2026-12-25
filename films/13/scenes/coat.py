# antibodies sit on her red cell, a macrophage holds the cell by them and bites off pieces of skin; a small ball is left (0-200)
exec(open(HERE+'/lib.py').read()); r=R3(12); G=ab_igg(s=1.45); C=RC(1.28); CP=A_([-.95,-.35,-.35]); MP=A_([1.35,.35,2.35]); MC=macrophage(1.75,5,rough=.05,feet=(((.8,0,.6),.3,.05),((-.2,0,1.),.2,.05),((1,0,-.3),.2,.05)),gran=((F_('mg',(.52,.30,.50)),26,.03,.06),),nuc=((.30,.28,.36,.28,.5),)); put(MC.e,MP)
ID=spots(DISC,RF,40,r); AB=[(inst(G),i,r.uniform(0,6)) for i in ID]; AX_=(MP-CP)/np.linalg.norm(MP-CP); DU=DISC/(np.linalg.norm(DISC,axis=1)[:,None]+1e-9); LO=sorted(range(len(ID)),key=lambda k:-float(DU[ID[k]]@AX_)); bub=ball(F_('bub',(.46,.012,.012),bump=.2,coat=.15),3); TB=[(inst(bub),14+i*22,r.uniform(.15,.22),r.normal(0,1,3)) for i in range(7)]; TA=[36+i*22 for i in range(14)]
SM=[]
for i,(x,y,z) in enumerate(((-2.7,3.0,3.6),(2.9,2.6,-2.4),(-2.6,2.4,-3.1),(.2,3.6,-3.7),(-3.2,4.6,1.2))):
    c=RC(.78); e=empty(); c.o.parent=e; V0=DISC*.78 if i%2 else SPH*.78*.8; c.mix(0 if i%2 else 1); N0=vnorm(V0); [inst(G,V0[j]+N0[j]*.10,aim(N0[j],r.uniform(0,6)),.8,par=e) for j in spots(V0,RF,20,r)]; SM.append((e,A_([x,y,z]),r.uniform(0,6,3)))
FR=[(inst(G),A_([r.uniform(-3.6,3.6),r.uniform(-.6,1.6),r.uniform(-4.2,4.6)]),r.uniform(0,6,3)) for _ in range(16)]; view=std((.6,-12.0,1.9),(0,0,.45),fs=1.7)
def frame(f):
    k=ss(f,24,176); sway=A_([.05*math.sin(f*.04),0,.05*math.cos(f*.034)]); rt=(.42,.25+.05*math.sin(f*.03),.12); Rm=A_(Euler(rt).to_matrix()); u=Rm.T@AX_; c0=CP+sway+AX_*.22*k; V=DISC*(1-k)+SPH*.76*k; n=V/(np.linalg.norm(V,axis=1)[:,None]+1e-9); gr=.10*math.sin(f*2*np.pi/22)**2*ss(f,6,20)*(1-ss(f,170,186)); g=np.exp((n@u-1)/.05); V=V+u[None]*(gr*g*1.3)[:,None]; C.shape(V); C.put(c0,rt); W=V*C.R; N=vnorm(W)
    for q,(o,i,tw) in enumerate(AB):
        rank=LO.index(q); go=ss(f,TA[rank],TA[rank]+10) if rank<14 and TA[rank]<170 else 0
        put(o,c0+Rm@(W[i]+N[i]*.13),aim(Rm@N[i],tw),s=(1-go)+1e-3,hide=go>.99)
    sp=np.linalg.norm(W[int(np.argmax(n@u))]); tip=c0+AX_*(sp+.06); t=tip-MP; L_=np.linalg.norm(t); w=t/L_; a=ss(f,0,16)*(1-.0*k)
    def mf(V_): m=V_/(np.linalg.norm(V_,axis=1)[:,None]+1e-9); an_=np.arccos(np.clip(m@w,-1,1)); rr=np.linalg.norm(V_,axis=1)/1.75; return V_*(1+.012*math.sin(f*.09))+w[None]*((L_-1.75)*(.55+.45*a)*np.exp(-(an_/.42)**2)*np.clip(rr*1.5-.5,0,1))[:,None]
    MC.deform(mf)
    for o,t0,s,v in TB: d=ss(f,t0,t0+34); q=(tip+A_([0,-.35,0]))*(1-d)+(MP+A_([-.35+.28*v[0],-.62,-.35+.25*v[2]]))*d; dg=ss(f,t0+48,t0+90); put(o,q,v,s=s*ss(f,t0-5,t0+5)*(1-.75*dg)+1e-3,hide=f<t0-5)
    for e,p,ph in SM: put(e,p+.12*A_([math.sin(f*.03+ph[0]),0,math.cos(f*.027+ph[1])]),(.4+.2*math.sin(ph[0]),.3*math.sin(ph[1])+.004*f,ph[2]*0))
    for o,p,ph in FR: put(o,p+.15*A_([math.sin(f*.04+ph[0]),0,math.cos(f*.035+ph[1])]),ph+f*.01)
