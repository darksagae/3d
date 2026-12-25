# whole cells (0-160): a disc loses small pieces of its skin and becomes a ball; beside it a healthy cell stays a disc
exec(open(HERE+'/lib.py').read()); r=R3(4); H=RC(1.75); HO=[(RC(.80),A_([x,y,z]),t,r.uniform(0,6,3)) for x,y,z,t in ((-3.0,3.0,4.0,20),(3.0,2.6,-2.6,46),(2.7,3.4,4.3,None),(-2.9,2.8,-2.8,None),(.2,4.6,5.6,60),(3.9,4.4,1.0,None))]; bub=ball(F_('bub',(.50,.02,.02),bump=.15,coat=.3),3); BB=[]
for i in range(26): an=2.4*i; BB.append((inst(bub),A_([math.cos(an),-.10+.3*r.uniform(-1,1),math.sin(an)]),12+i*4.4,r.uniform(.10,.20),r.uniform(-.2,.2)))
S=A_([0,0,.75]); D0=DISC; E1=SPH*.80; view=std((.6,-12.0,1.8),(0,0,.5),fs=1.6); un=DISC/(np.linalg.norm(DISC,axis=1)[:,None]+1e-9)
def frame(f):
    k=ss(f,16,142); tl=(.42+.05*math.sin(f*.04),.28*math.sin(f*.03),.18*math.sin(f*.025)); V=D0*(1-k)+E1*k; Rm=A_(Euler(tl).to_matrix())
    for o,d,t0,s,w in BB:
        t=f-t0; a=ss(t,-9,4); u=d/np.linalg.norm(d); c=un@u; V=V+u[None]*(.20*s/.15*np.exp((c-1)/.012)*(a*(1-ss(t,2,8))))[:,None]; rad=1.02-.20*k; e_=max(0,t); p=S+Rm@(u*A_([rad,.45+.35*k,rad]))*1.75*(1+.02)+Rm@u*(.022*e_+.0004*e_*e_)+A_([.004*e_,0,w*.02*e_]); put(o,p,s=s*ss(t,-3,5)+1e-3,hide=t<-3)
    H.shape(V); H.put(S,tl); H.col(RCOL*(1+.35*k))
    for c,p,t,rt in HO: kk=ss(f,t,t+80) if t else 0; c.mix(kk); c.put(p+A_([.12*math.sin(f*.03+rt[0]),0,.12*math.cos(f*.03+rt[1])]),(.4+.3*math.sin(rt[0]),.4*math.sin(rt[1]+f*.02),rt[2]))
