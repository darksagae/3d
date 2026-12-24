# MODE=clone: one T cell divides again and again into an army of copies. MODE=memory: most of the army dies quietly, a few gold ones stay. 0..200
exec(open(HERE+'/lib.py').read()); MEM=os.environ.get('MODE','clone')=='memory'; r=R3(6); G_=6; N=64
P=[]; k=0
for i,z in enumerate(np.arange(4.55,-4.9,-1.02)):
    for x in np.arange(-3.3,3.4,1.08)+(.54 if i%2 else 0): P.append((x+r.uniform(-.09,.09),z+r.uniform(-.09,.09)))
P=A_(P); P=P[np.argsort(np.hypot(P[:,0]*1.05,(P[:,1]-.1)*.80))[:N]]
def order(idx,ax):   # halve the crowd again and again: a family tree
    if len(idx)==1: return list(idx)
    s=idx[np.argsort(P[idx,ax])]; h=len(s)//2; return order(s[:h],1-ax)+order(s[h:],1-ax)
P=P[order(np.arange(N),1)]; GEN=[np.repeat(P.reshape(2**g,-1,2).mean(1),N//2**g,0) for g in range(G_+1)]; GEN[0]=GEN[0]*0+[0,.5]; GEN[1]=GEN[1]*[1,.62]+[0,.2]
RAD=[1.25,1.02,.84,.70,.60,.53,.475]; T0=[14,44,72,98,122,144]; DT=24
rc=glow('rec',(.98,.78,.20),.35); rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],rc,l=2); C=[]
for i in range(N):
    c=Cell(1.,40+i%9,mem=F_('tcm',(.40,.58,.80),bump=.3),cyt=F_('tcy',(.60,.76,.94),rough=.55,coat=.1),nuc=((.04,0,.60,.58,i*.7),),rough=.05,nucm=F_('ln',(.26,.12,.36),bump=.4,nscale=4,mottled=.35),l=3)
    [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*1.0,(0,np.pi/2-a,0),par=c.e) for a in np.arange(12)*2*np.pi/12+.1*i]; C.append(c)
KEEP=[int(np.argmin(((P-A_(q))**2).sum(1))) for q in ((.1,2.9),(-1.7,1.0),(1.4,.9),(.2,-.9),(-1.5,-2.3))] if MEM else []; col_=collagen(46,(-8,8),(2.0,4.6),(-6.6,6.6),4)
bb=ball(F_('tcy'),2,b=.05); BB=[[(inst(bb),r.uniform(0,2*np.pi),r.uniform(.10,.22),r.uniform(.5,1.2)) for _ in range(5)] for i in range(N)] if MEM else []; TD=r.uniform(20,140,N)
MC=[(macrophage(.95,3+i),s) for i,s in enumerate((-1,1))] if MEM else []
view=std((.5,-13.0,1.1),(0,0,0))
def frame(f):
    a=2*np.pi*f/120
    for i,c in enumerate(C):
        if MEM: g,u=G_,1.; lead=True; p=P[i]; R_=RAD[-1]
        else:
            g=sum(f>=t for t in T0); u=1. if g==0 else ss(f,T0[g-1],T0[g-1]+DT); p=GEN[g][i] if g==0 else GEN[g-1][i]*(1-u)+GEN[g][i]*u; R_=RAD[g] if g==0 else RAD[g-1]*(1-u)*.98+RAD[g]*u; b=N//2**g; lead=i%b==0
            if g and u<=.002: lead=i%(b*2)==0
        hide(c.e,not lead)
        w=.05*A_([math.sin(a+i*1.3),0,math.cos(a+i*2.1)]); y=-.0+.012*((i*7)%11)
        if MEM:
            d=0 if i in KEEP else ss(f,TD[i],TD[i]+34); k=ss(f,120,190); s_=R_*(1-.45*d)*(1+(.32*k if i in KEEP else 0)); gone=0 if i in KEEP else ss(f,TD[i]+30,TD[i]+58); c.at((p[0]+w[0],y,p[1]+w[2]-.25*d-.5*gone),(0,.25*math.sin(a+i),0),sc=max(s_*(1-gone),1e-3)); hide(c.e,gone>.98)
            for o,an,rr,v in BB[i]: q=ss(f,TD[i]+6,TD[i]+26); h=ss(f,TD[i]+24,TD[i]+60); dd=R_*(.62+.45*q+v*h); put(o,(p[0]+dd*math.cos(an),-.15,p[1]-.25*d-.35*h+dd*math.sin(an)),s=rr*q*(1-h)*.8+1e-4,hide=i in KEEP or q<=.01 or h>.98)
        else: st=1+.16*math.sin(np.pi*u)*(g>0); dr=GEN[g][i]-GEN[max(g-1,0)][i]; an=math.atan2(dr[1],dr[0]) if g else 0; c.at((p[0]+w[0],y,p[1]+w[2]),(0,.25*math.sin(a+i//max(b,1))*(1 if g==0 else 1),0),sc=R_)
    for c,s in MC: x=s*(5.2-3.0*ss(f,30,190)); c.at((x+.0,1.55,-1.4*s+.5*math.sin(f*.03)),(0,.1*math.sin(a),0))
