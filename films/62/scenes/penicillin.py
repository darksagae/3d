# wall of the germ. 0-60 enzymes tie the wall while it grows; 55-105 penicillin sits on the enzymes; 100-160 gaps open; 150-200 the germ swells and bursts
exec(open(HERE+'/lib.py').read()); r=R3(6); ZW=.55
M1=Mem(x=(-4.6,4.7),y=(-1.2,2.6),h=.19,r=.10,col=(.30,.62,.58)); M2=Mem(x=(-4.6,4.7),y=(-1.2,2.6),h=.19,r=.10,col=(.76,.52,.34)); e1,e2=empty((0,0,ZW+1.25)),empty((0,0,ZW-1.05)); [setattr(o,'parent',e1) for o,*_ in M1.o]; [setattr(o,'parent',e2) for o,*_ in M2.o]
ga,gb=F_('gly',(.94,.80,.40),coat=.35),F_('mur',(.90,.58,.26),coat=.35); pb=F_('pep',(.44,.72,.36),coat=.35); hx=[ball(ga,3,(.125,)*3),ball(gb,3,(.125,)*3)]; ST=[]; YS=[-1.05,-.45,.15,.75,1.35]
for j,y in enumerate(YS):
    for k,x in enumerate(np.arange(-4.6,4.7,.235)): ST.append((inst(hx[k%2]),x,y,j,k))
pd=beads([[0,0,0],[0,.13,-.02],[0,.26,-.05],[0,.39,-.05],[0,.50,-.02]],.062,pb,l=2); LK=[(inst(pd),x,y,j,r.uniform()) for j,y in enumerate(YS[:-1]) for x in np.arange(-4.5+.12*(j%2),4.6,.47)]
ez=F_('pbp',(.56,.40,.76),bump=.2,coat=.35); eb=beads([[-.20,0,.30],[.20,0,.30],[-.24,0,.02],[.24,0,.02],[-.12,0,-.28],[.12,0,-.28],[0,.1,-.55],[0,0,-.80]],[.20,.20,.21,.21,.19,.19,.15,.13],ez); EX=[-2.35,-.15,2.05]; EZ=[inst(eb) for _ in EX]
pn=F_('pcn',(.96,.24,.34),coat=.45,rough=.28); pm=beads([[-.12,0,.0],[.03,0,.11],[.12,0,-.03],[-.01,0,-.12],[.24,0,.08],[.34,0,-.02],[-.24,0,.09]],[.085,.085,.09,.085,.07,.075,.065],pn); PN=[(inst(pm),i,r.normal(0,1,3),r.uniform()) for i in range(26)]
cy=[(inst(blob(F_(f'cyp{i%3}',((.86,.62,.54),(.70,.60,.80),(.60,.74,.64))[i%3],coat=.3),5,.16,i)),A_([r.uniform(-3.4,3.4),r.uniform(-1.4,1.),r.uniform(-4.9,-1.3)]),r.uniform(0,6,3),r.normal(0,1,3)) for i in range(54)]
view=std((.6,-13.0,2.3),(0,0,.45),fs=2.6); GP=.85   # where it bursts
def frame(f):
    gr=.5*ss(f,0,70); b=ss(f,100,160); bu=ss(f,150,196); lf=lambda x:np.exp(-((x-GP)/1.35)**2); op=lambda x,s=1:np.sign(x-GP)*np.exp(-np.abs(x-GP)/1.6)*1.15*s
    M1.go(lambda X,Y:(.85*bu*lf(X)+.05*np.sin(X*1.5+f*.08),np.column_stack([op(X,bu),0*X])),lambda X,Y,Q:(bu>.35)&(np.abs(X-GP)<.10)); M2.go(lambda X,Y:(.95*bu*lf(X)+.05*np.sin(X*1.4+f*.07+1),np.column_stack([op(X,bu*.9),0*X])))
    for o,x,y,j,k in ST: w=b*np.exp(-((x-GP)/1.5)**2); dx=np.sign(x-GP)*w*(.30+.75*bu); br=w>.35 and abs(x-GP)<.14+.35*b; put(o,(x+dx,y,ZW+.10*(k%2)+w*(.35*bu+.16*math.sin(j*2.3+k))+.65*bu*lf(x)),s=1-.95*ss(w*(1-abs(x-GP)/.6),.3,.7) if abs(x-GP)<.6 else 1.)
    for o,x,y,j,u in LK:   # ties: new ones appear while enzymes work, and break after penicillin
        nw=ss(f,8+40*u,22+40*u) if u<.35 else 1; gone=ss(f,92+60*u,104+60*u)*(np.exp(-((x-GP)/2.1)**2)>u*.75); dx=np.sign(x-GP)*b*np.exp(-((x-GP)/1.5)**2)*(.30+.75*bu); put(o,(x+dx,y+.06,ZW+.02+.65*bu*lf(x)+.3*gone),(0,2*gone*u,0),s=max(1e-3,nw*(1-gone)),hide=nw*(1-gone)<.02)
    P=[]
    for i,(o,x0) in enumerate(zip(EZ,EX)): st=ss(f,70+i*8,84+i*8); x=x0+.55*math.sin(f*.09+i*2)*(1-st)+op(A_([x0]),bu*.8)[0]; z=ZW-.62+.55*bu*lf(x0); put(o,(x,-1.18,z)); P.append((x,z))
    for o,i,v,u in PN:
        if i<3: k=ss(f,48+i*8,82+i*8); s_=A_([v[0]*.8+EX[i],-1.9,6.4]); t=A_([P[i][0]+.03,-1.52,P[i][1]+.38]); p=s_*(1-k)+t*k
        else: k=np.clip((f-46-34*u)/60.,0,1); p=A_([2.6*v[0]*.75,-1.7+.3*v[1],6.6-(4.3+.5*v[2])*sm(k)+.12*math.sin(f*.07+i)]); p[2]=max(p[2],ZW+1.75+.25*abs(v[2])+.9*bu*lf(p[0]))
        put(o,p,(v[0],v[1]+f*.02*(i>2),0),hide=f<44)
    for o,p,rt,v in cy: k=ss(f,162+10*abs(v[1]),200+6*abs(v[1]))*(1 if abs(p[0]-GP)<2.3 and p[2]>-3.6 else 0); t=A_([GP+.35*v[0]*(1+2.2*k),-1.3-.3*abs(v[1]),3.1+1.3*v[2]*.7]); m_=A_([GP+.12*v[0],-1.3,ZW+.2]); q=(p*(1-k)**2+2*m_*k*(1-k)+t*k*k); put(o,q+.05*np.sin(f*.08+rt),rt+f*.01)
