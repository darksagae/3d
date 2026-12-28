# an emptied virus (AAV) carries a healthy gene (gold ring) into a liver cell; the ring stays beside the chromosomes and the cell makes the missing enzyme (blue); at the end the cell divides and the rings are shared out. 0..240
r=R3(7); view=std((.6,-13.8,1.7),(0,0,.1),fs=2.2); mm=F_('hm',(.62,.32,.26),bump=.35); cc=F_('hc',(.86,.60,.50),rough=.55,coat=.1); nem=F_('nem',(.42,.22,.46),bump=.3); nec=F_('nec',(.60,.42,.66),rough=.55,bump=.3,coat=.1); gm=F_('hg',(.74,.40,.22),coat=.3)
CL=[Cell(2.25,5+i,mem=mm,cyt=cc,nuc=(),gran=((gm,26,.028,.045),),l=6 if i==0 else 5,rough=.03,squash=(1,.75,.98)) for i in (0,1)]; NU=[Cell(1.12,9+i,mem=nem,cyt=nec,nuc=(),l=5,rough=.03,squash=(1,.6,.95)) for i in (0,1)]; C0=A_([0,0,-.75])
for x,z in ((-4.7,-.6),(4.7,-.9),(-2.4,-5.0),(2.4,-5.0)): c=Cell(2.2,40+int(x*3+z)+30,mem=mm,cyt=cc,nucm=nem,nuc=((0,0,.46,.44,0),),gran=((gm,18,.028,.045),),l=4,rough=.03,squash=(1,.75,.98)); c.at((x,.6,z))
# chromosomes: loose threads in two sets
CH=[]
for k in range(9):
    a=k*2.4; p=[A_([.55*math.cos(a),0,.55*math.sin(a)])*(.4+.6*(k%3)/2)]; d=r.normal(0,1,3)
    for _ in range(26): d=d*.75+r.normal(0,.6,3); d[1]=0; d/=np.linalg.norm(d)+1e-9; q=p[-1]+d*.085; q*=min(1,.80/np.linalg.norm(q)) ; p.append(q)
    CH.append((tubed(A_(p),.040,F_('c%d'%(k%2),((.24,.42,.72),(.36,.30,.62))[k%2],coat=.3),7),None))
CO=[(inst(m),inst(m)) for m,_ in CH]
phi=(1+5**.5)/2; V12=A_([[0,s,t*phi] for s in (1,-1) for t in (1,-1)]+[[s,t*phi,0] for s in (1,-1) for t in (1,-1)]+[[t*phi,0,s] for s in (1,-1) for t in (1,-1)])/math.hypot(1,phi); v,f_=ico(4); dn=v/np.linalg.norm(v,axis=1)[:,None]; 
from scipy.spatial import ConvexHull as _CH
Hn=_CH(V12).equations; rad=1/np.max(dn@Hn[:,:3].T/(-Hn[:,3]),1); sp=(dn@V12.T).max(1); sv=.36*dn*(rad*.35+.65)[:,None]*(1+.10*np.exp(-((sp-1)/.02)**2)+.05*np.exp(-((sp-.93)/.02)**2))[:,None]; AV=data(sv,f_,F_('aav',(.52,.62,.70),bump=.15,coat=.4)); hlf=[data(sv,f_[(sv[f_][:,:,0]*s>-.02).all(1)],F_('aav')) for s in (-1,1)]
g=np.linspace(0,2*np.pi,70); rg=tubed(np.column_stack([.17*np.cos(g),.03*np.sin(7*g),.17*np.sin(g)]),.034,glow('gene',(1.,.72,.16),1.1),7)
VI=[(inst(AV),[inst(h) for h in hlf],inst(rg),t0,x,tuple(q)) for t0,x,q in ((0,-.4,(-.42,.30)),(22,.9,(.45,-.28)),(44,-1.2,(-.10,-.52)),(62,.3,(.30,.45)))]; EX=[(inst(AV),r.uniform(-3.5,3.5),r.uniform(3.2,5.6),r.uniform(0,6,3)) for _ in range(9)]
RN=[(inst(tubed(np.column_stack([np.linspace(-.20,.20,18),0*np.linspace(0,1,18),.05*np.sin(np.linspace(0,9,18))]),.022,glow('mr',(1.,.55,.30),.8),6)),i%4,r.uniform(0,6.28),r.uniform()) for i in range(16)]; ez=blob(F_('cps',(.24,.50,.78),bump=.25,coat=.4),7,.20,4,l=2); EZ=[(inst(ez),r.uniform(0,6.28),r.uniform(.60,.90),r.uniform(),r.uniform(0,6,3)) for _ in range(54)]
def frame(f):
    dv=ss(f,186,236); pin=math.sin(np.pi*min(dv*1.0,1))*1.0; c=[C0+A_([(-1 if i==0 else 1)*1.62*dv,.03*i,0]) for i in (0,1)]; sc=1-.24*dv
    for i in (0,1): CL[i].at(c[i],(0,.02*math.sin(f*.04),0)); CL[i].e.scale=(sc*(1+.05*pin),sc,sc*(1+.0*pin)); hide(CL[i].e,i==1 and dv<=0); NU[i].at(c[i]+A_([0,-.52,0])*1,(0,0,0),sc=sc); hide(NU[i].e,i==1 and dv<=0)
    nc=[q+A_([0,-.52,0]) for q in c]; yf=-.33*1.12*.6-.05
    for k,(a,b) in enumerate(CO): 
        for i,o in enumerate((a,b)): put(o,nc[i]+A_([0,yf*sc-.03*(k%3),0]),(0,.05*math.sin(f*.03+k),0),s=sc,hide=i==1 and dv<=0)
    for o,x,z,ph in EX: put(o,(x+.15*math.sin(f*.03+ph[0]),.2+ph[1]*.2,z+.12*math.sin(f*.04+ph[1])),ph+f*.006,s=.85)
    for i,(o,H,g_,t0,x,q) in enumerate(VI):
        a=ss(f,t0,t0+34); b=ss(f,t0+34,t0+72); op=ss(f,t0+74,t0+92); top=C0+A_([x,-.45,2.22-abs(x)*.25]); s0=A_([x*1.6,-.6,5.6+i*.3]); por=C0+A_([q[0]*1.1,-.95,.75 if q[1]>-.4 else -.2]); p=s0+(top-s0)*a+(por-top)*b; put(o,p,(f*.02,i,f*.015),s=1.,hide=op>0)
        for h,sg in zip(H,(-1,1)): put(h,p+A_([sg*.45*op,-.1*op,-.15*op]),(0,sg*1.0*op,0),s=max(1e-3,1-op),hide=op<=0 or op>=1)
        en=ss(f,t0+82,t0+104); side=i%2; home=nc[side if dv>0 else 0]+A_([q[0]*sc,-.42,q[1]*sc]) if dv>0 else nc[0]+A_([q[0],-.42,q[1]]); 
        w=home if dv<=0 else (nc[0]+A_([q[0],-.42,q[1]]))*(1-dv)+(nc[side]+A_([q[0]*sc,-.42,q[1]*sc]))*dv; put(g_,p+A_([0,-.35,0])*op+(w-p-A_([0,-.35,0]))*en,(0,f*.03,0),s=max(1e-3,ss(op,.1,.6)),hide=op<=.1)
    for o,k,a,u in RN:
        t0=VI[k][3]+104+14*u; t=(f-t0)/46.; t=t%1 if t>0 and f<186 else -1; q=VI[k][5]; p=nc[0]+A_([q[0],-.5,q[1]])+A_([math.cos(a),0,math.sin(a)])*(.15+1.25*max(t,0)); put(o,p,(0,a+f*.02,0),s=min(1,6*max(t,0),4*(1-t))+1e-3,hide=t<0)
    for o,a,q,u,ph in EZ:
        k=ss(f,118+72*u,130+72*u); side=1 if math.cos(a)>0 else 0; p0=C0+A_([2.05*q*math.cos(a),-.72,2.0*q*math.sin(a)]); p1=c[side]+A_([2.05*q*math.cos(2*a-(math.pi if side==0 else 0)),-.72,2.0*q*math.sin(2*a-(math.pi if side==0 else 0))])*A_([sc,1,sc]); put(o,p0*(1-dv)+p1*dv+.03*np.sin(f*.06+ph),ph+f*.012,s=k+1e-3,hide=k<=0)
