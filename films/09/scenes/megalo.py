# two young red cells (0-200). left, with B12 and folate: the nucleus becomes small and dark and the cell divides in time. right, without: it fills with haemoglobin and grows, but the nucleus stays large, pale and open; it cannot divide and breaks up in the marrow
exec(open(HERE+'/lib.py').read()); r=R3(11); cl_=lambda t:min(1.,max(0.,t))
def mk(tag,sd):
    def m():
        C=Cell(1,sd,mem=F_(f'{tag}m',(.5,.5,.5),bump=.2),cyt=F_(f'{tag}c',(.5,.5,.5),rough=.5,coat=.1),nuc=((.03,.02,.62,.60,0),),rough=.025,nucm=F_(f'{tag}n',(.5,.5,.5),bump=.45,nscale=4,mottled=.35),l=5); return C
    return m
TW=Twin(mk('a',3)); BG=mk('b',5)(); ramp=lambda n:[q for q in F_(n).node_tree.nodes if q.type=='VALTORGB'][0].color_ramp.elements; RP={n:ramp(n) for n in ('am','ac','an','bm','bc','bn')}
def paintc(n,c): RP[n][0].color=[*(A_(c)*.80),1]; RP[n][1].color=[*c,1]
KT=[0,70,150,200]; CM=[(.24,.32,.66),(.46,.30,.46),(.60,.14,.12),(.62,.12,.10)]; CC=[(.36,.46,.84),(.62,.42,.60),(.72,.22,.19),(.72,.20,.17)]; NAa=[(.42,.18,.48),(.32,.12,.38),(.19,.05,.24),(.17,.045,.22)]; NB=[(.42,.18,.48),(.50,.26,.58),(.58,.36,.66),(.52,.32,.56)]
ip=lambda f,K:A_([np.interp(f,KT,[q[i] for q in K]) for i in range(3)])
PR=[proto(blast(1,1)),proto(eryth(0)),proto(eryth(1)),proto(eryth(2)),proto(myelo())]; P,ks=pack(190,r.uniform(.42,.54,190),(-4.8,4.8),(-7.5,7.5),6,it=250); [clone(PR[r.choice(5,p=[.1,.2,.3,.25,.15])],(P[i,0]*1.25,5.6,P[i,1]*1.2),(0,r.uniform(0,6),0),.6) for i in ks]; fog(4.4,.62)
# small dark holes: the open, sponge-like nucleus
hl=F_('hol',(.70,.50,.78),rough=.5,bump=.2); HO=[]
while len(HO)<22:
    a=r.uniform(0,6.28); q=math.sqrt(r.uniform())*.50; p=A_([q*math.cos(a)+.03,0,q*math.sin(a)+.02])
    if all(np.linalg.norm(p-h[1])>.15 for h in HO): HO.append((inst(ball(hl,2,(1,.5,1),b=.1)),p,r.uniform(.045,.075)))
BL=[(lambda v:v/np.linalg.norm(v))(r.normal(0,1,3)*A_([1,.25,1])-A_([0,.2,0])) for _ in range(9)]; pm=F_('pie',(.60,.13,.11),bump=.3,coat=.25); PI=[(inst(ball(pm,3,b=.08,seed=i)),(i*2.399),r.uniform(.12,.25),r.uniform(.6,1.4)) for i in range(16)]
view=std((.4,-12.0,1.5),(0,0,.45),fs=.9); SA=A_([-1.38,-.6,.85]); SB=A_([1.35,-.6,.85])
def frame(f):
    for a,K in (('am',CM),('ac',CC),('an',NAa),('bm',CM),('bc',CC),('bn',NB)): paintc(a,ip(f,K))
    d1=ss(f,64,108); R0=np.interp(f,[0,40,64,108,200],[.98,1.06,1.10,.90,.80]); R0=float(R0); an_=math.pi/2-.12; el=1.02*d1*R0; w=A_([0,0,.03*math.sin(f*.1)]); TW.go(SA+w,el,an_,R0); u=A_([math.cos(an_),0,math.sin(an_)]); ns=float(np.interp(f,[0,60,108,200],[1,.90,.66,.50]))
    for C,g in ((TW.a,-1),(TW.b,1)): o,q=C.nuc[0]; m=q.mean(0); W=((q-m)*ns+m*A_([1,1,1])+A_([0,(ns-1)*.10*0,0]))*R0; t=W@u*g; tt=np.where(t<-el,-el,t) if el>=1e-3 else t; setv(o,W+((tt-t)*g)[:,None]*u)
    gB=float(np.interp(f,[0,130,200],[.98,1.42,1.42])); dy=ss(f,150,198); bl=ss(f,136,168)
    def df(V):
        n=V/(np.linalg.norm(V,axis=1)[:,None]+1e-9); q=np.linalg.norm(V,axis=1); k=np.ones(len(V))*gB*(1-.52*dy)
        for i,b in enumerate(BL): k=k+.30*bl*(.75+.25*math.sin(f*.12+i*2))*np.exp((n@b-1)/.02)*np.clip(q*2.2-1.2,0,1)
        W_=V*k[:,None]; W_[:,1]=V[:,1]*gB*(1-.3*dy); return W_
    BG.deform(df); put(BG.e,SB-w); o,q=BG.nuc[0]; nb=gB*1.06*(1-.50*dy); setv(o,q*nb+A_([0,.0,0]))
    for o,p,s in HO: k=ss(f,40,110)*(1-ss(f,160,188)); yy=(-.33-.60*.75*math.sqrt(max(0,1-(p[0]**2+p[2]**2)/.40)))*nb; put(o,SB-w+A_([p[0]*nb,yy+.02,p[2]*nb]),s=s*nb*k+1e-3,hide=k<.02)
    for o,a,s,sp in PI: k=ss(f,156,172); e_=max(0,f-156); put(o,SB+A_([math.cos(a),-.25,math.sin(a)])*(.78+.016*sp*e_),(e_*.03,a,0),s=s*k+1e-3,hide=k<.02)
