# a slow receptor (GABA B, two seven-helix halves), its G protein, and a potassium channel next door. 0-160
exec(open(HERE+'/lib.py').read()); ZT=.75; Bil(x=(-4.0,4.05),top=ZT,th=1.5,hole=lambda x,y:(np.hypot(x+1.45,y+.1)<.98) or (np.hypot(x-1.75,y+.1)<.80)); q=R3(4)
def helix(p,m,L=1.75,r=.17,par=None): return inst(tubedr(np.column_stack([p[0]+.05*np.sin(np.linspace(0,3,24)+p[0]*9),p[1]+0*np.linspace(0,1,24),np.linspace(L/2,-L/2,24)]),r*np.sqrt(np.clip(1-np.abs(np.linspace(-1,1,24))**10,.02,1)),m,12),par=par)
ms=[F_('gb1',(.24,.52,.58),coat=.35,bump=.1),F_('gb2',(.36,.62,.52),coat=.35,bump=.1)]; RB=[]
for h_,x0 in ((0,-1.88),(1,-1.02)):
    e=empty((x0,-.42,0)); [helix((.30*math.cos(a)*(1 if i<6 else 0),.34*math.sin(a)*(1 if i<6 else 0)),ms[h_],par=e,r=.155) for i,a in enumerate(np.linspace(0,2*np.pi,7))]
    q2=R3(5+h_); inst(beads([[0,0,1.25],[-.10,-.02,1.65],[-.24,0,2.05],[.10,.02,2.10],[-.05,.1,2.45]],[.27,.36,.38,.36,.33],ms[h_],l=3),par=e); inst(beads([[0,0,-1.05],[.12,0,-1.2]],[.2,.18],ms[h_]),par=e); RB.append(e)
ga=inst(blob(F_('gal',(.86,.50,.16),coat=.35),12,.62,3)); gb=inst(blob(F_('gbe',(.78,.26,.34),coat=.35),10,.46,5)); gg=inst(blob(F_('gga',(.92,.46,.46),coat=.35),6,.27,8),par=gb,p=(.42,-.1,-.12))
k1,k2=F_('kc1',(.42,.28,.62),coat=.35),F_('kc2',(.54,.40,.72),coat=.35); KC=Gate((1.75,-.50,0),k1,k2,h=1.12,w=.24,top=1.0)
for i,(o,sg) in enumerate(KC.h): o.data=beads([[.05*sg,0,.95],[.0,.1,.60],[.02*sg,0,.22],[0,.1,-.18],[.02*sg,0,-.58],[.08*sg,0,-1.0]],[.30,.32,.33,.33,.31,.28],(k1,k2)[i],l=3)
gm=molecule('gaba',(.95,.56,.12),.15); GB=Bg(gm,8,((-3.,2.8),(-1.5,1.),(2.2,4.9)),5,avoid=lambda p:abs(p[0]+1.45)<1.1 and p[2]<3.3); kk=ball(glow('kio',(.62,.34,.92),.25),3,(.125,)*3); KI=Bg(kk,44,((-3.0,3.0),(-1.5,1.5),(-4.7,-1.9)),7,avoid=lambda p:p[0]<0 and p[2]>-2.9 and p[1]<.6); KO=Bg(kk,4,((0.,3.),(-1.,1.),(2.,4.5)),9); ix=sorted(range(44),key=lambda i:np.linalg.norm(KI.o[i][1]-A_([1.75,-.8,-2.0])))[:17]
view=std((.4,-13.2,1.9),(0,0,-.05),fs=2.4)
def frame(f):
    GB.go(f); KI.go(f); KO.go(f); b=ss(f,18,40)*(1-ss(f,132,156)); o=GB.o[0][0]; put(o,GB.pos(0,f)*(1-b)+A_([-2.12,-.95,2.05])*b+A_([-.5,-.8,.3])*math.sin(np.pi*b),GB.rt(0,f)*(1-b)+A_([.2,.4,.3])*b)
    on=ss(f,38,50)*(1-ss(f,140,158)); put(RB[0],(-1.88-.05*on,-.42,0),(0,.07*on,0)); put(RB[1],(-1.02+.05*on,-.42,0),(0,-.07*on,.5*on))
    m=ss(f,50,82)*(1-ss(f,138,160)); put(ga,(-1.55-.35*m,-.62,-1.62-.28*m),(0,.5*m,0)); w=.05*math.sin(f*.2)*m; put(gb,A_([-.72,-.62,-1.72])*(1-m)+A_([1.62,-.85,-1.52])*m+A_([0,0,-.35*math.sin(np.pi*m)+w]),(0,-1.2*m,0))
    k=ss(f,80,92)*(1-ss(f,140,152)); KC.open(1.5*k); 
    for j,i in enumerate(ix):
        t=90+j*2.9; o=KI.o[i][0]; p0=KI.pos(i,f); a=ss(f,t-14,t); s_=np.clip((f-t)/9.,0,1); e=ss(f,t+9,t+34); p1=A_([.4+2.4*((j*.618)%1),-.9+.8*((j*.37)%1),2.0+2.5*((j*.73)%1)]); p=p0*(1-a)+A_([1.75,-.62,-1.75])*a; p=p*(1-s_)+A_([1.75,-.62,1.6])*s_; put(o,p*(1-e)+(p1+.12*A_([math.sin(f*.05+j),0,math.cos(f*.04+j)]))*e)
