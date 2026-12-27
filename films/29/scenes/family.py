# the blood cells and their parent: the stem cell of the marrow divides; lymphoid road on the left (T, B, NK), myeloid road on the right (neutrophil, monocyte, eosinophil, basophil, red cells, platelets). 0..230, complete from about 150
exec(open(HERE+'/lib.py').read()); r=R3(5); Y0=-.9; collagen(26,(-6,6),(1.6,3.2),(-6,6),3,r=(.015,.045),col=(.50,.30,.28)); fat=ball(F_('adi',(.96,.84,.48),rough=.25,bump=.05,coat=.5),4,b=.03); [inst(fat,(x,2.6,z),s=s) for x,z,s in ((-3.3,4.9,.8),(3.3,4.6,.9),(-3.6,-5.6,.8),(3.5,-5.5,.8),(-1.4,5.6,.6),(1.2,-5.7,.7))]
cr=lambda R,s,mc,cc,nc,**k:Cell(R,s,mem=F_(f'm{s}',mc,bump=.3),cyt=F_(f'c{s}',cc,rough=.55,coat=.1),nuc=nc,l=4,**k)
stem=cr(.72,41,(.92,.78,.42),(.98,.90,.66),((.03,0,.66,.64,0),)); st2=cr(.72,41,(.92,.78,.42),(.98,.90,.66),((.03,0,.66,.64,0),)); LP=cr(.62,42,(.56,.66,.80),(.74,.84,.95),((.05,0,.66,.62,0),)); MP_=cr(.62,43,(.90,.60,.52),(.98,.78,.70),((.05,0,.62,.60,0),))
rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2)
T=lymphocyte(.50,30,col=(.40,.58,.80),l=4); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.50,(0,np.pi/2-a,0),.55,par=T.e) for a in np.arange(12)*2*np.pi/12]
B=lymphocyte(.50,31,col=(.70,.60,.82),l=4); yb=igY(F_('bcr',(.94,.62,.30),coat=.3),1.1); [inst(yb,A_([math.cos(a),-.33,math.sin(a)])*.62,(0,np.pi/2-a,0),par=B.e) for a in np.arange(10)*2*np.pi/10]
NKc=cr(.60,44,(.50,.70,.60),(.74,.90,.80),((.15,.05,.50,.52,0),),gran=((F_('nkg',(.86,.24,.34),coat=.3),14,.05,.08),))
NEU=neutrophil(.60,60,l=4)
MON=cr(.76,45,(.66,.60,.76),(.86,.82,.92),((.02,.34,.24,.20,.2),(.20,.22,.24,.22,.8),(.28,.02,.22,.24,1.6),(.20,-.20,.24,.22,2.4),(.02,-.32,.24,.20,2.9)))
EOS=cr(.60,46,(.86,.52,.40),(.98,.76,.62),((-.24,.10,.28,.26,0),(.26,.10,.28,.26,0)),gran=((F_('eog',(.96,.42,.16),coat=.4),60,.06,.09),))
BAS=cr(.56,47,(.58,.46,.70),(.80,.70,.88),((-.14,.05,.34,.30,.3),(.22,.02,.28,.26,.2)),gran=((F_('bag',(.24,.10,.46),coat=.4),46,.07,.11),))
me=rbcd(.42); RB=[(inst(me),dx,dz,t) for dx,dz,t in ((-.32,.22,.3),(.34,.05,1.1),(-.10,-.42,2.0))]; pl=ball(F_('plt',(.92,.76,.62),bump=.35,coat=.2),3,(1,.55,.7),b=.12); PT=[(inst(pl),r.uniform(-.50,.50),r.uniform(-.45,.45),r.uniform(0,6)) for _ in range(9)]
SP=A_([0,Y0,3.95]); PL=A_([-1.75,Y0,2.35]); PM=A_([1.15,Y0,2.35])
KD=[(T,PL,(-2.35,.55),64),(B,PL,(-2.35,-1.15),76),(NKc,PL,(-2.35,-2.90),88),(NEU,PM,(-.35,.45),92),(MON,PM,(1.95,.50),102),(EOS,PM,(-.35,-1.30),112),(BAS,PM,(1.95,-1.35),122)]
view=std((.4,-13.0,1.1),(0,0,.05)); path=lambda P,E,k:P*(1-k)+A_([E[0],Y0,E[1]])*k+A_([.35*np.sign(E[0]-P[0])*math.sin(np.pi*k),-.10*math.sin(np.pi*k),0])
def frame(f):
    a=2*np.pi*f/120; w=lambda i:.035*A_([math.sin(a+i),0,math.cos(a+1.7*i)]); dv=ss(f,4,18); stem.at(SP+w(0),(0,.1*math.sin(a),0),sc=1+.06*dv*(1-ss(f,30,50))); hide(st2.e,True)
    for i,(c,P,t0) in enumerate(((LP,PL,14),(MP_,PM,24))): k=ss(f,t0,t0+36); g=ss(f,t0-2,t0+16); c.at(SP*(1-k)+P*k+A_([0,.25*(1-k),0])+w(i+2)*k,(0,.8*(1-k)+.1*math.sin(a+i),0),sc=max(g,.001)); hide(c.e,g<.02)
    for i,(c,P,E,t0) in enumerate(KD): k=ss(f,t0,t0+40); g=ss(f,t0-2,t0+20); c.at(path(P,E,k)+A_([0,.30*(1-k),0])+w(i+5)*k,(0,1.2*(1-k)+.12*math.sin(a+i),0),sc=max(g,.001)); hide(c.e,g<.02)
    for j,(o,dx,dz,t) in enumerate(RB): k=ss(f,128+4*j,168+4*j); g=ss(f,127+4*j,146+4*j); put(o,path(PM,(-.35+dx,-3.15+dz),k)+A_([0,.3*(1-k),0])+w(j+20)*k,(1.0+.2*math.sin(a+t),t,.3),max(g,.001),hide=g<.02)
    for j,(o,dx,dz,t) in enumerate(PT): k=ss(f,136+2*j,176+2*j); g=ss(f,135+2*j,150+2*j); put(o,path(PM,(1.95+dx,-3.10+dz),k)+A_([0,.3*(1-k),0])+w(j+30)*k,(t,.4*t,0),max(.15*g,.001),hide=g<.02)
