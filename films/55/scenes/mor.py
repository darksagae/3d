# the mu opioid receptor: seven helices, a pocket open to the outside, its G protein inside and a potassium channel next door
# MODE mor 0-199: morphine drops into the pocket, the G protein leaves and opens the potassium channel | MODE nalox 0-219: naloxone pushes morphine out, the G protein comes home, the channel closes
exec(open(HERE+'/lib.py').read()); NX=os.environ.get('MODE','mor')=='nalox'; ZT=.75; Bil(x=(-4.0,4.05),top=ZT,th=1.5,hole=lambda x,y:(np.hypot(x+1.15,y+.1)<1.12) or (np.hypot(x-2.15,y+.1)<.74)); q=R3(4); tt=np.linspace(0,1,24)
def helix(a,b,m,r,par): P=A_(a)*(1-tt)[:,None]+A_(b)*tt[:,None]; P[:,0]+=.05*np.sin(tt*3+a[0]*9); return inst(tubedr(P,r*np.sqrt(np.clip(1-np.abs(tt*2-1)**10,.02,1)),m,12),par=par)
CO=[(.20,.46,.70),(.24,.54,.74),(.28,.60,.72),(.32,.64,.66),(.36,.64,.58),(.26,.50,.62),(.22,.42,.66)]; RE=empty((-1.15,-.35,0)); HX=[]
for i,an in enumerate(np.linspace(0,2*np.pi,8)[:7]+np.pi/2):   # splayed at the top so the pocket is open
    c,s=math.cos(an),math.sin(an); m=see(f'hx{i}',CO[i],.34 if s<-.3 else 1.,rough=.38,coat=.35); e=empty(); e.parent=RE; helix((.74*c,.62*s,1.12),(.50*c,.44*s,-1.12),m,.225,e); HX.append((e,c,s))
lm=F_('lop',(.24,.48,.66),coat=.3); [inst(tubed(_PI([0,.5,1],A_([[.74*math.cos(a),.62*math.sin(a),1.1],[.78*math.cos((a+b)/2),.66*math.sin((a+b)/2),1.42],[.74*math.cos(b),.62*math.sin(b),1.1]]))(np.linspace(0,1,20)),.075,lm,8),par=RE) for a,b in ((np.pi/2,np.pi/2+.9),(np.pi/2+1.8,np.pi/2+2.7),(np.pi/2-1.8,np.pi/2-.9))]; inst(tubed(_PI([0,.4,1],A_([[-.72,.1,1.1],[-1.0,.1,1.6],[-1.5,0,2.1]]))(np.linspace(0,1,24)),.075,lm,8),par=RE)
ga=inst(blob(F_('gal',(.86,.50,.16),coat=.35),12,.62,3)); gb=inst(blob(F_('gbe',(.78,.26,.34),coat=.35),10,.46,5)); inst(blob(F_('gga',(.92,.46,.46),coat=.35),6,.27,8),par=gb,p=(.42,-.1,-.12))
k1,k2=F_('kc1',(.42,.28,.62),coat=.35),F_('kc2',(.54,.40,.72),coat=.35); KC=Gate((2.15,-.50,0),k1,k2,h=1.12,w=.22,top=1.0)
for i,(o,sg) in enumerate(KC.h): o.data=beads([[.05*sg,0,.95],[.0,.1,.60],[.02*sg,0,.22],[0,.1,-.18],[.02*sg,0,-.58],[.08*sg,0,-1.0]],[.27,.29,.30,.30,.28,.26],(k1,k2)[i],l=3)
mm=molecule('morphine',(.95,.78,.22),.140); nm=molecule('naloxone',(.86,.16,.50),.140); em=molecule('enkephalin',(.46,.78,.40),.10); MO=[inst(mm) for _ in range(5)]; NA=[inst(nm) for _ in range(5)] if NX else []; EK=[inst(em) for _ in range(2)] if not NX else []
kk=ball(glow('kio',(.62,.34,.92),.25),3,(.125,)*3); KI=Bg(kk,40,((-3.0,3.1),(-1.5,1.5),(-4.7,-1.9)),7,avoid=lambda p:p[0]<.8 and p[2]>-2.9 and p[1]<.6); KO=Bg(kk,4,((1.,3.),(-1.,1.),(2.,4.5)),9); KX=2.15; ix=sorted(range(40),key=lambda i:np.linalg.norm(KI.o[i][1]-A_([KX,-.8,-2.0])))[:20]
PK=A_([-1.15,-.62,.62]); view=std((.4,-13.2,2.6),(0,0,.05),fs=2.4); CH=(150,176)
def frame(f):
    KI.go(f); KO.go(f); wb=lambda j:.14*A_([math.sin(f*.05+j),0,math.cos(f*.045+j)])
    b=ss(f,30,62) if not NX else 1-ss(f,70,96)
    for j,o in enumerate(MO):
        h=A_([[.3,-1.3,3.5],[-2.7,-1.1,4.3],[1.9,-1.0,2.6],[2.6,-1.2,4.2],[-.6,-1.1,4.9]][j]); a=1. if NX else ss(f,2+3*j,30+3*j); p=h+A_([0,0,2.6*(1-a)])+wb(j); r=A_([f*.02+j,.3,f*.015]); w=b if j==0 else 0; put(o,p*(1-w)+PK*w+A_([0,-.35,.7])*math.sin(np.pi*w),r*(1-w)+A_([.25,.5,.2])*w)
    for j,o in enumerate(EK): h=A_([[-1.7,-1.2,2.9],[1.0,-1.2,4.0]][j]); e=ss(f,6+6*j,40+6*j); put(o,h+wb(j+3)+A_([-3.8 if j==0 else 4.,0,.8])*e,(.3,f*.01+j,.2))
    for j,o in enumerate(NA): t=18+8*j; a=ss(f,t,t+34); h=A_([[-2.4,-1.35,2.3],[1.0,-1.3,2.4],[-1.0,-1.3,3.3],[2.7,-1.2,3.3],[-2.9,-1.2,3.4]][j]); w=ss(f,66,96) if j==0 else 0; p=h+A_([(-3.2 if h[0]<0 else 3.2)*(1-a),0,0])+wb(j+2); put(o,p*(1-w)+PK*w+A_([-.5,-.3,.2])*math.sin(np.pi*w),A_([f*.018+j,.4,f*.02])*(1-w)+A_([.25,.4,.3])*w)
    on=ss(f,56,72) if not NX else 1-ss(f,90,112); [put(e,(.05*c*on,.04*s*on,0),(.05*s*on,-.07*c*on,0)) for e,c,s in HX]; put(RE,(-1.15,-.35,0))
    m=ss(f,70,104) if not NX else 1-ss(f,104,140); put(ga,(-1.55-.45*m,-.62,-1.68-.28*m),(0,.5*m,0)); w_=.05*math.sin(f*.2)*m; put(gb,A_([-.70,-.62,-1.78])*(1-m)+A_([KX-.12,-.85,-1.55])*m+A_([0,0,-.35*math.sin(np.pi*m)+w_]),(0,-1.2*m,0))
    k=ss(f,102,114) if not NX else 1-ss(f,102,114); KC.open(1.5*k)
    for j,i in enumerate(ix):
        t=(112+j*4.1) if not NX else (-40+j*7.2); 
        if NX and t>98: continue
        o=KI.o[i][0]; p0=KI.pos(i,f); a=ss(f,t-14,t); s_=np.clip((f-t)/9.,0,1); e=ss(f,t+9,t+34); p1=A_([.5+2.5*((j*.618)%1),-.9+.8*((j*.37)%1),2.0+2.5*((j*.73)%1)]); p=p0*(1-a)+A_([KX,-.62,-1.75])*a; p=p*(1-s_)+A_([KX,-.62,1.6])*s_; put(o,p*(1-e)+(p1+.12*A_([math.sin(f*.05+j),0,math.cos(f*.04+j)]))*e)
