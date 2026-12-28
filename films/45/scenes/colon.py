# inside the colon: green conjugated bilirubin drifts in from the left, bacteria take off its two sugar rings and turn it brown; brown stool on the right; a little goes into the blood below. loop 0..119
exec(open(HERE+'/lib2.py').read()); r=R3(5); view=std((.3,-13.6,1.6),(0,0,-.35),fs=2.8); T=120.; w0=2*np.pi/T; ZS=-1.75
def colf(x,z,d):
    n=nz(np.c_[x,z],2,3); c=np.tile(A_([.86,.52,.46]),(len(x),1))*(1+.06*n)[:,None]; cr=np.abs((x*1.25+.05*n)%1-.5); g=(d<1.25)*(d>.10); c=paint(c,g*np.exp(-((cr-.0)/.09)**2),(.52,.20,.22)); c=paint(c,g*np.exp(-((cr-.17)/.05)**2)*(np.sin(d*30)>.1)*.8,(.96,.84,.72)); c=paint(c,np.exp(-((d-1.42)/.06)**2)*.8,(.62,.22,.20)); c=paint(c,sm((d-1.5)/.1)*sm((3.6-d)/.1)*.5,(.95,.78,.66)); return paint(c,sm((d-3.6)/.1),(.60,.19,.16))
section((-7,7),lambda x,y:ZS+.10*np.sin(x*1.1)*np.cos(y*.8)+.05*np.sin(x*3.93+y),-9.,colf,y=-1.1,back=5,topcol=(.90,.58,.50)); X=np.linspace(-7.5,7.5,200); Zb=np.linspace(-1.9,8,120); XX,ZZ=np.meshgrid(X,Zb,indexing='ij'); obj(np.stack([XX,4.9-1.1*np.abs(np.sin(XX*.62+.4))**.5+.1*np.sin(ZZ*2+XX),ZZ],-1).reshape(-1,3),grid(200,120),F_('cow',(.74,.38,.33),bump=.35,nscale=3,coat=.4))
TB=Tube(x=(-7.5,7.5),z=-4.25,y=-1.9,wall=.12,m=F_('ti',(.80,.32,.28),bump=.3)); TB.set(lambda x:.60+0*x); RB_=LoopRed(5,(-6,6),(-2.0,-1.7),(-4.5,-4.0),.36,120,4)
cols=((.46,.58,.80),(.72,.50,.72),(.44,.66,.50),(.84,.62,.36)); rod=[rodd(.26,.10,F_('ro%d'%i,c,bump=.2,coat=.4),.03*(i-1)) for i,c in enumerate(cols)]; BC=[(inst(rod[i%4]),p,r.uniform(0,6,3)) for i,p in enumerate(spread(46,((-3.7,1.9),(-1.4,1.6),(ZS+.35,4.6)),.80,7))]; hr=tube(np.c_[np.linspace(0,1,9)*0,np.linspace(0,1,9)*0,np.linspace(0,1,9)*.001],.001,F_('hx',(.5,.5,.5)),4)
st=[F_('st%d'%i,c,rough=.7,bump=.7,nscale=6,coat=.15,mottled=.25) for i,c in enumerate(((.36,.19,.07),(.42,.23,.09)))]; q=R3(9); [inst(lump(20+i%7,q.uniform(.55,.95),st[i%2],.18,4),(3.0+q.uniform(-.55,1.4),q.uniform(-.6,1.8),ZS+.5+q.uniform(0,2.9)),q.uniform(0,6,3)) for i in range(26)]
brn=F_('brb',(.50,.26,.07),coat=.5,bump=.1); B=[bilir(.74,GRm()),bilir(.74,BRm()),bilir(.74,brn)]; su=hexring(.115,F_('gluc',(.95,.93,.86),coat=.4))
MO=[]
for i in range(26): e=empty(); MO.append((e,[inst(m,par=e) for m in B],[inst(su,par=e) for _ in (0,1)],i/26.,r.uniform(-1.3,-.5),r.uniform(ZS+.7,4.0),r.uniform(0,6),i%7==3))
def frame(f):
    w=w0*f; RB_.go(f)
    for o,p,rt in BC: put(o,p+.09*A_([math.sin(w+rt[0]),math.sin(w+rt[2])*.4,math.cos(w+rt[1])]),rt+A_([0,.25*math.sin(w+rt[2]),0]))
    for e,b,s,u,y,z,ph,low in MO:
        k=(f/T+u)%1; x=-4.4+7.4*k; zz=z+.18*math.sin(6*k+ph)-(z-ZS-1.4)*.35*ss(k,.6,1)
        p=A_([x,y,zz]); 
        if low: d=ss(k,.62,1); p=p*(1-d)+A_([1.2,-2.0,-4.2])*d
        put(e,p,(0,ph+4*k,0),s=min(1,10*k,9*(1-k))+1e-3); a=ss(k,.28,.36); c=ss(k,.50,.60); hide(b[0],a>.5); hide(b[1],a<=.5 or c>.5); hide(b[2],c<=.5)
        for j,o in enumerate(s): sg=1 if j else -1; g=ss(k,.20+.05*j,.40+.05*j); put(o,(sg*(.28+.9*g),-.05,-.22+.5*g),(0,3*g,0),s=1-ss(k,.36+.05*j,.44+.05*j)+1e-3)
