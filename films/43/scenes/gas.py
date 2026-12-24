# in the colon: uncut milk sugar (two rings) sinks to the bacteria, they eat it (20-150), gas gathers into growing bubbles that rise and stretch the wall, water stays in the bowel. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(7); view=std((.3,-13.8,1.5),(0,0,-.45),fs=3.); 
# wall: a wide trough, seen from the front
wm=F_('cw',(.80,.42,.36),bump=.3,nscale=3,coat=.4,mottled=.2); wo=F_('cwo',(.62,.22,.18),bump=.4,nscale=5); a=np.linspace(-np.pi,np.pi,240); y=np.linspace(-1.6,6.5,70); Ag,Yg=np.meshgrid(a,y,indexing='ij'); IN=obj(np.zeros((240*70,3)),grid(240,70),wm); RIM=[obj(np.zeros((240*10,3)),grid(240,10),m) for m in (wm,F_('cws',(.90,.72,.62),bump=.3),wo)]; tb=np.linspace(0,2*np.pi,10)
def shape(a,y,g): h=1+.05*np.sin(y*2.2+1)*(np.abs(np.sin(a*1.5)))-.07*np.exp(-((np.abs(np.sin((a+.5)*1.5))-0)/.10)**2)*(1-.6*g); return A_([2.62*(1+.10*g)*h*np.cos(a),3.35*(1+.07*g)*h*np.sin(a)-.1])
back=inst(ball(F_('dk',(.30,.09,.08),rough=.8,coat=0),4,(4,.1,5)),(0,6.6,0))
# crypt mouths as small pits on the wall
pit=ball(F_('pit',(.50,.18,.18),rough=.7),2,(1,1,.4)); PI=[(inst(pit),r.uniform(-np.pi,np.pi),r.uniform(-1.3,3.5)) for _ in range(240)]
# bacteria in a layer below
bmz=[F_('ba%d'%i,c,bump=.3,coat=.35) for i,c in enumerate(((.42,.58,.34),(.66,.52,.28),(.44,.44,.62)))]; rods=[rodd(.24,.085,m) for m in bmz]; BA=[]; P=[]
for _ in range(6000):
    if len(BA)>=95: break
    x=r.uniform(-1.9,1.9); z=-3.05+x*x*.27+abs(r.normal(0,.50)); yy=r.uniform(-1.4,1.8); p=A_([x,yy,z])
    if all(np.linalg.norm(p-q)>.36 for q in P): P.append(p); BA.append((inst(rods[len(BA)%3]),p,r.uniform(0,6),r.uniform(-1,1)))
hx,hg=hexring(.10),hexring(.10,GALm()); LA=[]
for i in range(60): e=empty(); inst(hx,(-.115,0,0),par=e); inst(hg,(.115,0,0),par=e); j=int(r.integers(len(BA))); LA.append((e,r.uniform(-1.6,1.6),j,r.uniform(),r.uniform(0,6)))
# gas: clear joined molecules in thin bubbles
gm=O2(.045); bub=see('bub',(.80,.90,.96),.13,rough=.05,coat=1.); v4,f4=ico(5); BU=[]
for i in range(11):
    j=int(r.integers(len(BA))); e=empty(); s=inst(data(v4,f4,bub),par=e); M=[(inst(gm,par=e),r.normal(0,1,3),r.uniform(.15,.86)**.5,r.uniform(0,6,3)) for _ in range(12)]; BU.append((e,s,M,BA[j][1],i/11.,r.uniform(.30,.55),r.uniform(0,6)))
FR=[(inst(gm),int(r.integers(len(BA))),r.uniform(),r.uniform(0,6)) for _ in range(60)]; wt=water(.05); WA=[(inst(wt),r.uniform(-np.pi,0),r.uniform(),r.uniform(0,6,3)) for _ in range(70)]
CAP=[A_([-1.15,-.5,2.05]),A_([.05,-.4,2.35]),A_([1.15,-.5,2.05]),A_([-.55,-.7,1.45]),A_([.62,-.7,1.50]),A_([-1.65,-.2,1.35]),A_([1.70,-.2,1.35]),A_([.02,-.8,.85]),A_([-1.05,-.6,.75]),A_([1.1,-.6,.8]),A_([.05,.5,1.7])]
def frame(f):
    g=ss(f,60,196); q=shape(Ag,Yg,g); setv(IN,np.stack([q[0],Yg,q[1]],-1).reshape(-1,3)); c=shape(a,0*a-1.6,g); n=c/np.linalg.norm(c,axis=0)
    for o,(d,w) in zip(RIM,((.05,.075),(.17,.075),(.33,.11))): setv(o,np.stack([(c[0]+n[0]*d)[:,None]+n[0][:,None]*w*np.cos(tb),-1.6+w*np.sin(tb)[None]*np.ones((240,1)),(c[1]+n[1]*d)[:,None]+n[1][:,None]*w*np.cos(tb)],-1).reshape(-1,3))
    for o,b,y_ in PI: p=shape(b,y_,g); put(o,(p[0]*.99,y_,p[1]*.99),(0,-b+np.pi/2,0),s=.045)
    for o,p,ph,t in BA: put(o,p+.05*A_([math.sin(f*.09+ph),0,math.cos(f*.08+ph)]),(t*.6,ph*.4+.25*math.sin(f*.07+ph),t*2))
    for e,x,j,u,ph in LA:
        k=(f+40-150*u)/62.; m=min(max(k,0),1); p=A_([x*.6,5.6,.7+.5*math.sin(ph)])*(1-sm(m))+(BA[j][1]+A_([0,-.2,.12]))*sm(m)+A_([.2*math.sin(ph+5*m),0,0])*(1-m); put(e,p,(ph,ph+3*m,0),s=min(1,6*m,7*(1-m))+1e-3); hide(e,k<=0 or k>=1)
    for o,j,u,ph in FR: k=(f-40-130*u)/40.; m=min(max(k,0),1); put(o,BA[j][1]+A_([.15*math.sin(ph+6*m),-.25,.15+1.7*m]),(ph,3*m,0),s=1.2*min(1,6*m,5*(1-m))+1e-3,hide=k<=0 or k>=1)
    for i,(e,s,M,p0,u,R_,ph) in enumerate(BU):
        t0=38+100*u; gr=ss(f,t0,t0+46); up=ss(f,t0+18,t0+92); wb=.05*math.sin(f*.22+ph); rr=R_*(.25+.75*gr)*ss(f,t0-4,t0+12); p=(p0+A_([0,-.3,.35]))*(1-up)+(CAP[i]*A_([1+.09*g,1,1+.06*g]))*up+A_([.16*math.sin(f*.09+ph),0,.03*math.sin(f*.12+ph)])*(1-.6*up); put(e,p,s=max(rr,1e-3)); hide(e,rr<.01); s.scale=(1+wb,1,1-wb)
        for o,d,q_,rt in M: d=d/np.linalg.norm(d); put(o,d*q_*.80+.05*A_([math.sin(f*.15+rt[0]),math.sin(f*.13+rt[1]),math.cos(f*.12+rt[2])]),rt+f*.05,s=1/max(R_,.2)*.85)
    for o,b,u,rt in WA: k=(f-50-110*u)/50.; m=min(max(k,0),1); p=shape(b,-1.0,g); put(o,(p[0]*(1-(.12+.09*rt[0])*m),-1.35+.25*rt[1]*m,p[1]*(1-(.12+.09*rt[0])*m)),rt+.05*f,s=min(1,8*m)*1.+1e-3,hide=k<=0)
