# twelve filters above one vessel with creatinine (pale green). 0..119 loop; 120..275 the filters die one by one: first the dots hardly change, after the half they pile up
exec(open(HERE+'/lib.py').read()); r=R3(12); obj(A_([[-9,2.6,-10],[9,2.6,-10],[9,2.6,11],[-9,2.6,11]],float),A_([[0,1,2,3]]),F_('bk',(.50,.20,.17),bump=.5,nscale=1.5,mottled=.4,coat=0,rough=.9))
def ringq(z0,R,m,x=np.linspace(-6,6,80)): a=np.linspace(0,np.pi,30); X,Aa=np.meshgrid(x,a,indexing='ij'); obj(np.stack([X,R*np.sin(Aa),z0+R*np.cos(Aa)],-1).reshape(-1,3),grid(80,30),m); [tube(np.column_stack([x,0*x,z0+s*(R+.07)+.03*np.sin(x*2+s)]),.10,F_('vr',(.86,.38,.34),bump=.3),10) for s in (1,-1)]
VZ,VR=-1.45,.78; ringq(VZ,VR,F_('vb',(.50,.07,.07),bump=.35,nscale=4))
cup,tubm=F_('cup',(.90,.60,.52),bump=.3,nscale=5),F_('pcr',(.92,.52,.36),bump=.3); live=F_('kn',(.78,.10,.08),bump=.3,coat=.5); dead=F_('kd',(.62,.56,.50),bump=.5,nscale=8,rough=.8,coat=0); GX=[(-2.05+1.37*i,3.55-1.5*j) for j in range(3) for i in range(4)]; ORD=[5,2,8,11,1,6, 9,3,4,0]   # ten of twelve die
v,f_=ico(4); k_=(v[:,1]>-.02)&~((v[:,0]>.5)&(np.hypot(v[:,1],v[:,2])<.34)); cm=data(v*.50*A_([1,.8,1]),f_[k_[f_].all(1)][:,::-1],cup); a=np.linspace(.36,2*np.pi-.36,90); rim=tubed(np.column_stack([.50*np.cos(a),0*a,.50*np.sin(a)]),.045,cup,9)
def knot(m,s): q=R3(s); t=np.linspace(0,2*np.pi,260); P=np.column_stack([.26*np.cos(5*t+.4)*(1+.25*np.sin(7*t)),.16*np.sin(6*t+s),.27*np.sin(7*t+1.3)]); return tubed(P,.052,m,9)
G=[]
for i,(x,z) in enumerate(GX):
    e=empty((x,0,z)); inst(cm,par=e); inst(rim,par=e); lv=inst(knot(live,i),par=e); dd=inst(knot(dead,i),par=e); st=np.linspace(0,1,24); [tube(np.column_stack([x+.47+.42*st,0*st,z-.10*st**2*3+s*.13]),.035,tubm,8) for s in (1,-1)]; G.append((e,lv,dd))
    pz=np.linspace(0,1,40); tube(np.column_stack([x-.42-.12*np.sin(np.pi*pz),.55+0*pz,z+(VZ+VR-z)*pz]),.045,F_('art',(.80,.16,.13),bump=.3),8)
TD=[999]*12
for n_,i in enumerate(ORD): TD[i]=122+n_*13
rb=rbcd(.34); RB=[(inst(rb),-6+12*i/9.,r.uniform(.1,.55),VZ+r.uniform(-.38,.38),r.uniform(0,6,3)) for i in range(9)]
cr=beads([[0,0,0],[.085,0,.05],[-.08,0,.05],[0,0,-.095]],[.075,.055,.055,.06],F_('cr',(.62,.95,.55),coat=.5,rough=.25,bump=.05),j=.02); NT=150; T_=[]
frac=lambda f:sum(1-ss(f,t,t+18) for t in TD)/12.; lvl=lambda f:(lambda k:min(1,.13/min(1,k*1.75)**1.0+0))(frac(f))   # the rest works harder at first
FT=np.arange(0,301); LV=np.maximum.accumulate([lvl(f) for f in FT]); LV=LV/LV.max()
for i in range(NT): u=(i+.5)/NT; T_.append((inst(cr),r.uniform(-6,6),-.25+.1*r.normal(),VZ+r.uniform(-.55,.55),r.uniform(0,6,3),float(np.interp(u,LV,FT)) if u>LV[0] else -99))
gd=ball(glow('gold2',(1.,.50,.03),.9),2); GO=[(inst(gd),i%12,(i//12)/4.) for i in range(48)]; CU=[(inst(cr),i%12,(i//12)/2.) for i in range(24)]
view=std((.4,-11.8,1.9),(0,0,.95),fs=24)
def frame(f):
    cy=2*np.pi*f/60.; fr=frac(f)
    for i,(e,lv,dd) in enumerate(G): s=ss(f,TD[i],TD[i]+18); big=1+.24*ss(1-fr,.05,.5)*(TD[i]>900 or s<.02); put(lv,s=max((1-.35*s)*(big if s==0 else 1.0*(1-s)+1*s),1e-3)*(1.02 if s<1 else .6)); put(dd,s=.55+.35*s,hide=s<=0)
    for o,x,y,z,ph in RB: put(o,((x+6+12*f/120.)%12-6,y,z),ph+A_([0,.0,0]))
    for o,x,y,z,ph,t in T_:
        w=x+6+12*f/120.; w0=x+6+12*t/120.; sh=t<0 or math.floor(w/12)>math.floor(w0/12); put(o,(w%12-6,y,z+.04*math.sin(cy+ph[0])),ph,s=1.,hide=not sh)
    for o,i,a in GO: k=(a+f/60.)%1; x,z=GX[i]; ok=(math.floor(a+f/60.)-a)*60<TD[i]+4; put(o,(x+.05+.95*k,-.20,z-.02+.10*(1-k)-.30*max(0,k-.45)**2),s=.045*min(1,k*8)*(1-sm((k-.9)/.1))+1e-4,hide=not ok)
    for o,i,a in CU: k=(a+f/60.)%1; x,z=GX[i]; ok=(math.floor(a+f/60.)-a)*60<TD[i]+4; put(o,(x+.05+.95*k,-.26,z+.02-.30*max(0,k-.45)**2),s=.62*min(1,k*8)*(1-sm((k-.9)/.1))+1e-4,hide=not ok)
