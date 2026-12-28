# the skin of a muscle cell, with the pulling threads inside. MODE=beta: 0..60 squeezed, salbutamol docks 14..56, cyclic AMP 60 on, muscle lets go 70..118, loop 120..239
# MODE=chol: 0..119 loop: acetylcholine from the nerve keeps the muscle squeezed; 120..170 ipratropium takes the seats, 172..215 it lets go
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','beta'); BT=MD=='beta'; r=R3(8)
X=np.linspace(-8,8,160); Z=np.linspace(-12,10,300); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); n1=nz(q,.8,3,20); w1=sm((q[:,1]+.12*n1)/.7+.5); c=A_([.20,.10,.095])*w1[:,None]+A_([.36,.085,.08])*(1-w1)[:,None]; cmesh('bed',np.column_stack([q[:,0],5.2+0*n1,q[:,1]]),grid(160,300)[:,::-1],np.clip(c*(1+.10*n1)[:,None],0,1),vmat('bed',rough=.9,bump=.35,ns=1.6,coat=0,mott=.25))
Mem(h=.17,r=.088,col=(.84,.40,.34)); ZT=1.55
E1=empty((0,0,ZT)); 
for o in list(scn.objects):
    if o.name.startswith('i') and o.parent is None and o.type=='MESH' and abs(o.location.z)<.5: o.location.z+=ZT
# receptor: seven rods in a ring, a seat on top
RX=((-2.05,-.95),(.05,-1.0),(2.15,-.92)); ca,cb=((.10,.40,.62),(.26,.60,.80)) if BT else ((.46,.24,.62),(.66,.44,.80)); A,B=F_('ra',ca,bump=.25,coat=.35),F_('rb2',cb,bump=.25,coat=.35); RE=[]
for x,y in RX:
    e=empty((x,y,ZT)); g=[]
    for k in range(7):
        a=2*np.pi*k/7+.45; p=A_([.36*math.cos(a),.26*math.sin(a)+.12,0]); tl=.13*math.cos(a*2); P=np.column_stack([p[0]+np.linspace(tl,-tl,14),np.full(14,p[1]),np.linspace(.24,-.66,14)]); g.append(inst(tubedr(P,.098,A if k%2 else B,10),par=e))
        a2=2*np.pi*(k+1)/7+.45; s=1 if k%2 else -1; z_=.24 if s>0 else -.66; s0,s1=p+A_([tl*s,0,z_]),A_([.36*math.cos(a2)+.13*math.cos(a2*2)*s,.26*math.sin(a2)+.12,z_]); m=(s0+s1)/2+A_([0,0,.17*s]); inst(tubed(curve([s0,m,s1],14),.045,A if k%2 else B,7),par=e)
    RE.append(e)
# helper protein under the receptor, and the enzyme that makes the messenger
gm=F_('gp',(.86,.56,.20),bump=.3,coat=.3); GP=[inst(cen(beads([[-.16,0,0],[.16,.04,.02],[0,.05,-.20]],[.20,.18,.17],gm)),(x,y,ZT-.98)) for x,y in RX]
em=F_('enz',(.34,.58,.38),bump=.3,coat=.3); EN=[inst(beads([[-.20,0,.06],[.20,0,.06],[-.18,.03,-.30],[.18,.03,-.30],[0,.05,-.72],[-.24,0,-.66],[.24,0,-.66]],[.19,.19,.19,.19,.20,.18,.18],em),(x+1.05,y,ZT)) for x,y in (RX if BT else ())]
# the squeezing threads: thin ones fixed to dense bodies, thick ones between them
db=F_('dense',(.40,.10,.16),bump=.4); th_=F_('thin',(.96,.66,.42),bump=.2); mk=F_('thick',(.70,.12,.12),bump=.3,coat=.3); hd=F_('hd2',(.86,.30,.26)); ROW=[]
tn=tubed(np.column_stack([np.linspace(0,1.55,40),.035*np.cos(np.linspace(0,26,40)),.035*np.sin(np.linspace(0,26,40))]),.042,th_,7); tkP=np.column_stack([np.linspace(-.78,.78,20),np.zeros(20),np.zeros(20)]); tk=tubedr(tkP,.095*np.clip(1-np.abs(np.linspace(-1,1,20))**8,.05,1),mk,12); bdm=ball(db,3,(.15,.26,.42),b=.08); hdm=ball(hd,2,(.05,.05,.075))
for j,z in enumerate((-1.25,-2.35,-3.45)):
    cells=[]
    for i in range(-2,4): cells.append((i,inst(bdm),[inst(tn),inst(tn),inst(tn),inst(tn)],inst(tk),[inst(hdm) for _ in range(12)]))
    ROW.append((z,-.55+.35*j,(j%2)*.5,cells))
# signals and drugs
MS=[]; mm=ball(glow('msg',(1.,.82,.20) if BT else (.30,.86,.70),.45),3,(.085,.085,.085) if not BT else (.075,.075,.105)); NM=60
for i in range(NM): MS.append((inst(mm),i%3,r.uniform(),r.normal(0,1,3),r.integers(3)))
dm=F_('drug',(.92,.10,.42) if BT else (.96,.40,.10),rough=.25,coat=.6,mottled=.05); DR=[inst(cen(blob(dm,6,.17 if BT else .20,3+i))) for i in range(9)]; SD=[r.normal(0,1,3) for _ in DR]
if not BT:
    ac=F_('ach',(.70,.92,.40),coat=.5,rough=.25); am=beads([[-.08,0,0],[.07,0,.02]],[.085,.065],ac); AC=[(inst(am),i%3,(i//3)/8.+.041*(i%3),r.normal(0,1,3)) for i in range(24)]
    nm=F_('nerve',(.92,.80,.46),bump=.3,nscale=4,coat=.4); inst(tubedr(curve([[-4.6,.6,7.4],[-3.2,.5,6.3],[-1.2,.3,5.2],[0,.2,4.72]],80),np.interp(np.linspace(0,1,80),[0,.7,1],[.24,.27,.33]),nm,18)); inst(ball(nm,4,(1.65,.95,.62),b=.05,fr=3),(.1,.2,4.55)); vs=ball(see('ves',(.70,.92,.40),.9),2,(.10,)*3); [inst(vs,(.1+r.uniform(-1.3,1.3),-.72+.12*abs(r.normal()),4.42+r.uniform(-.28,.3))) for _ in range(22)]
view=std((.7,-12.4,2.5),(0,0,.25),fs=30)
def frame(f):
    con=(1-ss(f,70,118)) if BT else (1-ss(f,172,215)); T0=[34,44,54] if BT else [142,150,160]; tr=.05*con*math.sin(2*np.pi*f/20.)
    for z,y,off,cells in ROW:
        L=2.95-.95*con
        for i,b,tt,k,hh in cells:
            x=(i-.5+off)*L+.12; b.location=(x,y,z); b.scale=(1,1,1+.18*con)
            for m,o in enumerate(tt): s=1 if m<2 else -1; dz=.16 if m%2 else -.16; put(o,(x+s*.06,y,z+dz*1.05),(0,0,0 if s>0 else np.pi))
            xm=x+L/2; k.location=(xm,y,z); a_=.45*math.sin(2*np.pi*f/20.)*con
            for m,o in enumerate(hh): xx=-.62+(m//2)*.25; sd=1 if m%2 else -1; put(o,(xm+xx+.05*a_*(1 if xx<0 else -1),y-.03,z+sd*(.105+.03*con)),(0,a_*sd*(1 if xx<0 else -1),0))
    for i,(x,y) in enumerate(RX):
        k=ss(f,T0[i],T0[i]+10); act=k if BT else 1-k; RE[i].scale=(1+.06*act,1,1-.03*act); g=GP[i]; mv=(ss(f,T0[i]+6,T0[i]+22)) if BT else act*(.5+.5*math.sin(2*np.pi*f/40.+i)); g.location=(x+(.62 if BT else .25)*mv,y-.02,ZT-.98-(.06 if BT else .22)*mv)
    for i,o in enumerate(DR):
        j=i%3; v=SD[i]; use=i<3; t1=T0[j]+(0 if use else 14+3*i); x,y=RX[j]; st=A_([x+1.4*v[0],-1.5,7.2]); u=ss(f,t1-34,t1)
        if use: p=st*(1-u)+A_([x,y-.02,ZT+.36])*u+A_([.3*math.sin(u*6+v[1]),0,0])*(1-u)
        else: w=max(0,(f-t1+34)/90.); p=A_([x+1.6*v[0]+(1.2 if v[0]>0 else -1.2)*w*4.2,-1.4,7.2-5*min(w*1.6,1)**.8+.7*max(0,w-.6)])
        put(o,p,(3*(1-u)+i,2*(1-u),0),hide=f<t1-34)
    for o,j,u,v,w in MS:   # messenger: made at the wall, drifts down to the threads, is used up there
        P=60.; n=f/P+u; k=n%1; born=f-k*P; on_=(born>=T0[j]+20) if BT else (born<T0[j]+4); x,y=(RX[j][0]+(1.05 if BT else .1)),RX[j][1]; a=A_([x,y-.25,ZT-.95]); b=A_([x+1.0*v[0],-.95,(-1.25,-2.35,-3.45)[w]+.1*v[1]]); s=k**.85; p=a*(1-s)+b*s+A_([.22*math.sin(7*k+v[2]),-.1*math.sin(np.pi*k),0]); put(o,p,(v[0]+3*k,2*k,0),s=max(min(k*9,(1-k)*9,1),1e-3),hide=not on_)
    if not BT:
        for o,j,u,v in AC:
            P=60.; k=(f/P*1+u)%1; born=f-k*P; x,y=RX[j]; bl=f-k*P+.45*P>T0[j]-2; a=A_([.1+(x*.45)+.2*v[0],-.80,4.2]); b=A_([x+.10*v[0],y-.08,ZT+.40]); 
            if k<.45: s=k/.45; p=a*(1-s)+b*s+A_([.22*math.sin(s*5+v[1])*(1-s),0,0])
            elif not bl: s=(k-.45)/.55; p=b+A_([.02*math.sin(s*20),0,-.02]) if s<.45 else b+A_([(s-.45)*3.0*(1 if v[0]>0 else -1),-.35*(s-.45),1.0*math.sin((s-.45)*2.4)])
            else: s=(k-.45)/.55; p=b+A_([0,0,.30])*min(1,s*4)+A_([s*3.2*(1 if v[0]>0 else -1),-.3*s,1.6*s])
            if k<.45 and bl: p=p+A_([0,0,.30])*sm(k/.45)
            put(o,p,(k*4+v[0],k*3,0),s=max(min(1,k*12,(1-k)*8),1e-3))
