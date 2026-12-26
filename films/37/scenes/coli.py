# the lining of the bladder. 0..40 urine flows, rods drift in; 30..100 those with hairs hold on; 90..180 they multiply; 150..240 white cells come up between the cells and eat; the urine turns cloudy
exec(open(HERE+'/lib.py').read()); r=R3(14); um=F_('umb',(.88,.52,.46),bump=.32,nscale=4,coat=.45); EN=Endo(-1.55,2.15,4,5,-1.0,um); un=F_('sub',(.80,.40,.36),bump=.4,nscale=3)
bk=obj(A_([[-12,8.2,-14],[12,8.2,-14],[12,8.2,14],[-12,8.2,14]],float),A_([[0,1,2,3]]),F_('bk',(.62,.36,.10),bump=.3,nscale=1.0,mottled=.3,coat=0,rough=.9))
def col(x,z,d): n=nz(np.column_stack([x,z]),2.4,3,24); c=np.tile(A_([.84,.48,.42]),(len(x),1))*(1+.07*n)[:,None]; a=x/1.05+.25*np.sin(z*2.6); b=z/.72+.18*np.sin(x*3.1); k=np.minimum(.5-np.abs((a%1)-.5),.5-np.abs(((b+.5*(np.floor(a)%2))%1)-.5)); c=paint(c,(k<.045)*(d<2.6),(.56,.22,.20)); da,db_=(a%1)-.5,((b+.5*(np.floor(a)%2))%1)-.5; c=paint(c,((da/.20)**2+(db_/.24)**2<1)*(d<2.6),(.36,.14,.36)); c=paint(c,sm((d-2.6)/.12),mix((.90,.68,.60),(.80,.54,.46),(np.sin(z*14+2*n)>.2)*1.)); return c
section((-7,7),lambda x,y:-1.86+0*x,-7.5,col,y=-2.2,nx=900,nz_=380,back=6)
# rods with hairs
rm=F_('ecoli',(.24,.44,.62),bump=.25,nscale=7,coat=.4); hm=F_('pili',(.74,.84,.92),coat=.2,bump=.05); bodyR=rodd(.34,.155,rm); PIL=[]
def hairy(seed,n=26):
    q=R3(seed); P=[]
    for _ in range(n):
        a,x=q.uniform(0,2*np.pi),q.uniform(-.32,.32); d=A_([.25*x/.34,math.cos(a),math.sin(a)]); s=A_([x,0,0])+d*.13; L=q.uniform(.22,.36); w=q.normal(0,.05,3); P.append(tubed(np.array([s,s+d*L*.5+w,s+d*L+w*1.6]),.0095,hm,5))
    return P
HP=[hairy(k) for k in range(4)]; fm=[tubed(np.column_stack([-.34-np.linspace(0,1.25,40),.075*np.sin(np.linspace(0,14,40))*np.linspace(.2,1,40),.075*np.cos(np.linspace(0,14,40))*np.linspace(.2,1,40)]),.013,hm,5)]
def rod_(k,hair=True): 
    e=empty(); inst(bodyR,par=e); [inst(m,par=e) for m in (HP[k%4] if hair else [])]; inst(fm[0],par=e); return e
ST=[]
for i in range(9): x=(-3.1,-1.9,-.8,.25,1.25,2.3,3.3,-2.5,1.8)[i]; y=(-1.5,-.2,-1.6,-.5,-1.55,-.1,-1.3,1.6,1.7)[i]; ST.append((rod_(i),A_([x,y,-1.02]),26+i*8,r.uniform(-.5,.5),r.normal(0,1,3)))
KD=[]   # daughters: each settled rod divides
for i in range(26): j=i%9; g=i//9; KD.append((rod_(i+1),j,96+g*26+j*4,r.uniform(0,6.28),.46+.36*g+r.uniform(0,.12)))
LO=[(rod_(i,False),r.uniform(0,15),r.uniform(-1.2,3),r.uniform(.2,4.6),r.normal(0,1,3)) for i in range(9)]
wa=ball(glow('gold2',(1.,.60,.10),.6),2,(.045,)*3); UR=[(inst(wa),r.uniform(0,15),r.uniform(-1.6,4),r.uniform(-.6,6.2)) for _ in range(130)]
NE=[(neutrophil(.80,6+i),x,y,t0) for i,(x,y,t0) in enumerate(((-1.35,-1.0,140),(2.05,-1.0,156),(.55,.9,170)))]; NF=[(neutrophil(.62,20+i),r.uniform(-3.4,3.4),r.uniform(.4,3.2),z,196+i*6) for i,z in enumerate((3.9,2.7,4.7,1.7))]; pr=ball(F_('deb',(.93,.88,.72),coat=.1),2,b=.2); DB=[(inst(pr),r.uniform(0,15),r.uniform(-1.4,3),r.uniform(-.4,5.6),r.uniform(.03,.07),r.uniform(170,235)) for _ in range(110)]
view=std((.6,-12.6,3.6),(0,0,.25),fs=5.)
def frame(f):
    cy=2*np.pi*f/40.; fl=15*f/120.
    for o,x,y,z in UR: put(o,((x+fl)%15-7.5,y,z))
    for o,x,y,z,v in LO: X_=(x+fl*.8)%15-7.5; put(o,(X_,y,z+.12*math.sin(cy+v[0])),(v[0]+f*.02,.25*math.sin(cy*.5+v[1]),.3*v[2]))
    for e,p,t0,a,v in ST:
        u=ss(f,t0-34,t0); s=p+A_([-7.4-1.2*abs(v[0]),-.2,4.2+.8*v[1]]); m=p+A_([-2.4,0,1.0]); q=(1-u)**2*s+2*u*(1-u)*m+u*u*p; tr=u*.05*math.sin(cy+a*9); put(e,q,(v[0]*(1-u)*2,.18*math.sin(a*7)*(1-u)+tr,np.pi+a),s=1.12)
    for e,j,t0,a,d in KD: u=ss(f,t0,t0+22); p=ST[j][1]; b=ST[j][3]; q=p+A_([d*math.cos(a)*u,.45*d*math.sin(a)*u,(.30 if d>.8 else .02)*u+.0]); put(e,q,(0,.05*math.sin(cy+a),np.pi+b+u*(a%1.2-.6)),s=1.12*max(u,.02) if u<.35 else 1.12*(.35+.65*u),hide=f<t0)
    for c,x,y,t0 in NE: u=ss(f,t0,t0+44); c.at((x,y,-3.1+2.62*u),(0,.10*math.sin(cy*.5+x),0),(1+.12*(1-u),1,1-.12*(1-u)+.05*math.sin(cy))); hide(c.e,f<t0)
    for c,x,y,z,t0 in NF: u=ss(f,t0-46,t0); c.at((x-(1-u)*8,y,z+.08*math.sin(cy+x)),(0,(1-u)*2+.1*math.sin(cy*.5+z),0)); hide(c.e,f<t0-46)
    for o,x,y,z,s,t0 in DB: put(o,((x+fl*.7)%15-7.5,y,z),(x,z,0),s=max(s*ss(f,t0-60,t0),1e-3))
