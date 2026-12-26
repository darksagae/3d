# two platelets face each other: the folded receptors 2b3a stand up (20-60), fibrinogen comes and holds both sides (50-150). 0-160
exec(open(HERE+'/lib.py').read()); r=R3(4); ZL,ZU=-2.15,2.75
ML=Mem(h=.17,r=.088,col=(.86,.60,.72)); MU=Mem(h=.17,r=.088,col=(.86,.60,.72))
ma,mb=F_('ra',(.22,.42,.74),bump=.3,nscale=7,coat=.35),F_('rb',(.30,.66,.80),bump=.3,nscale=7,coat=.35)
hd=beads([[0,0,0],[.16,.05,.10],[-.14,-.04,.12],[.02,0,.24]],[.20,.17,.17,.16],ma); lg=lambda m:beads([[0,0,0],[0,0,.17],[0,0,.34]],[.095,.10,.095],m); LA,LB=lg(ma),lg(mb); tl=beads([[0,0,-.02],[0,0,-.18],[0,0,-.36],[0,0,-.52]],[.08,.075,.075,.09],mb)
def rec(x,y,s): 
    e=empty(); e.parent=None; G=[]
    for k,L_ in ((-1,LA),(1,LB)): inst(tl,(k*.10,0,0),par=e); a=inst(L_,par=e); b=inst(L_,par=e); G.append((k,a,b))
    return e,G,inst(hd,par=e),x,y,s
XS=[-3.55,-2.2,-.85,.5,1.85,3.2]; RC=[]
for s in (1,-1):
    for j,y in enumerate((-.95,.55,2.0)):
        for i,x in enumerate(XS): RC.append(rec(x+(j%2)*.65,y,s)+(i,j))
def pose(R_,k,z):
    e,G,h,x,y,s,i,j=R_; put(e,(x,y,z),(0 if s>0 else np.pi,0,0)); a1=.10+.95*(1-k); lo=.42; up=.42
    knee=A_([lo*math.sin(a1),0,.06+lo*math.cos(a1)]); a2=a1+2.0*(1-k)-.10*k; top=knee+A_([up*math.sin(a2),0,up*math.cos(a2)])
    for g,a,b in G: put(a,(g*.10+0,g*.06,.06),(0,a1,0)); put(b,knee+A_([g*.09,g*.06,0]),(0,a2,0))
    put(h,top+A_([0,0,.10*k]),(0,a2*(1-k)*.6,0)); return z+s*(top[2]+.10*k+.20)
fg=F_('fib',(.93,.70,.34),bump=.3,nscale=6,coat=.3); fd=F_('fibd',(.86,.52,.24),bump=.3,nscale=6,coat=.3)
def fgn(L): # fibrinogen: three knots joined by two thin rods
    return data(*(lambda A,B:(np.vstack([A[0],B[0]]),np.vstack([A[1],B[1]+len(A[0])])))((lambda m:(np.array([v.co for v in m.vertices]),np.array([list(p.vertices) for p in m.polygons])))(beads([[0,0,-L/2],[.07,0,-L/2+.17],[0,0,0],[-.07,.04,.09],[-.07,0,L/2-.17],[0,0,L/2]],[.19,.15,.16,.12,.15,.19],fg)),(lambda P,R:(lambda t,a:(np.concatenate([np.stack([.045*np.cos(a)+k*.035*np.sin(t*9),.045*np.sin(a)+k*.035*np.cos(t*9),t],-1).reshape(-1,3) for k in (-1,1)]),np.vstack([np.array([[i*8+j,i*8+(j+1)%8,(i+1)*8+(j+1)%8,(i+1)*8+j] for i in range(39) for j in range(8)])+k*320 for k in (0,1)])))(*np.meshgrid(np.linspace(-L/2,L/2,40),np.linspace(0,2*np.pi,9)[:-1],indexing='ij')))(0,0)),fg) if False else beads([[0,0,-L/2],[.07,0,-L/2+.17]]+[[.03*math.sin(u*14),.03*math.cos(u*14),(-.5+u)*(L-.62)] for u in np.linspace(.0,1,17)]+[[0,0,0],[.05,.03,.10],[-.07,0,L/2-.17],[0,0,L/2]],[.19,.15]+[.062]*17+[.165,.12,.15,.19],fg)
FL=ZU-ZL-2.05-.55; FM=fgn(FL); FB=[]
for i,R_ in enumerate([q for q in RC if q[5]>0]): x,y=R_[3],R_[4]; FB.append((inst(FM),x,y,54+22*((R_[6]*5+R_[7]*3)%7)/2.4+6*R_[7],r.uniform(0,6,3),r.choice([-1,1])))
FR=[(inst(FM),r.uniform(-4,4),r.uniform(1.0,3.4),r.uniform(-.8,1.6),r.uniform(0,6,3)) for _ in range(5)]
view=std((.6,-12.4,.9),(0,0,-.05),fs=1.2)
def frame(f):
    dz=.16*ss(f,70,150); ML.go(lambda X,Y:0*X+ZL+dz+.04*np.sin(X*.8+f*.03)); MU.go(lambda X,Y:0*X+ZU+.34-dz+.04*np.sin(X*.7+1+f*.03)); tip={}
    for R_ in RC:
        e,G,h,x,y,s,i,j=R_; k=ss(f,14+5*((i*3+j)%5),46+5*((i*3+j)%5)); zz=(ZL+dz+.04*math.sin(x*.8+f*.03)) if s>0 else (ZU-dz+.04*math.sin(x*.7+1+f*.03)); tip[(i,j,s)]=pose(R_,k,zz)
    for (o,x,y,t0,rt,sd),R_ in zip(FB,[q for q in RC if q[5]>0]):
        i,j=R_[6],R_[7]; a=ST(np.clip((f-t0)/40.,0,1)); m=A_([x+.12,y-.02,(tip[(i,j,1)]+tip[(i,j,-1)])/2]); st=A_([x+sd*(6.5-abs(x)*.2),y-.6,.3*sd]); put(o,st*(1-a)+m*a+A_([.05*math.sin(f*.12+i),0,0]),(rt[0]*(1-a),sd*1.35*(1-a)+.03*math.sin(f*.1+j),rt[2]*(1-a)))
    for o,x,y,z,rt in FR: put(o,(x+.9*math.sin(f*.018+rt[0]),y,.3+(z-.3)*.5),(rt[0],1.1+.4*math.sin(f*.02+rt[1]),f*.01))
