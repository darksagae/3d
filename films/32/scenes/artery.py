# an artery of the new kidney cut across, over the years: antibodies touch its lining, the inner layer grows thicker and thicker, the way for blood closes; below, the tubules shrink and scars take their place. 0..210
exec(open(HERE+'/lib.py').read()); r=R3(5); CX,CZ,Y0=0.,1.55,-1.2; NA=320; an=np.linspace(0,2*np.pi,NA+1); NL=[6,34,8,26,24]; U=np.concatenate([np.linspace(0,1,n,endpoint=(k==4))+k for k,n in enumerate(NL)]); NU_=len(U); Ug,Ag=np.meshgrid(U,an,indexing='ij'); u,a=Ug.ravel(),Ag.ravel(); n=nz(np.column_stack([np.cos(a)*2,np.sin(a)*2,u]),3,3); n2=nz(np.column_stack([np.cos(a)*4,np.sin(a)*4,u*3]),6,5)
# rings from inside: lining, inner layer, elastic line, muscle, outer tissue
def colr(k):
    c=np.tile(A_([.95,.74,.66]),(len(u),1)); c=paint(c,u<1,(.90,.44,.36)); c=paint(c,(u<1)*(np.sin(a*44)>.75),(.36,.12,.30)); m=(u>=1)*(u<2); c=paint(c,m,(.97,.86,.78)); w=u-1; c=paint(c,m*(np.sin(w*26*(.25+k)+2.2*n+np.sin(a*5))>.55)*.6,(.86,.66,.60)); c=paint(c,m*(np.sin(a*61+7*w)*np.sin(w*23+a*9)>.86)*min(1,2*k),(.46,.18,.38)); c=paint(c,(u>=2)*(u<3),(.99,.95,.80)); m=(u>=3)*(u<4); c=paint(c,m,(.76,.27,.23)); c=paint(c,m*(np.sin((u-3)*30+1.5*n+a*2)>.4)*.55,(.90,.46,.38)); c=paint(c,m*(np.sin(a*70+11*u)*np.sin(u*31+a*8)>.88),(.32,.10,.24)); o=u>=4; c=paint(c,o*(np.sin((u-4)*22+2.4*n)>.35)*.6,(.99,.88,.80)); return paint(c,o*(u>4.95),(.82,.54,.46))
AW=cmesh('aw',np.zeros((len(u),3)),grid(NU_,NA+1),np.ones((len(u),3))*.5,vmat('awm',rough=.5,bump=.22,ns=5,coat=.15)); YB=np.linspace(0,3.6,26); IN=obj(np.zeros((26*(NA+1),3)),grid(26,NA+1),F_('awi',(.80,.36,.32),bump=.35,nscale=4,coat=.55)); OU=obj(np.zeros((26*(NA+1),3)),grid(26,NA+1)[:,::-1],F_('awo',(.80,.52,.44),bump=.3,coat=.2))
def rings(k):
    fo=.035*np.sin(an*11)*(1-k)+.05*k*np.sin(an*4+1); b0=(1.42*(1-k)+.27*k)*(1+fo); e0=1.49+.03*np.sin(an*11)*(1-.6*k); b1=b0+.075; b2=np.maximum(e0,b1+.02); b3=b2+.055; b4=b3+.40-.10*k; b5=2.42+.03*np.sin(an*3); return [b0,b1,b2,b3,b4,b5]
def ring_xy(B): U0=np.minimum(U.astype(int),4); w=U-U0; B=A_(B); return B[U0]*(1-w)[:,None]+B[U0+1]*w[:,None]
me=rbcd(.27); RB=[(inst(me),r.uniform(),r.uniform(0,2*np.pi),r.uniform(0,1)**.5,r.uniform(0,6,3),i/64.) for i in range(64)]
Y=igY(F_('igg',(.92,.74,.20),coat=.3),1.05); AB=[(inst(Y),r.uniform(0,2*np.pi),r.uniform(),r.uniform(0,6,3)) for _ in range(34)]
collagen(26,(-8,8),(2.6,5.2),(-6.6,6.6),4); tb=ball(F_('tbo',(.92,.68,.60),bump=.3,coat=.25),3,b=.05); nu=ball(F_('nu'),2); TB=[]
for j,(x,z,R) in enumerate(((-2.45,-2.75,1.05),(.0,-2.95,1.10),(2.45,-2.75,1.04),(-1.25,-4.95,1.0),(1.25,-4.95,1.0),(-3.6,-4.8,.95),(3.6,-4.8,.95))):
    for k in range(10): b=2*np.pi*k/10+x; TB.append((inst(tb),inst(nu),x,z,R,b,j))
fm=F_('scr',(.94,.80,.72),rough=.55,bump=.2,coat=.1); SC=[]
for i in range(150): x,z=r.uniform(-3.9,3.9),r.uniform(-6.0,-1.6); L=r.uniform(.7,1.5); th=r.uniform(-.7,.7); q=np.linspace(-.5,.5,18); SC.append((inst(tubed(np.column_stack([q*L*math.cos(th),0*q,q*L*math.sin(th)+.10*np.sin(q*8+i)]),r.uniform(.018,.034),fm,6)),A_([x,r.uniform(-.55,.2),z]),r.uniform()))
view=std((.4,-13.2,1.3),(0,0,.0))
def frame(f):
    k=ss(f,14,186)**.9; B=rings(k); R=ring_xy(B); ca,sa=np.cos(an)[None],np.sin(an)[None]; setv(AW,np.stack([CX+R*ca,np.full_like(R,Y0)+.02*n.reshape(R.shape),CZ+R*sa],-1).reshape(-1,3)); setc(AW,np.clip(colr(k),0,1))
    for o,b in ((IN,B[0]),(OU,B[5])): setv(o,np.stack([CX+np.repeat((b*np.cos(an))[None],26,0),Y0+np.repeat(YB[:,None],NA+1,1),CZ+np.repeat((b*np.sin(an))[None],26,0)],-1).reshape(-1,3))
    rm=1.42*(1-k)+.27*k; fit=max(rm-.24,.0); show=np.clip((rm/1.42)**2*1.05,.09,1)
    for o,u0,b,q,rt,i in RB: g=(f/64.+u0)%1; put(o,(CX+fit*q*math.cos(b),Y0+3.0-3.7*g,CZ+fit*q*math.sin(b)),rt+f*.03,s=min(1,8*g,6*(1-g))*min(1,rm/.30)*float(np.clip((show-i)*14,0,1))+1e-4,hide=i>show)
    for ia,(o,b,u0,rt) in enumerate(AB): lim=float(np.clip((max(.05,(rm-.2)/1.22)-ia/34.)*14,0,1)); g=(f/90.+u0)%1; rr=float(np.interp(b,an,B[0])); d=(.55 if rm>.7 else .16)*abs(2*g-1)**2+.13; q=max(rr-d,.02); on=min(1,8*g,8*(1-g)); put(o,(CX+q*math.cos(b),Y0-.12,CZ+q*math.sin(b)),(0,np.pi/2-b+.5*abs(2*g-1),0),s=on*min(1,.45+rm)*lim+1e-4,hide=lim<=0)
    for o,m,x,z,R_,b,j in TB: s=1-.50*ss(f,50+7*j,190); w=ss(f,120+6*j+2*(b%3),200); put(o,(x+R_*s*.74*math.cos(b),.15,z+R_*s*.74*math.sin(b)),(0,-b,0),A_([R_*.33*(1-.30*w),.30,R_*.27])*s**.8); put(m,(x+R_*s*.80*math.cos(b),-.14*s,z+R_*s*.80*math.sin(b)),s=R_*.095*s**.6)
    for o,p,u0 in SC: g=ss(f,46+110*u0,86+110*u0); put(o,p,s=A_([g,1,1])*1.+1e-4,hide=g<=.01)
