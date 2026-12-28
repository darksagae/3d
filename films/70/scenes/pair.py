# a vein of the bowel. Male and female find each other (0-60), she lies down in his groove (56-104), they hold on with their suckers and she lays eggs (118-239)
exec(open(HERE+'/lib.py').read()); r=R3(3); VR_=1.75; VZ=-.15; T_B=Tube((-7,7),z=VZ,y=.55,wall=.20,n=34,Rc=.34,sp=1.7,seed=5,q=.86); collagen(26,(-6,6),(.6,2.8),(-6.2,-2.5),4); collagen(18,(-6,6),(.6,2.8),(2.2,5.8),5)
n=130; m1=vmat('mal',rough=.34,bump=.30,ns=16,coat=.45,mott=.08); m2=vmat('fem',rough=.28,bump=.12,ns=10,coat=.6,mott=.05); t=np.linspace(0,1,n); ML=cmesh('male',np.zeros((n*91,3)),male_f(n),male_c(n),m1); FM_=cmesh('fem',np.zeros((n*19,3)),grid(n,19),fem_c(n),m2); suk=F_('suk',(.80,.56,.46),rough=.28,bump=.2,coat=.6); MO,MV=inst(cup(.20,suk)),inst(cup(.27,suk)); FO_=inst(cup(.085,suk)); STK=[None]; STR=bpy.data.objects
EGS=[(inst(eggmesh(.21,.085,'side',k)),k) for k in range(11)]; EP=[A_([x,-.50+.10*math.sin(k*2.1),z]) for k,(x,z) in enumerate(((1.75,-1.46),(2.25,-1.38),(1.35,-1.50),(2.7,-1.42),(1.98,-1.22),(2.45,-1.16),(1.55,-1.27),(3.1,-1.30),(2.2,-.98),(2.85,-1.06),(1.8,-1.02)))]
view=std((1.8,-12.6,1.9),(.12,0,-.95),fs=4.5,lens=44)
def mpath(f):
    u=ss(f,0,58); x=np.linspace(0,1,n); amp=.30*(1-.45*ss(f,100,125)); P=np.column_stack([1.85-4.6*x,-.42+0*x,.02+amp*np.sin(x*5.2-f*.10)*(.35+.65*x)-.10*x]); g=ss(f,100,126); P[:,2]-=g*(.42+.35*np.exp(-(x/.30)**2)); P[:,0]+=-2.6*(1-u); P[:,2]+=.25*(1-u); return P
def gpath(Q):   # line of the groove, a little in front of the male's axis
    T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; d=A_([0,-1,-.25]); D=d-T*(T@d)[:,None]; D/=np.linalg.norm(D,axis=1)[:,None]; return Q+D*.13
def frame(f):
    Q=mpath(f); setv(ML,male_v(Q,R=.46)); G=gpath(Q); x=np.linspace(0,1,n); s=np.linspace(-.06,.93,n); inn=np.stack([np.interp(s,x,G[:,i]) for i in range(3)],-1); T0=(G[0]-G[4])/np.linalg.norm(G[0]-G[4]); 
    fr=np.clip((.20-x)/.20,0,1); sw=.10*np.sin(f*.13); inn=inn+fr[:,None]**1.6*A_([.66+sw*.4,-.20,-.30+sw]); 
    free=np.column_stack([2.6-4.7*x+1.2*(1-ss(f,0,60)),-.70+0*x,.95+.26*np.sin(x*7.5+f*.15)]); w=ss(f*np.ones(n),56+22*x,86+20*x) if False else np.array([ss(f,56+22*q,84+22*q) for q in x])[:,None]; P=free*(1-w)+inn*w; P[:,1]-=.45*np.sin(np.pi*w[:,0])
    rf=.105*np.sqrt(np.clip(1-(2*x-1)**8,.02,1))*(.62+.38*sm(x/.25)); setv(FM_,tubev(P,rf))
    def cupat(o,p,d,sc): Z=-A_(d)/np.linalg.norm(d); X=np.cross(Z,[0,1.,.1]); X/=np.linalg.norm(X); basis(o,X,np.cross(Z,X),Z,p,sc)
    d=Q[0]-Q[5]; pu=1+.10*math.sin(f*.55); cupat(MO,Q[0]+d/np.linalg.norm(d)*.03,d,pu); k=int(.115*n); vb=Q[k]+A_([0,-.02,-.13]); g=ss(f,100,126); vp=vb+A_([.02,-.04,-.26-.10*g]); cupat(MV,vp,(0,-.1,-1),1+.06*g*math.sin(f*.5)); 
    if STK[0]: STR.remove(STK[0])
    STK[0]=inst(tubedr([vb+A_([0,0,.10]),(vb+vp)/2,vp+A_([0,0,.15])],A_([.13,.115,.13]),suk,14)); d=P[0]-P[4]; cupat(FO_,P[0]+d/np.linalg.norm(d)*.015,d,1.)
    tip=P[int(.10*n)]+A_([.05,-.12,-.05])
    for o,k in EGS:
        t0=122+10.2*k; b=ss(f,t0,t0+8); w=ss(f,t0+5,t0+30); e=EP[k]; p=tip*(1-w)+e*w+A_([0,-.10*math.sin(math.pi*w),.10*math.sin(math.pi*w)]); put(o,p,(.3+k,.4*(1-w)+.15*math.sin(k*3.),.5*math.sin(k*1.7)),max(b,1e-3),hide=b<=0)
    T_B.set(lambda q:VR_+0*q,-f*.8+400,v=1.); view()
