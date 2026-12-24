# the ulnar nerve dies: small muscles waste, ring and little finger claw (0-90); then the median nerve: the whole hand claws and the thumb falls flat (110-200); hold to 220
exec(open(HERE+'/lib.py').read()); H=[None]
world(col=(.28,.16,.14),k=.8,bg=(.030,.014,.016)); cyc.area('k',(-7,-9,8),(0,0,1),4,1500,(1,.95,.88)); cyc.area('r',(8,6,7),(0,0,1),4,1500,(1,.70,.55)); cyc.area('f',(6,-11,-2),(0,0,1),8,330,(.85,.90,1)); c_=kit.camera(44); c_.data.dof.use_dof=False
NM=[(.08,.12,.08),(.06,.12,.08),(.08,.14,.10),(.10,.16,.10)]; UL=[(.02,.16,.10),(.0,.20,.14),(-.46,1.30,.62),(-.58,1.42,.70)]; AL=[(-.50,1.36,.66),(-.52,1.40,.66),(-.54,1.40,.68),(-.60,1.46,.72)]
def nerves(V,N,c,J,f,u,m):   # the nerves shine through the skin; bright signals run down them until each nerve dies
    Q=[q for q,_ in J[0]]; T=J[1]; W=lambda *p:A_(p,float); un=[[W(-.42,-.3,-4.2),W(-.42,-.3,-1.5),W(-.36,-.3,0),W(-.42,-.34,.75),W(-.44,-.3,1.5)]]; U=[un[0]+[Q[3][0],Q[3][1],Q[3][2],Q[3][3]],un[0]+[Q[2][0]+A_([-.12,0,0]),Q[2][1],Q[2][2],Q[2][3]]]; md=[W(.05,-.35,-4.2),W(.04,-.35,-1.5),W(.05,-.35,0),W(.16,-.36,.7)]; M=[md+[W(.5,-.4,.8),T[1],T[2],T[3]],md+[W(.5,-.3,1.5),Q[0][0],Q[0][1],Q[0][3]],md+[W(.2,-.3,1.5),Q[1][0],Q[1][1],Q[1][3]]]
    for G,dead,col in ((U,u,(.95,.74,.30)),(M,m,(.95,.74,.30))):
        for P in G:
            P=A_(P); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; best=np.full(len(V),9.); at=np.zeros(len(V))
            for a,b,l0 in zip(P[:-1],P[1:],L[:-1]): d=b-a; n=np.linalg.norm(d)+1e-9; t=((V-a)@d/n/n).clip(0,1); q=V-a-t[:,None]*d; e=np.sqrt(q[:,0]**2+q[:,2]**2+(.35*q[:,1])**2); k=e<best; best[k]=e[k]; at[k]=(l0+t*n)[k]
            face=np.clip(-N[:,1]*2.4+.5,0,1); w=np.exp(-(best/.055)**2)*face; pul=np.exp(-((((at-f*.11)%1.9)-.95)/.16)**2)*(1-dead); c=paint(c,w*(.50*(1-dead)+.16),(.80,.55,.24)); c=paint(c,np.exp(-(best/.085)**2)*face*pul,(1.,.90,.50))
    return c
def frame(f):
    u,m=ss(f,14,92),ss(f,112,196); fl=[tuple(a+(b-a)*u+(c-b)*m for a,b,c in zip(*q)) for q in zip(NM,UL,AL)]
    V,F,J=hand(fl,thumb=.30*(1-m)-.10*m,waste=.72*u+.25*m,arm=4.,h=.038); C,_=handcol(V,F,J,lambda V,N,c:nerves(V,N,c,J,f,u,m)); H[0]=handobj(H[0],V,F,C); a=.06*math.sin(2*np.pi*f/220.); kit.look(c_,(-9.0*math.cos(.50+a),-9.0*math.sin(.50+a)-1.5,2.3),(-.05,-.1,1.05))
