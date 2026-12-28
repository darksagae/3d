# an air sac with its small airway. 0..119 loop-like drift of air and droplets; 40..110 one droplet with rods floats in and lands; 100..200 the macrophage crawls to it and swallows the rods
exec(open(HERE+'/lib.py').read()); r=R3(5); C=A_([0,0,.1]); R=2.35; wm=F_('wal',(.90,.56,.50),bump=.35,nscale=4,coat=.5)
bk=obj(A_([[-12,6,-14],[12,6,-14],[12,6,14],[-12,6,14]],float),A_([[0,1,2,3]]),F_('bk',(.42,.16,.15),bump=.6,nscale=1.2,mottled=.4,coat=0,rough=.9))
v,f_=ico(6); k=(v[:,1]>-.01)&~((v[:,2]>.93)&(v[:,1]<.5)); w=1+.035*nz(v,2.4,3); obj(v*(R*w)[:,None]*A_([1,.8,1])+C,f_[k[f_].all(1)][:,::-1],wm); th=np.linspace(np.radians(111),np.radians(429),240); a_=np.column_stack([np.cos(th),0*th,np.sin(th)]); rP=a_*(R*(1+.035*nz(a_,2.4,3)))[:,None]+C
# the thin wall in section: flat lining cells, then a capillary with red cells
tube(rP,.055,F_('rim',(.96,.70,.62),coat=.4),10); nu=F_('nu',(.34,.12,.30),bump=.3); [inst(ball(nu,3,(.20,.09,.07)),rP[i]+A_([0,-.05,0]),(0,-th[i]+np.pi/2,0)) for i in (18,60,105,150,196,226)]
CP=curve([[-7,0,-2.2],[-4.4,0,-1.6]]+[[C[0]+(R+.62)*math.cos(math.radians(a)),0,C[2]+(R+.62)*math.sin(math.radians(a))] for a in (205,225,248,270,292,315,335)]+[[4.4,0,-1.6],[7,0,-2.2]],500); CP=arcl(CP,500); tg=np.gradient(CP,axis=0); tg/=np.linalg.norm(tg,axis=1)[:,None]; nn=np.column_stack([-tg[:,2],0*tg[:,0],tg[:,0]]); A2=np.linspace(0,np.pi,24); RC=.44
obj((CP[:,None]+RC*(np.cos(A2)[None,:,None]*nn[:,None]+np.sin(A2)[None,:,None]*A_([0,1,0]))).reshape(-1,3),grid(500,24),F_('vwl',(.80,.26,.22),bump=.3,nscale=5)); [tube(CP+s*nn*(RC+.045),.05,F_('vrim',(.92,.50,.42)),8) for s in (-1,1)]
me=rbcd(.36); NC=17; RB=[(inst(me),i) for i in range(NC)]
zS=np.linspace(C[2]+R*.93,8.5,60); aa=np.linspace(0,np.pi,30); rr=.62+.05*np.sin(zS*2)+.35*np.clip(1-(zS-zS[0])/.4,0,1)**2; obj(np.stack([rr[:,None]*np.cos(aa)[None],rr[:,None]*np.sin(aa)[None],np.repeat(zS[:,None],30,1)],-1).reshape(-1,3),grid(60,30),wm); [tube(np.column_stack([s*(rr+.05),0*zS,zS]),.06,F_('rim',(.96,.70,.62)),8) for s in (1,-1)]
for x,z,s in ((-4.1,3.4,1.5),(4.2,3.5,1.5),(-1.9,-4.9,1.35),(2.0,-5.0,1.35)): kk=v[:,1]>-.01; obj(v*A_([s,s*.8,s])*(1+.05*nz(v,2,int(s*9)))[:,None]+A_([x,2.6,z]),f_[kk[f_].all(1)][:,::-1],wm); q=np.linspace(0,2*np.pi,80); tube(np.column_stack([x+np.cos(q)*s,0*q+2.6,z+np.sin(q)*s]),.05,F_('rim',(.96,.70,.62)),8)
o2=O2(.055); AIR=[(inst(o2),r.uniform(0,6.28),r.uniform(0,1)**.5,r.uniform(0,1),r.uniform(0,6,3)) for _ in range(46)]
dr=see('drop',(.70,.86,.96),.30,rough=.05,coat=1.); D=inst(ball(dr,4,b=.03),s=.34); TB=[inst(tbrod()) for _ in range(3)]; OFF=[A_([0,-.05,.09]),A_([.03,-.02,-.02]),A_([-.03,-.06,-.12])]; RO=[(.2,.35,0),(0,-.25,.2),(.1,.15,-.3)]; LAND=C+A_([.62,-.35,-R+.36])
big=[(inst(ball(dr,3,b=.05)),x,y,z,s) for x,y,z,s in ((-.38,-.15,5.3,.21),(.40,-.1,4.6,.18),(-.42,-.1,4.0,.13))]   # larger drops stay on the airway wall
MC=macrophage(.84,3,l=5); PS=C+A_([-1.25,-.25,-1.22]); view=std((.4,-12.8,1.6),(0,0,.45),fs=30.)
def frame(f):
    cy=2*np.pi*f/120.; br=math.sin(cy)
    for o,i in RB: s=(i/NC+f/120.*3/NC)%1; p=on(CP,s); put(o,p,(0,s*12,.4),hide=s<.004 or s>.996)
    for o,a,q,u,rt in AIR:
        if u<.35: z=4.+u*9+1.1*br; p=A_([.48*q*math.cos(a),-.15,z])
        else: b=a+.25*math.sin(cy+rt[0]); p=C+A_([1.75*q*math.cos(b),-.35+.2*math.sin(rt[1]),1.75*q*math.sin(b)+.12*br])
        put(o,p,rt+.6*np.sin(cy+rt))
    for o,x,y,z,s in big: put(o,(x,y,z),s=s)
    t=ss(f,4,66)*.62+ss(f,50,104)*.38; P=[A_([.05,-.35,7.4]),A_([-.12,-.35,4.6]),A_([.10,-.4,2.4]),A_([-.45,-.4,.4]),LAND]; x=t*3.999; i=int(x); g=x-i; p=P[i]*(1-g)+P[i+1]*g+A_([.10*math.sin(f*.13),0,0])*(1-ss(f,90,104)); melt=ss(f,104,124); put(D,p-A_([0,0,.12*melt]),s=(.34*(1+.5*melt),.34*(1+.3*melt),.34*(1-.75*melt)),hide=melt>.98)
    u=ss(f,112,160); en=ss(f,158,186); mp=PS*(1-u)+(LAND+A_([-.42,.10,.38]))*u; sq=math.sin(np.pi*u); MC.at(mp+A_([0,0,.03*math.sin(cy*2)]),(0,.35*u+.05*math.sin(cy),0),(1+.14*sq+.05*en,1,1-.10*sq))
    def reach(V): d=V-A_([.95,-.2,-.35]); return V+np.exp(-(d**2).sum(1)/.16)[:,None]*A_([.42,-.05,-.06])*(ss(f,128,160)*(1-en))
    MC.deform(reach)
    for o,of,ro in zip(TB,OFF,RO):
        a=p+of*(1+.5*melt)+A_([0,0,-.06*melt]); a[2]=max(a[2],LAND[2]-.10); q=mp+A_([.10,-.52,-.12])+of*1.1; e=ss(f,158,190); put(o,a*(1-e)+q*e,(ro[0],ro[1]+.0+e*.5,ro[2]),s=1.)
