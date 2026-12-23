# pneumonia in one sac. 0-50 bacteria multiply; 50-100 congestion (fluid); 100-160 red hepatisation; 160-210 grey; 210-270 resolution
exec(open(HERE+'/lib.py').read()); view=std((.3,-11.6,.7),(0,0,0)); a=np.linspace(0,2*np.pi,200); rr=np.linspace(0,1,50); w0=np.interp(a,RIN[0][0],RIN[0][1])*.985; CX=np.outer(rr,np.cos(a)*w0).ravel(); CZ=np.outer(rr,np.sin(a)*w0).ravel()
ex=F_('exu2',(.80,.56,.36),rough=.28,bump=.25,nscale=2.5,mottled=.3,coat=.6); EXP=ex.node_tree; FL=cmesh('fl',np.zeros((10000,3)),grid(50,200),np.ones((10000,3)),vmat('flv',rough=.28,bump=.25,ns=2.5,coat=.6,mott=.3))
def disk(n,q0,s): i=np.arange(n)+.6; q=q0*(i/n)**.5; b=i*2.39996+s; return np.column_stack([q*np.cos(b),0*q,q*np.sin(b)])
q_=R3(7); B=[(cocci(R=.055,cap=1),p+q_.normal(0,.12,3)*A_([1,.3,1]),q_.uniform(0,6,3),i) for i,p in enumerate(disk(46,1.9,1.))]; N=[neutrophil(.27,i+3,l=3) for i in range(20)]; NP=disk(20,1.98,0.); rm=rbcd(.27); K=[(inst(rm),p+q_.normal(0,.08,3),q_.uniform(0,6,3),i) for i,p in enumerate(disk(74,2.05,2.))]; M=[macrophage(.42,i+2,l=3) for i in range(5)]; MP=[(1.2,0,.9),(-1.2,0,.7),(.1,0,-1.2),(-.9,0,-1.3),(1.3,0,-.8)]
fb=F_('fibn',(.90,.80,.62),rough=.5,coat=.1); FB=[]
for i in range(46): c1,c2=q_.uniform(0,6.28,2); u=np.linspace(0,1,24)[:,None]; P=A_([math.cos(c1),-.05,math.sin(c1)])*2.2*(1-u)+A_([math.cos(c2),-.05,math.sin(c2)])*2.2*u+np.sin(np.pi*u)*q_.normal(0,.35,3)*A_([1,.3,1]); FB.append((tube(P,q_.uniform(.010,.022),fb,6),q_.uniform()))
def frame(f):
    con,red,gry,res=ss(f,50,95),ss(f,100,150),ss(f,160,205),ss(f,212,268); caps(f,1. if con<.5 or res>.8 else 0.); air(f,max(0,1-1.15*con)+max(0,res*1.2-.2))
    lv=con*(1-res); H=-R0*1.02+2*R0*1.04*lv; z_=np.minimum(CZ,H); k=CZ<=H; X_=CX; Y=np.full(len(CX),.12)+.05*nz(np.column_stack([CX,CZ]),2.5,3); lim=np.sqrt(np.maximum(0,(R0*.99)**2-z_**2)); X2=np.clip(CX,-lim,lim); setv(FL,np.column_stack([X2,Y+(0 if lv>.02 else 9),z_+.03*np.sin(X2*3+f*.1)*(lv<.97)]))
    c=mix((.86,.66,.46),(.60,.16,.11),np.full(len(CX),red)); c=c*(1-gry)+A_([.62,.56,.48])*gry; setc(FL,c*(1+.05*nz(np.column_stack([CX,CZ]),3,5))[:,None])
    for e,p,rt,i in B: u=ss(f,i*1.0,i*1.0+8)*(1-ss(f,195+i%20,212+i%20)); put(e,p+A_([0,-.28,0])+.04*np.sin(f*.1+rt),rt+f*.01,s=u+1e-3); hide(e,u<=.01)
    for i,(c_,p) in enumerate(zip(N,NP)): t0=62+i*4.2; u=ss(f,t0,t0+30); e1=1-ss(f,214+i*1.2,232+i*1.2); d=p/(np.linalg.norm(p)+1e-6); c_.at(p*u+d*2.7*(1-u)+A_([0,-.16,0]),(0,i+u,0),sc=max(e1*(1-.2*gry),1e-3)); hide(c_.e,u<=0 or e1<=.01)
    for o,p,rt,i in K: t0=100+(i%25)*1.8; u=ss(f,t0,t0+18); e1=1-ss(f,162+i%20,182+i%20); put(o,p*A_([1,1,1])+A_([0,-.05,0]),rt,s=max(u*e1,1e-3),hide=u*e1<=.01)
    for o,g in FB: put(o,hide=not(108+g*40<f<218+g*30))
    for i,(c_,p) in enumerate(zip(M,MP)): u=ss(f,176+i*9,200+i*9); c_.at(A_(p)*1.0+A_([.12*math.sin(f*.06+i),-.42,.12*math.cos(f*.05+i)]),(0,.3*math.sin(f*.04+i),0),sc=max(u,1e-3)); hide(c_.e,u<=.01)
