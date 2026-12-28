# belly fat: cells fill and swell (0-80), one outgrows its blood and dies (70-110), macrophages ring it (100-170), fatty acids leak into the vessel (110-200)
exec(open(HERE+'/lib.py').read()); r=R3(12)
from scipy.interpolate import CubicSpline as CS
P=A_([[-2.35,3.75],[.15,4.15],[2.5,3.6],[-3.1,1.35],[-.45,1.55],[2.05,1.15],[-2.0,-.85],[.75,-.95],[3.3,-1.15],[-3.9,3.6],[4.6,1.6],[-4.4,-.9]]); S=A_([1.16,1.2,1.12,1.2,1.24,1.2,1.12,1.18,1.12,1.,1.1,1.])
mem=see('fam',(.99,.80,.46),.38,rough=.18,coat=.6); oil=F_('oil',(.99,.80,.30),rough=.22,bump=.05,mottled=.06,coat=.5); dead=vmat('ded',rough=.55,bump=.3,ns=4); nu=F_('nu',(.34,.12,.30)); C=[]
def lob(seed): v,f=ico(5); return v*(1+.022*nz(v,2.2,seed))[:,None],f
for i,(x,z) in enumerate(P):
    e=empty((x,.3,z)); V,f=lob(i); o1=inst(data(V,f,mem),s=1.03,par=e); 
    if i==4: o2=cmesh('dd',V*.965,f,np.tile(A_([.99,.80,.30]),(len(V),1)),dead); o2.parent=e; DV=V*.965; DO=o2
    else: o2=inst(data(V*.965,f,oil),par=e)
    a=r.uniform(3.6,5.6); n=inst(ball(nu,3,(.20,.12,.075)),(1.02*math.cos(a),-.25,1.02*math.sin(a)),(0,-a+np.pi/2,0),par=e); C.append(e)
T=Tube(x=(-6,6),z=-3.15,y=-.35,wall=.10,n=2,Rc=.36,seed=2,sp=3.1,q=.45)
def capil(pts): pts=A_(pts,float); t=np.linspace(0,1,60); return tube(CS(np.linspace(0,1,len(pts)),pts)(t),.075,F_('cap',(.72,.12,.10),coat=.4),10)
capil([[-1.2,-.2,-2.6],[-.95,-.35,-1.6],[-1.55,-.45,.35],[-1.75,-.45,1.5],[-1.35,-.35,2.7],[-1.1,-.2,4.0],[-1.0,.3,8.6]]); capil([[2.0,-.1,-2.6],[2.15,-.35,-1.5],[1.75,-.4,-.05],[.85,-.45,1.0],[1.0,-.45,2.4],[1.35,-.3,3.7],[1.4,.3,8.6]])
MC=[macrophage(.34,i+3,l=4,feet=(((.8,-.1,.6),.30,.06),((-.7,0,.7),.25,.05)),mem=F_('mm2',(.52,.40,.72),bump=.35),cyt=F_('mc2',(.70,.60,.88),rough=.55),nuc=((.1,.1,.40,.32,.3),)) for i in range(9)]
ck=ball(glow('cyk',(.95,.30,.55),.7),2,(.05,)*3); CK=[(inst(ck),i%9,r.uniform(),r.normal(0,1,3)) for i in range(54)]; fm=fattyd(.052); FA=[(inst(fm),r.uniform(),r.normal(0,1,3),int(r.choice([4,6,7,5,4]))) for _ in range(46)]
view=std((.5,-13.2,1.6),(.05,0,.45),fs=2.8)
def frame(f):
    T.set(lambda x:.62+.03*np.sin(x*1.1),f,T=46); g=ss(f,4,84); d=ss(f,72,112); sh=ss(f,90,190)
    for i,e in enumerate(C): 
        s=S[i]*(.80+.20*g)*(1+.012*math.sin(f*.09+i)); 
        if i==4: s*=1-.20*sh
        e.scale=(s,)*3
    setc(DO,np.tile(A_([.99,.80,.30])*(1-d)+A_([.62,.52,.42])*d,(len(DV),1))); setv(DO,DV*(1+.05*d*nz(DV,3,5))[:,None])
    for i,c in enumerate(MC):
        a=i/9*2*np.pi+.3; u=ss(f,92+i*4,140+i*4); R_=S[4]*(1-.20*sh)*1.12; h=A_([P[4][0]+R_*math.cos(a),-.98,P[4][1]+R_*math.sin(a)]); s_=A_([(-1.6 if math.cos(a)<0 else 1.9)+.2*(i%3),-1.0,-2.75]); m_=A_([(-1.62 if math.cos(a)<0 else .95),-1.05,.1+.7*math.sin(a)]); p=(s_*(1-u)**2+2*m_*u*(1-u)+h*u*u); z=ss(f,90+i*4,100+i*4); c.at(p+.03*np.sin(f*.12+i+A_([0,1,2])),(0,-a+.1*math.sin(f*.07+i),0),sc=max(.01,z)); hide(c.e,z<=.01)
    for o,i,u,v in CK: k=(f/50.+u)%1; b=f-50*k; on=b>146+i*4; p=A_(MC[i].e.location)+A_([.9*v[0]*k,-.35,.9*v[2]*k]); put(o,p,s=1-ss(k,.7,1)+1e-3,hide=not on)
    for i,(o,u,v,c) in enumerate(FA):
        k=(f/80.+u)%1; b=f-80*k; on=b>96+i*1.; a=A_([P[c][0]+.5*v[0]*.7,-1.05,P[c][1]-.5+.3*v[2]*.7]); m_=A_([-1.0 if a[0]<0 else 1.75,-1.25,-1.6]); e_=A_([m_[0]+.5*v[1],-1.0,-3.15+.22*np.clip(v[2],-1.4,1.4)]); q=ss(k,.05,.40); z=ss(k,.40,.70); p=(a*(1-q)+m_*q)*(1-z)+e_*z+A_([5.4*max(0,k-.6)**1.2*1.6,0,0]); put(o,p,(0,v[0]*2+f*.02,v[1]),s=ss(k,0,.08)*(1-ss(k,.96,1))+1e-3,hide=not on)
