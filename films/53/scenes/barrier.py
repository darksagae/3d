# a brain capillary: cells sealed by tight junctions, wrapped by astrocyte feet, a pump throws strangers back. Diazepam slips through. 0-200
exec(open(HERE+'/lib.py').read()); ZC=1.15; RR=1.75; T=Tube(x=(-7,7),z=ZC,wall=.24,n=1,Rc=.95,sp=3.0,q=.42,m=F_('ti',(.80,.34,.28),bump=.3,nscale=4),m2=F_('to',(.74,.42,.36),bump=.3,nscale=4)); q=R3(4)
tj=F_('tj',(.30,.62,.72),coat=.45); nu=ball(F_('nu'),3,(.62,.26,.13)); 
JX=(-2.15,.75,3.6)
for x in JX:   # tight junction: double row of beads along each cell border, through the wall and round the inside
    for a in np.linspace(.0,np.pi,30):
        for d in (-.045,.045): inst(ball(tj,2),(x+d+.10*math.sin(5*a),(RR-.02)*math.sin(a)-.02,ZC+(RR-.02)*math.cos(a)),s=.055)
    for sg in (1,-1):
        for r_ in (.04,.13,.22): [inst(ball(tj,2),(x+d,-.05,ZC+sg*(RR+r_)),s=.062) for d in (-.055,.055)]
[inst(nu,(x,.05,ZC+sg*(RR+.10))) for x,sg in ((-.75,-1),(2.2,1),(-3.4,1),(-.5,1))]
am=F_('ast',(.38,.60,.44),bump=.3,nscale=4,coat=.25); y0=-.02
def foot(xc,w,body,seed):
    r=R3(seed); t=np.linspace(-1,1,40); z=ZC-RR-.24-.17; a=np.linspace(0,np.pi*.80,26); X,A=np.meshgrid(xc+t*w,a,indexing='ij'); th=.17*np.sqrt(np.clip(1-np.abs(np.repeat(t[:,None],26,1))**6,.02,1)); R_=RR+.27
    for k,rr in enumerate((R_,R_+2*th)): V=np.stack([X+.10*np.sin(A*3+seed)*(1-0*X),rr*np.sin(A)+y0,ZC-rr*np.cos(A)],-1).reshape(-1,3); obj(V,grid(40,26) if k else grid(40,26)[:,::-1],am)
    V=np.stack([np.column_stack([xc+t*w,0*t+y0,ZC-R_+0*t]),np.column_stack([xc+t*w,0*t+y0,ZC-R_-2*th[:,0]])],1).reshape(-1,3); obj(V,grid(40,2),am)
    P=_PI([0,.35,1],A_([[xc,.25,ZC-R_-.22],[(xc+body[0])/2+.2,.3,(ZC-R_+body[2])/2],body]))(np.linspace(0,1,40)); inst(tubedr(P,np.linspace(.36,.30,40)+.12*np.exp(-(np.linspace(0,1,40)/.12)**2),am,16))
AB=A_([-1.0,.9,-4.6]); foot(-2.35,1.12,AB,1); foot(.1,1.18,AB,2); foot(2.55,1.12,A_([4.4,1.,-4.4]),3); inst(ball(am,4,(.75,.6,.62),b=.10,fr=3),AB); r=R3(6)
for a in (3.6,4.4,5.2,.1): d=A_([math.cos(a),.3,math.sin(a)]); P=[AB+d*t+.16*t*r.normal(0,1,3) for t in np.linspace(.3,2.6,6)]; P=_PI(np.linspace(0,1,6),A_(P))(np.linspace(0,1,50)); inst(tubedr(P,np.linspace(.26,.05,50),am,10))
nm=F_('neu',(.56,.60,.78),bump=.25,nscale=5,coat=.3); NB=A_([2.25,1.0,-3.6]); inst(ball(nm,4,(.62,.5,.62),b=.05),NB); [inst(tubedr(_PI(np.linspace(0,1,6),A_([NB+A_([math.cos(a),.1,math.sin(a)])*t+.12*t*r.normal(0,1,3) for t in np.linspace(.4,2.8,6)]))(np.linspace(0,1,50)),np.linspace(.22,.06,50),nm,10)) for a in (.5,2.6,3.6,4.9,5.7)]
pg=Gate((1.75,-.30,ZC-RR-.10),F_('pg1',(.60,.32,.62),coat=.4),F_('pg2',(.70,.42,.70),coat=.4),h=.36,w=.14,top=.34)
dz=molecule('diazepam',(.95,.82,.36),.072,r=.7,b=.28); pn=molecule('penicillin',(.70,.74,.80),.082,r=.7,b=.28); lo=molecule('loperamide',(.86,.36,.62),.070,r=.7,b=.28)
DZ=[(inst(dz),x0,xe,z1,14*i,q.uniform(0,6,3)) for i,(x0,xe,z1) in enumerate(((-3.6,-1.55,-1.9),(-3.9,-.15,-2.2),(-3.5,.32,-3.1),(-4.2,-1.2,-3.3),(-3.8,1.15,-2.5),(-4.4,.05,-1.75),(-3.7,-.62,-2.8),(-4.0,1.35,-3.3)))]
PN=[(inst(pn),-3.6-.3*i,(-1.7,-.6,.4)[i],20+22*i,q.uniform(0,6,3)) for i in range(3)]; LP=[(inst(lo),-3.4-.4*i,46+52*i,q.uniform(0,6,3)) for i in range(2)]; view=std((.4,-13.2,1.0),(0,.1,-.45),fs=2.4); ZW=ZC-RR
def seg(f,K):   # smooth path through (frame, x, y, z)
    K=A_(K,float); return A_([np.interp(f,K[:,0],K[:,j]) for j in (1,2,3)]) if len(K)<3 else _PI(K[:,0],K[:,1:])(np.clip(f,K[0,0],K[-1,0]))
def frame(f):
    T.set(lambda x:RR+0*x,f,v=1.0,T=44)
    for o,x0,xe,z1,t,h in DZ: p=seg(f,[(t,x0,-.55,ZC+.5*math.sin(h[0])),(t+30,xe-.5,-.55,ZW+.62),(t+44,xe,-.42,ZW+.22),(t+60,xe+.05,-.42,ZW-.12),(t+76,xe+.05,-.45,ZW-.60),(t+110,xe+.35*math.cos(h[1]),-.55,z1)]); put(o,p+A_([.05*math.sin(f*.07+h[0]),0,.05*math.cos(f*.06+h[1])]),h+A_([.02,.025,.01])*f)
    for o,x0,xb,t,h in PN: p=seg(f,[(t,x0,-.6,ZC+.3),(t+34,xb,-.6,ZW+.34),(t+46,xb+.4,-.6,ZW+.62),(t+62,xb+.95,-.6,ZW+.32),(t+80,xb+1.6,-.6,ZC-.4),(t+124,4.6,-.6,ZC+.2)]); put(o,p,h+A_([.02,.02,.012])*f)
    k=0
    for o,x0,t,h in LP: p=seg(f,[(t,x0,-.65,ZC-.3),(t+34,.9,-.62,ZW+.45),(t+48,1.62,-.52,ZW+.12),(t+58,1.75,-.50,ZW-.10),(t+68,1.75,-.52,ZW+.42),(t+80,2.3,-.62,ZC-.5),(t+110,4.6,-.62,ZC)]); put(o,p,h+A_([.02,.02,.012])*f); k=max(k,ss(f,t+50,t+58)*(1-ss(f,t+66,t+74)))
    pg.open(k*1.2)
