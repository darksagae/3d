# a neuron without oxygen: pumps stop, it swells, spills glutamate on its neighbour, calcium floods in. 0..160
r=R3(8); nm=F_('neu',(.56,.60,.78),bump=.25,nscale=5,coat=.3)
def neuron(p,s,seed,az):
    q=R3(seed); e=empty(p); c=Cell(1.0,seed,mem=nm,cyt=F_('ncy',(.74,.76,.90),rough=.5),nuc=((0,.05,.36,.36,0),),nucm=F_('nnu',(.40,.44,.70)),gran=((F_('nis',(.42,.44,.72)),30,.04,.07),(F_('mit',(.60,.22,.18)),10,.05,.07)),feet=[((math.cos(a),0,math.sin(a)),.45,.05) for a in az],rough=.04,par=e,l=5); inst(ball(F_('ncl',(.20,.14,.40)),3),(0,-.62,.05),s=.13,par=c.e)
    for a in az:
        P=[A_([math.cos(a),0,math.sin(a)])*1.2]; d=P[0]/1.2
        def br(P0,d,L,R,dep):
            pts=[P0]; 
            for _ in range(12): d=d+q.normal(0,.13,3)*A_([1,.5,1]); d/=np.linalg.norm(d); pts.append(pts[-1]+d*L/12)
            inst(tubedr(A_(pts),np.linspace(R,R*.55,13),nm,9),par=e)
            if dep: [br(pts[-1],d+q.normal(0,.5,3)*A_([1,.5,1]),L*.75,R*.55,dep-1) for _ in range(2)]
        br(P[0],d,2.2,.24,2)
    e.scale=(s,)*3; return e,c
A_z=[(.9,2.2,3.6,5.6),(.6,2.0,2.9,4.4)]; E1,N1=neuron((-1.0,0,1.9),1.,3,A_z[0]); E2,N2=neuron((1.3,.3,-3.2),.85,5,A_z[1]); u_=np.linspace(0,1,60); AX=np.column_stack([-1.0+2.0*u_+.4*np.sin(u_*5),-.4+0*u_,.85-2.9*u_]); axo=inst(tubedr(AX,.15*(1-.3*u_),nm,10)); bo=inst(ball(nm,4,(.42,.30,.26)),AX[-1]); gl=ball(glow('glu',(1.,.62,.15),1.2),2,(.055,)*3); ca=ball(glow('cai',(.30,.80,1.),1.0),2,(.05,)*3); na=ball(F_('nai',(.94,.90,.30),coat=.4),2,(.05,)*3)
GL=[(inst(gl),r.normal(0,1,3),r.uniform()) for _ in range(90)]; CA=[(inst(ca),r.uniform(0,6.28),r.uniform(),r.normal(0,1)) for _ in range(80)]; NA=[(inst(na),r.uniform(0,6.28),r.uniform(),r.normal(0,1)) for _ in range(90)]; sg=ball(glow('spk',(1.,.92,.62),3.),2,(.09,)*3); SP=[inst(sg) for _ in range(5)]; view=std((.5,-14.5,.6),(0,0,-.5))
def frame(f):
    s1,s2=ss(f,40,110),ss(f,100,158); E1.scale=(1,)*3; N1.e.scale=(1+.34*s1,)*3; N2.e.scale=(1+.30*s2,)*3
    for i,o in enumerate(SP): k=((f/26.+i*.2)%1); put(o,AX[min(int(k*59),59)]+A_([0,-.17,0]),hide=f>40)
    for o,v,u in GL: k=(f-46-u*60)/26.; q=min(max(k,0),1); put(o,AX[-1]+v*A_([.16,.1,.08])+(A_([.35,-.1,-.85])+v*A_([.55,.2,.35]))*q,hide=k<0)
    for o,a,u,j in NA: k=(f-38-u*60)/24.; q=min(max(k,0),1); R=2.7-1.95*q; put(o,A_([-1.0+math.cos(a)*R,-.62+.1*j,1.9+math.sin(a)*R]),hide=k<0)
    for o,a,u,j in CA: k=(f-88-u*50)/24.; q=min(max(k,0),1); R=2.4-1.75*q; put(o,A_([1.3+math.cos(a)*R,-.40+.1*j,-3.2+math.sin(a)*R]),hide=k<0)
