# a dying cell is not cleared away; its nucleus opens and DNA lies free. A plasma cell pours out antibodies against it, and antibody and DNA join into clumps. 0..220
exec(open(HERE+'/lib.py').read()); r=R3(7); C0=A_([-1.0,0,2.35]); R=1.42; tm=F_('kcm',(.86,.58,.46),bump=.3); tc=F_('kcy',(.96,.78,.68),rough=.6,bump=.25,coat=.05)
D=Cell(R,12,mem=tm,cyt=tc,nuc=((.05,0,.50,.48,.2),),gran=((F_('mit',(.60,.22,.18)),14,.04,.055),),rough=.05); NB,NV=D.nuc[0]; NC=NV.mean(0)
BL=[(inst(ball(tc if k%2 else tm,3,b=.05,seed=k)),k*2*np.pi/15+.2*(k%3),.12+.13*r.uniform()) for k in range(15)]; NF=[(inst(ball(F_('nu'),3,b=.10,seed=k)),A_(p)) for k,p in enumerate(((-.26,.24),(.30,.20),(.02,-.30),(-.34,-.16),(.34,-.20)))]
# short pieces of double helix, bent a little
DN=[]; HP=[(-2.55,1.1),(-.95,.35),(.75,1.15),(2.35,2.2),(1.15,3.45),(-2.6,3.9),(-.2,4.55),(2.45,.15),(-1.9,-.75),(.35,-.95)]
for i,(x,z) in enumerate(HP): e=empty(); bend=r.uniform(-.25,.25); dna(1.75,.17,2.4,par=e,fn=lambda P,b=bend:P+np.column_stack([0*P[:,0],0*P[:,0],b*(P[:,0]**2-.3)])); DN.append((e,A_([x,-.55,z]),r.uniform(-1.3,1.3),58+5.5*i,bend))
PC=plasma(1.15,4); PC.at((1.35,.1,-2.95)); er=F_('er',(.30,.36,.66),bump=.25,coat=.3)
for k in range(6):
    R_=.50+.085*k; an=np.linspace(-1.9+.06*k,1.9-.06*k,60); P=np.column_stack([-.30+R_*1.45*np.cos(an),0*an-.41,R_*1.12*np.sin(an)]); P=P[np.hypot(P[:,0]/1.25,P[:,2])<.99]; 
    if len(P)>8: j=np.split(np.arange(len(P)),np.where(np.linalg.norm(np.diff(P,axis=0),axis=1)>.2)[0]+1); [tube(P[q],.024,er,7,par=PC.e) for q in j if len(q)>5]
Y=beads(A_([[0,0,.42],[0,0,.32],[0,0,.22],[.09,0,.14],[.15,0,.03],[-.09,0,.14],[-.15,0,.03]])*.95,A_([.062,.055,.062,.055,.064,.055,.064])*.95,F_('igg',(.92,.74,.20),coat=.3),l=2); AB=[]
for i in range(84): k=i%len(DN); u=-.8+1.6*((i//len(DN)+.5)/9); an=[np.pi/2,-np.pi/2,.4,np.pi-.4][(i*3+i//10)%4]; AB.append((inst(Y),k,u,an,92+84*r.uniform(),r.normal(0,1,3),r.uniform(0,2*np.pi)))
MC=macrophage(1.0,3); LY=[(lymphocyte(.62,40+i,col=(.62,.48,.74),l=4),A_(p)) for i,p in enumerate(((-3.0,1.6,-3.4),(3.3,2.0,4.6),(-3.4,2.2,.6)))]; collagen(44,(-8,8),(2.2,5),(-6.6,6.6),4); view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120; d=ss(f,8,70); w=A_([.04*math.sin(a),0,.04*math.cos(a)]); D.at(C0+w,(0,.05*math.sin(a),0)); fade=ss(f,120,190); sh=(1-.34*d)*(1-.35*fade)
    def fn(V): n=V/np.linalg.norm(V,axis=1)[:,None]; return V*sh*(1+.15*d*np.sin(n[:,0]*9+2)*np.sin(n[:,2]*8+1))[:,None]
    D.deform(fn); co=ss(f,30,64); setv(NB,(NV-NC)*max(1-co,.01)*sh+NC*sh); NB.hide_render=co>.96
    for o,s2 in NF: e_=ss(f,60,130); put(o,C0+w+A_([s2[0]*(.8+1.3*e_),-.44*R*sh-.05,s2[1]*(.8+1.3*e_)]),s=.21*co*(1-.75*ss(f,70,150))+1e-4,hide=co<.02)
    for i,(o,an,s2) in enumerate(BL): k=ss(f,16+1.6*i,46+1.6*i); go=ss(f,60+i,200); dd=R*sh*1.0+s2*.4+.55*go; put(o,C0+A_([dd*math.cos(an),-.3-.1*(i%3),dd*math.sin(an)]),s=s2*R*k*(1-.5*go)+1e-4,hide=k<=.02)
    gather=ss(f,170,220); M=[]
    for i,(e,p,th,t0,b) in enumerate(DN):
        k=ss(f,t0,t0+62); s0=C0+A_([.12*math.cos(i*2.4),-.75,.12*math.sin(i*2.4)]); q=s0*(1-k)+p*k+A_([.05*math.sin(a+i),0,.06*math.cos(a+i*1.3)]); tw=th*k+.10*math.sin(a+i); put(e,q,(0,tw,0),s=(.25+.75*k)*min(1,max(.001,(f-t0)/8))); hide(e,f<=t0); M.append((q,tw,b))
    PC.at(A_([1.35,.1,-2.95])+.04*A_([math.sin(a+1),0,math.cos(a+1)]),(0,.06*math.sin(a),0))
    for o,k,u,an,t0,v,ph in AB:
        g=ss(f,t0,t0+48); q,tw,b=M[k]; c_,s_=math.cos(tw),math.sin(tw); lx=u; lz=b*(u*u-.3); off=.20 if abs(math.sin(an))>.7 else .16; loc=A_([lx,-.12 if abs(math.sin(an))<.7 else 0,lz+off*np.sign(math.sin(an))]); t=q+A_([loc[0]*c_+loc[2]*s_,loc[1],-loc[0]*s_+loc[2]*c_]); st=A_([1.35+1.35*math.cos(ph),-.5,-2.95+1.1*math.sin(ph)]); m=A_([.6*v[0],-.5,.5*v[2]])
        ro=(0,(tw if math.sin(an)>0 else tw+np.pi)+.35*math.sin(an*3+u)+(1-g)*3*v[1],0); put(o,st*(1-g)+t*g+m*math.sin(np.pi*g),ro,s=min(1,8*g)+1e-4,hide=g<=0)
    for c,p in LY: c.at(p+.05*A_([math.sin(a+p[0]),0,math.cos(a+p[2])]))
    MC.at(A_([-3.05,.6,-1.95])+.05*A_([math.sin(a),0,math.cos(a)]),(0,.06*math.sin(a),0))
