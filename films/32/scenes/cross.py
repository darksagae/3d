# the crossmatch: two cells of the donor with their HLA flags. left: the serum has no fitting antibodies, they drift past. right: antibodies stick, complement follows, holes open and the cell dies. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(5); C=[A_([-1.72,0,.75]),A_([1.72,0,.75])]; R=1.28; cm=F_('dcl',(.46,.62,.78),bump=.3); cc=F_('dcy',(.70,.84,.96),rough=.55,bump=.25,coat=.1); cells=[]; NF=22
orient=lambda o,n:setattr(o,'rotation_euler',Vector(n).to_track_quat('Z','Y').to_euler())
for i in (0,1):
    c=Cell(R,14+i,mem=cm,cyt=cc,nuc=((.02,0,.58,.55,.4),),rough=.05,nucm=F_('ln',(.26,.12,.36),bump=.4,nscale=4,mottled=.35)); fl=[]
    for k in range(NF): a=2*np.pi*(k+.5)/NF; b=c.bd[int(a/2/np.pi*219)]; o=flag(1 if k%2 else 2,(.95,.30,.22) if k%2 else (.98,.80,.30),c.e); o.location=(b[0]*.99,-.33*R,b[2]*.99); o.rotation_euler=(0,np.pi/2-a,0); o.scale=(.92,)*3; fl.append((o,a,A_([b[0]*.99,-.33*R,b[2]*.99])))
    cells.append((c,fl))
Y=beads(A_([[0,0,.42],[0,0,.32],[0,0,.22],[.09,0,.14],[.15,0,.03],[-.09,0,.14],[-.15,0,.03]])*.95,A_([.062,.055,.062,.055,.064,.055,.064])*.95,F_('igg',(.92,.74,.20),coat=.3),l=2); Y2=beads(A_([[0,0,.42],[0,0,.32],[0,0,.22],[.09,0,.14],[.15,0,.03],[-.09,0,.14],[-.15,0,.03]])*.95,A_([.062,.055,.062,.055,.064,.055,.064])*.95,F_('ig2',(.66,.72,.70),coat=.3),l=2)
AB=[]; 
for k,(o,a,b) in enumerate(cells[1][1]): d=A_([math.cos(a),0,math.sin(a)]); q=inst(Y,par=cells[1][0].e); AB.append((q,b+d*.50+[0,-.02,0],d,14+58*r.uniform(),r.normal(0,1,3)))
FR=[]
for i in range(74): FR.append((inst(Y2 if i<44 else Y),i<44,r.uniform(0,1),A_([r.uniform(-1.9,1.75),r.uniform(-.9,.5),0]),r.uniform(0,6,3),r.uniform(.7,1.3)))
c3=beads([[0,0,.02],[.07,0,.11],[-.05,.04,.13],[.0,-.05,.20],[.06,.03,.24]],[.085,.08,.08,.08,.065],F_('c3b',(.30,.66,.92),bump=.2,coat=.4),l=2); C3=[]
for i in range(44): a=2*np.pi*(i+.3)/44+r.normal(0,.04); b=cells[1][0].bd[int((a%(2*np.pi))/2/np.pi*219)]; d=A_([math.cos(a),0,math.sin(a)]); C3.append((inst(c3,par=cells[1][0].e),A_([b[0],-.40*R-.06*(i%3),b[2]]),d,66+44*r.uniform(),r.normal(0,1,3)))
rg=tubed(np.column_stack([np.cos(np.linspace(0,2*np.pi,22)),np.sin(np.linspace(0,2*np.pi,22)),0*np.linspace(0,1,22)]),.30,F_('mac',(.86,.30,.46),bump=.2,coat=.4),7); hole=ball(F_('hole',(.05,.01,.015),rough=.9,coat=0,mottled=0),3,(1,1,.25)); HO=[]
for i,(x,z) in enumerate(((-.62,.62),(.70,.42),(.30,-.78),(-.72,-.38),(.02,.86))): HO.append((inst(rg,par=cells[1][0].e),inst(hole,par=cells[1][0].e),A_([x*R,-.36*R-.02,z*R]),104+7*i))
in_=ball(F_('dcy'),2,b=.06); IN=[(inst(in_),i%5,r.uniform(),r.normal(0,1,3)) for i in range(70)]; view=std((.4,-13.0,1.1),(0,0,.0))
def frame(f):
    a_=2*np.pi*f/120; sw=1+.10*ss(f,110,140); br=ss(f,138,176)
    for i,(c,fl) in enumerate(cells): c.at(C[i]+.045*A_([math.sin(a_+i*2),0,math.cos(a_+i*2)]),(0,.05*math.sin(a_+i),0))
    c=cells[1][0]; fn=lambda V:V*(sw*(1-.26*br)*(1+.20*br*np.sin(V[:,0]*4+1)*np.sin(V[:,2]*4)))[:,None]; c.deform(fn)
    for o,a,b in cells[1][1]: q=fn(b[None])[0]; o.location=tuple(q)
    for (o,b,d,t0,v),(_,a,fb) in zip(AB,cells[1][1]): k=ss(f,t0,t0+34); off=fn(fb[None])[0]-fb; put(o,b+off+(d*2.3+v*.6)*(1-k),(v[0]*(1-k),np.pi/2-a+v[1]*(1-k),0),min(1,9*k)+1e-4,k<=0)
    for o,b,d,t0,v in C3: k=ss(f,t0,t0+26); put(o,fn(b[None])[0]+(d*1.9+v*.5)*(1-k)); orient(o,d+A_([0,-.4,0])); put(o,s=min(1,9*k)*.9+1e-4,hide=k<=0)
    for g,h,p,t0 in HO: k=ss(f,t0,t0+12); q=fn(p[None])[0]; put(g,q+[0,-.5*(1-k),0],(np.pi/2,0,0),.13*min(1,3*k)+1e-4,k<=0); put(h,q+[0,-.01,0],(np.pi/2,0,0),.12*ss(f,t0+8,t0+16)+1e-4,f<t0+8)
    for o,i,u,v in IN: p=HO[i][2]; g=(f-HO[i][3]-16-50*u)/60.; q=min(max(g,0),1); put(o,C[1]+p+A_([p[0]*.7*q+v[0]*.25*q,-.35*q-.1,p[2]*.8*q+v[2]*.25*q]),s=.065*min(1,6*q)*(1-ss(q,.7,1))+1e-4,hide=g<=0 or g>=1)
    for o,left,u,b,rt,v in FR:
        g=(u+f*v/260.)%1; z=5.6-11.2*g; x=(C[0][0] if left else C[1][0])+b[0]; y=b[1]; cc_=C[0] if left else C[1]; dx,dz=x-cc_[0],z-cc_[2]; d=np.hypot(dx,dz); mn=2.0 if left else 2.35
        if d<mn: y-=(.0); x=cc_[0]+dx+np.sign(dx if abs(dx)>.02 else .02)*(math.sqrt(max(mn*mn-dz*dz,0))-abs(dx))*.55; y=-.95 if left else y
        on=1 if left else 1-ss(f,20+60*u,50+60*u); x=np.clip(x,-4.2,-.06) if left else max(x,.10); put(o,(x,y-.35,z),rt+f*.02,s=on*min(1,12*g,12*(1-g))+1e-4,hide=on<.02)
