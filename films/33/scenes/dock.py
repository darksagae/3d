# virus binds CD4, then CCR5, membranes fuse, the cone slides in. 0..200. DRUG=1: no CCR5, it cannot enter
exec(open(HERE+'/lib.py').read()); NC=bool(os.environ.get('DRUG')); M_=Mem(x=(-5.4,5.5),h=.155,r=.080,col=(.46,.56,.72)); V=hivirus(1.45,nsp=20); c4,c5=cd4(),ccr5(); RC=[(inst(c4),x,y) for x,y in ((-.55,-1.0),(-3.1,-.8),(2.6,-.9),(-1.9,1.3),(1.5,1.6),(.5,.6),(-4.2,1.6),(3.9,1.2))]; R5=[] if NC else [(inst(c5),x,y) for x,y in ((.42,-1.05),(-2.3,.1),(3.2,.4),(-3.7,-.2),(1.4,.3))]; rb=Drift(7,(-8,8),(4,9),(1.5,7),1.7,.06,3); fs_=[inst(tubed([[0,0,0],[.02,0,.35],[0,0,.75]],.05,G4(),8)) for _ in range(5)]; view=std((.7,-12.4,2.0),(0,0,.25))
def frame(f):
    a=ss(f,0,50); b=ss(f,60,84); c=0 if NC else ss(f,92,126); d=0 if NC else ss(f,124,178); z=4.9*(1-a)+2.28-.10*b-.62*c-.45*d; put(V['e'],(1.3*(1-a),-.35,z+(.05*math.sin(f*.15) if NC else 0)),(0,(1-a)*1.4+(.10*math.sin(f*.12) if NC and f>60 else 0),0)); rb.go(f)
    cn=V['cone']; put(cn,(0,-.05,-3.4*d),(0,.35*math.sin(np.pi*d),0)); 
    for i,o in enumerate(V['sp']): pz=o.location.z; low=pz<-.5; o.scale=(1.38*(1-.85*c if low else 1),)*3
    def zf(x,y): q=np.sqrt(x**2+((y+1.0)*.9)**2); up=.75*c*np.exp(-((q-1.25)/.55)**2)*(1-.5*d); return up,np.column_stack([x*0,y*0])
    M_.go(zf,lambda x,y,q:(np.sqrt(x**2+((y+1.0)*.9)**2)<1.05*c+.04*q[:,0])&(c>.05))
    for o,x,y in RC: put(o,(x+(.10*b if abs(x+.55)<.01 else 0),y,0),(0,.12*b if abs(x+.55)<.01 else 0,0),hide=c>.4 and abs(x+.55)<.01)
    for o,x,y in R5: put(o,(x-.05*b,y,0),hide=c>.4 and abs(x-.42)<.01)
    for i,o in enumerate(fs_): w=ss(f,84,98)*(1-ss(f,112,124)); put(o,(-.45+i*.22,-1.0,-.12),s=(1,1,max(.01,1.25*w)),hide=w<=.02 or NC)
