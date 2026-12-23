# in the mosquito: male and female join, cross the stomach wall, a cyst grows and bursts with sporozoites. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(5); m=F_('gutw',(.70,.52,.36),bump=.4,nscale=4); nu_=F_('nu')
def col(x,z,d):
    c=np.tile(A_([.80,.60,.44]),(len(x),1))*(1+.08*nz(np.column_stack([x,z]),5,3)[:,None]); k=np.abs(((x+.55)%1.1)-.55); c=paint(c,k>.52,(.40,.22,.16)); c=paint(c,((k/.25)**2+((d-1.05)/.34)**2)<1,(.36,.14,.34)); c=paint(c,d<.16,(.92,.78,.58)); return paint(c,d>1.95,(.90,.66,.46))
section((-7,7),lambda x,y:.62+.16*np.abs(np.cos(x*np.pi/1.1))+.04*np.sin(y*3),-1.55,col,topcol=(.86,.62,.44)); rb=Drift(12,(-7,7),(-.3,6),(2.4,6.2),.85,.03,4)
fm=inst(ball(F_('fg',(.60,.52,.78),coat=.3),4,b=.05)); fnn=inst(ball(PN(),3),par=fm,p=(.1,-.85,.1),s=.34); mg=empty(); inst(tubedr(np.column_stack([np.linspace(0,1.3,40),0*np.linspace(0,1,40),.10*np.sin(np.linspace(0,9,40))]),.05*np.linspace(1,.3,40),PM(),8),par=mg); oo=inst(tubedr(np.column_stack([np.linspace(-1,1,40)*.72,0*np.linspace(0,1,40),.12*np.cos(np.linspace(-1.4,1.4,40))]),.20*(1-np.abs(np.linspace(-1,1,40))**2.4)**.6+.004,PM(),14)); cy_=Cell(1.45,7,mem=F_('cyw',(.80,.72,.62),bump=.25),cyt=F_('cyi',(.62,.56,.74),rough=.6),nuc=(),rough=.03,l=4)
S=[(inst(data_sp(.95,.040,i)),A_([r.uniform(-1,1),r.uniform(-1.05,-.5),r.uniform(-1,1)]),r.uniform(0,6,3),r.normal(0,1,3)) for i in range(90)]; view=std((.5,-13,1.4),(0,0,-.3))
def frame(f):
    a=ss(f,0,34); put(mg,A_([-4.2,-1.2,4.4])*(1-a)+A_([-.35,-1.2,2.6]),(0,.5*(1-a)+.4*math.sin(f*.8)*(1-a),0)); hide(mg,f>36); z=1-ss(f,38,52); put(fm,(.3,-1.0,2.5),s=.62*z+1e-3); hide(fm,z<=.02); u=ss(f,44,100); put(oo,A_([.3,-1.45,2.4])*(1-u)+A_([.0,-1.52,-1.6])*u,(0,1.2*ss(f,50,64),0),s=ss(f,40,52)*(1-ss(f,96,108))+1e-3,hide=f<40 or f>106)
    g=ss(f,96,150); b=ss(f,164,200); cy_.at((0,-.35,-3.1),sc=g+1e-3); hide(cy_.e,g<=0 or f>168)
    for i,(o,p,rt,v) in enumerate(S): w=ss(f,128+i%16,150+i%16); q=p/max(1,np.linalg.norm(p[[0,2]])/.92)*A_([1.3,1,1.3]); put(o,A_([0,-.35,-3.1])+q+(q*A_([2.2,.6,1.2])+v*1.1)*b,rt*A_([.2,1,.2])+b*v,s=w+1e-3,hide=w<=0)
    rb.go(f)
