# blood with several infected cells in different stages and banana-shaped gametocytes. loop 0..119
exec(open(HERE+'/lib.py').read()); r=R3(4); rb=Drift(26,(-8,8),(.6,8),(-6.5,6.5),1.05,.133,5); I=[]
for i,(x,z,g) in enumerate(((-2.2,3.4,.2),(1.7,1.6,1.),(-1.9,-.9,1.85),(1.9,-2.5,.3),(-1.2,-4.6,1.2))): e=redcut(1.12); P=Para(e,1.12,i+2,16); P.set(g); I.append((e,x,z,i))
G=[]
for x,z,a in ((2.7,4.7,.5),(-.1,1.2,-.7),(.6,-4.0,.2)): u=np.linspace(-1,1,50); o=inst(tubedr(np.column_stack([1.15*np.sin(u*1.15),0*u,-1.0*np.cos(u*1.15)+.7]),.25*(1-np.abs(u)**3)**.5+.004,F_('gam',(.46,.42,.74),coat=.3),16)); [inst(ball(PG(),2),(r.normal(0,.13),-.24,-.28+r.normal(0,.05)),s=.035,par=o) for _ in range(12)]; G.append((o,x,z,a))
view=std((.4,-13,.6),(0,0,0))
def frame(f):
    a=2*np.pi*f/120; rb.go(f)
    for e,x,z,i in I: put(e,(x+.10*math.sin(a+i),-.2,z+.10*math.cos(a+i*2)),(.12*math.sin(a+i),.25*math.sin(a+i),0))
    for k,(o,x,z,b) in enumerate(G): put(o,(x+.1*math.sin(a+k),-.3,z+.12*math.cos(a+k)),(.0,b+.15*math.sin(a+k),0))
