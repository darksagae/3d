# more tools for the long version of film 45
exec(open(HERE+'/lib.py').read())
def rebuild(o,P,rr,n): me=tubed(np.asarray(P,float),rr,o.data.materials[0],n); V=np.empty(len(me.vertices)*3); me.vertices.foreach_get('co',V); setv(o,V.reshape(-1,3)); bpy.data.meshes.remove(me)
def bez(a,b,c,k): return (1-k)**2*A_(a)+2*k*(1-k)*A_(b)+k*k*A_(c)
def wall(col=(.44,.15,.14),y=5.): obj(A_([[-13,y,12],[13,y,12],[13,y,-14],[-13,y,-14]]),A_([[0,1,2],[0,2,3]]),F_('bwl',col,rough=.75,bump=.3,nscale=1.6,mottled=.35,coat=0.))
def lump(seed,R,m,b=.16,l=4,s=(1,1,1),fr=2.2): v,f=ico(l); return data(v*A_(s)*R*(1+b*nz(v,fr,seed)+.05*nz(v,7,seed+1))[:,None],f,m)
def fibres(n,y,z,seed,col=(.88,.70,.60)):
    r=R3(seed); m=F_('co',col,rough=.5,nscale=5,mottled=.15,coat=.1); t=np.linspace(-7,7,60)
    for i in range(n): tube(np.c_[t,0*t+r.uniform(*y),r.uniform(*z)+.17*np.sin(t*r.uniform(.5,1.2)+i*2)],r.uniform(.022,.055),m,7)
