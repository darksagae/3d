# inside one red cell: ring, growing parasite with dark pigment, then many new parasites; at the end it bursts. 0..200
exec(open(HERE+'/lib.py').read()); e=redcut(2.3,knobs=0); P=Para(e,2.3,1,18); rb=Drift(9,(-9,9),(4,9),(-6.5,6.5),1.6,.05,3); view=std((.5,-13,1.0),(0,0,0)); r=R3(3); FR=[]
v,f_=ico(4); sh=F_('rbo'); 
for i in range(26): a=i/26*2*np.pi; t_=np.linspace(0,1,6); FR.append((inst(data(ico(3)[0]*A_([.34,.10,.20])*(1+.2*nz(ico(3)[0],3,i))[:,None],ico(3)[1],sh)),a,r.normal(0,1,3))) 
def frame(f):
    P.set(min(2.,f/150*2.0)); b=ss(f,168,200); hide_=f>172
    for c in e.children:
        if c.type=='MESH' and c not in P.pc: c.hide_render=hide_
    for i,(m,p0,b_) in enumerate(P.me):
        if hide_: put(m,(p0+A_([0,.3,0]))*(1+1.25*b)+r_n[i]*b*.9,(.3+b*2,b_+b*r_n[i][0]*2,b),s=1); hide(m,False)
    for o,a,n in FR: put(o,A_([math.cos(a)*2.3,0,math.sin(a)*2.3])*(1+.55*b)+n*.4*b,(n[0]*b*2,-a+np.pi/2,n[1]*b*2),s=(1-.5*b)*1.3,hide=not hide_)
    rb.go(f)
r_n=R3(8).normal(0,1,(18,3))
