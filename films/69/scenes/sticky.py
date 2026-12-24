# infected cells with knobs grip the wall of a tiny vessel and block it. 0..160
exec(open(HERE+'/lib.py').read()); TU=Tube(x=(-8,8),n=9,Rc=.95,sp=2.7,q=.62,wall=.22); r=R3(3); I=[]
for i,(x,s_) in enumerate(((-2.1,1),(-.75,-1),(.35,1),(1.55,-1),(2.6,1),(-2.9,-1),(-.6,1.02))): e=redcut(.95,knobs=46); P=Para(e,.95,i+2,14); P.set((1.0,1.75,1.3,1.75,1.15,1.6,1.4)[i]); I.append((e,x,s_,18*i))
collagen(100,(-9,9),(2.6,5),(-6,6),4); nu=ball(F_('nu'),3,(.55,.3,.16)); [inst(nu,(x,.15,z*2.36)) for x,z in ((-4.4,1),(.2,-1),(3.9,1),(-3.,-1))]; BL=2.05; view=std((.6,-13.5,1.4),(0,0,0))
br=tubed([[0,0,0],[.02,0,.13],[-.02,0,.26]],.022,F_('ig',(.90,.58,.10))); BR=[]
for e,x,s_,t0 in I[:4]: 
    for k in range(7): BR.append((inst(br),x+(k-3)*.17,s_,t0))
def frame(f):
    mv=max(0,f-70)*1.4*2.7/40; ex=9.*ss(f,74,135)
    def mp(x,q):   # blood beyond the block drains away, blood before it piles up
        if f<=70: return x,False
        x0=x-mv
        if x0>-3.: return x0+mv+ex,x0+mv+ex>8
        return min(x,-3.-2.4*(q*7.3%1)),False
    TU.set(lambda x:BL+0*x,f,v=1.4,mp=mp)
    for e,x,s_,t0 in I: u=ss(f,t0-6,t0+40); zz=s_*(BL-.99) if abs(s_)==1 else 0; put(e,(-9.5+(x+9.5)*u,-.35+.2*(abs(s_)!=1),zz*u),(0,(1-u)*5+.5*s_,0)); hide_=u<=0; e.hide_render=hide_
    for o,x,s_,t0 in BR: u=ss(f,t0+34,t0+50); put(o,(x,-.3,s_*(BL+.03)),(0,np.pi if s_>0 else 0,0),s=u*.8+1e-3)
