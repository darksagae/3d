# small vessel along its length. germs slip in between the lining cells below, ride with the blood, and slip out above into the tissue (0-200); from 90 plasma cells gather around and the lining swells
exec(open(HERE+'/lib.py').read()); r=R3(7); ZV=.65
def bg(x,z,d): q=np.column_stack([x,z]); n=nz(q,1.3,3); w=np.sin(z*3.+1.4*np.sin(x*.8)+1.5*n); c=mix((.66,.36,.35),(.84,.56,.52),np.clip(.5+.5*w,0,1)); return paint(c,(w>.93)*.6,(.95,.78,.70))
section((-5,5),lambda x,y:0*x+8,-8,bg,y=1.9,nx=300,nz_=420,back=2.6); collagen(30,(-6,6),(-.4,1.5),(-6.5,-1.7),seed=3,r=(.03,.08)); collagen(26,(-6,6),(-.4,1.5),(3.,7.),seed=4,r=(.03,.08))
T=Tube(x=(-6.5,6.5),z=ZV,y=0,wall=.10,n=2,Rc=.50,seed=3,sp=2.0,q=.6)
ec,en=F_('ec1',(.88,.42,.34),bump=.3,coat=.3),F_('ecn',(.42,.16,.34),bump=.3); XE=np.arange(-5.7,5.8,1.18); EN=[(inst(ball(ec,4,(1,1,1),b=.05,seed=i)),inst(ball(en,3)),x+(.45 if s<0 else 0),s,r.uniform()) for s in (-1,1) for i,x in enumerate(XE)]
ME=trepd(1.35,.062,8,.024); G=[(inst(ME[0]),r.uniform(),r.normal(0,1,3),i) for i in range(15)]; gaps_lo=[x+.45+.59 for x in XE if -3.6<x+1.04<.3]; gaps_hi=[x+.59 for x in XE if -.6<x+.59<3.4]
pc=[cellm(plasma(.30,i,l=4)) for i in (3,4)]; lc=[cellm(lymphocyte(.25,i,l=4)) for i in (6,7)]; P=pack2(52,(-3.2,3.2),(-3.6,5.4),.56,5,ok=lambda p:1.62<abs(p[1]-ZV)<3.1); CE=[(copy((pc if i%5<3 else lc)[i%2]),p,86+r.uniform(0,78),r.uniform(0,6)) for i,p in enumerate(P)]
view=std((.5,-13.0,1.7),(0,0,.45),fs=2.5)
def frame(f):
    sw=ss(f,96,180); R_=1.22-.0*sw; T.set(lambda x:R_+.03*np.sin(x*1.2),f,T=34+18*sw)
    for i,(o,a,q,*_) in enumerate(T.c): pass
    for c_,n_,x,s,u in EN: t=.085+.26*sw*(.6+.8*u); z=ZV+s*(R_-t*.65); w=.575; op=0; put(c_,(x,-.05,z),(0,0,0),(w,.22,t)); put(n_,(x,-.20,z),(0,0,0),(.20,.10,.055+.09*sw))
    for o,u,v,i in G:
        t0=-26+150*u; k=(f-t0)/118.; gl=gaps_lo[i%len(gaps_lo)]; gh=gaps_hi[(i*2+1)%len(gaps_hi)]; gh=max(gh,gl+.9); K=[0,.24,.36,.72,.84,1.]; Q=[A_([gl-.5+.4*v[0],-.45,-3.1-.4*abs(v[1])]),A_([gl,-.30,ZV-R_-.35]),A_([gl+.15,-.35,ZV-R_+.75]),A_([gh-.2,-.45,ZV+R_-.80]),A_([gh,-.30,ZV+R_+.42]),A_([gh+.5+.5*v[2]*.6,-.45,4.0+.5*abs(v[1])])]; k_=min(max(k,0),1); 
        from scipy.interpolate import PchipInterpolator as PI; S=PI(K,A_(Q)); p=S(k_); d=S(min(k_+.02,1))-S(max(k_-.02,0)); an=math.atan2(-d[2],d[0]) if np.hypot(d[0],d[2])>1e-4 else -1.2; turn(o,ME,f*1.0,u); put(o,p+(.05*np.sin(f*.09+v*3)),(0,an+.10*math.sin(f*.11+i),0),s=float(ss(k,-.08,.0))+1e-3,hide=k<-.08)
    for e,p,t0,ph in CE: w=ss(f,t0,t0+38); s_=1 if p[1]>ZV else -1; q=A_([p[0]*.8+1.2*math.sin(ph),ZV+s_*4.9])*(1-w)+p*w; put(e,(q[0]+.02*math.sin(f*.1+ph),-.35,q[1]+.02*math.cos(f*.11+ph)),(0,ph+.1*math.sin(f*.05+ph),0),max(1e-3,min(1,w*5))); hide(e,w<=0)
