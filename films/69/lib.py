# malaria shapes
PM=lambda:F_('par',(.42,.40,.72),bump=.25,nscale=9,coat=.25); PN=lambda:F_('parn',(.62,.08,.22),coat=.3); PG=lambda:F_('pig',(.10,.06,.04),rough=.35,coat=.5)
def mero(s=.16,par=None):   # pear-shaped merozoite, tip towards +z
    v,f=ico(3); V=v*A_([.78,.78,1.15]); V[:,2]+=.0; V[:,:2]*=(1-.42*np.clip(V[:,2],0,2)**1.4)[:,None]; e=empty(); e.parent=par; inst(data(V*s*(1+.04*nz(v,5,2))[:,None],f,PM()),par=e); inst(ball(PN(),2),(0,-s*.55,-s*.30),s=s*.42,par=e); return e
def sporo(L=1.1,r=.07,ph=0): t=np.linspace(-1,1,40); return data_sp(L,r,ph)
def data_sp(L,r,ph): t=np.linspace(-1,1,40); return tubedr(np.column_stack([t*L/2,0*t,.10*L*np.cos(t*2.2+ph)]),r*(1-np.abs(t)**3)**.6+.004,PM(),10)
def redcut(R=1.,dark=0.,par=None,knobs=0):   # red cell opened flat: floor of haemoglobin, rim behind
    e=empty(); e.parent=par; v,f=ico(5); V=v*A_([1,.42,1])*R; V*= (1+.012*nz(v,4,2))[:,None]; k=V[:,1]>-.02; fm=f[k[f].all(1)]; m=F_(f'rbo',(.50,.02,.018),bump=.15,coat=.15); inst(data(V,fm,m),par=e)
    a=np.linspace(0,2*np.pi,160); rr=np.linspace(0,1,30); X=np.outer(rr,np.cos(a)).ravel()*R; Z=np.outer(rr,np.sin(a)).ravel()*R; Y=.10*np.cos(np.clip(np.repeat(rr,160)*1.9,0,3.14))*R-.06*R; inst(data(np.column_stack([X,Y,Z]),grid(30,160),F_('rbf',(.60,.05,.035),rough=.5,bump=.2,nscale=7,mottled=.2,coat=.08)),par=e); inst(tubed(np.column_stack([np.cos(a)*R*.99,0*a-.02,np.sin(a)*R*.99]),.035*R,m,8),par=e)
    if knobs:
        r=R3(4); kb=ball(F_('kn',(.92,.80,.72),coat=.3),2)
        for _ in range(knobs): d=r.normal(0,1,3); d/=np.linalg.norm(d); d[1]=abs(d[1])*.6; b=r.uniform(0,2*np.pi); d=A_([math.cos(b),r.uniform(-.04,.5),math.sin(b)]); n=d/np.linalg.norm(d*A_([1,1/.42,1])); inst(kb,n*R*1.01,s=.045*R,par=e)
    return e
class Para:   # parasite inside an opened red cell: stage 0 ring .. 1 trophozoite .. 2 schizont
    def __init__(s,e,R=1.,seed=1,n=16):
        r=R3(seed); s.R=R; a=np.linspace(0,2*np.pi,60); s.ring=empty(); s.ring.parent=e; wob=1+.08*np.sin(2*a+seed); inst(tubed(np.column_stack([np.cos(a)*wob,0*a,np.sin(a)*wob])*.21*R,.042*R,PM(),10),par=s.ring); inst(ball(PN(),3),(.21*R,-.03*R,.05*R),s=.075*R,par=s.ring); s.p0=A_([r.uniform(-.3,.3)*R,-.12*R,r.uniform(-.3,.3)*R])
        v,f=ico(4); s.tro=inst(data(v*A_([1,.45,.85])*(1+.14*nz(v,3,seed)+.06*nz(v,7,seed+1))[:,None]*.36*R,f,PM()),par=e); s.tn=inst(ball(PN(),3),par=s.tro,p=(.10*R,-.15*R,.10*R),s=.10*R); s.pg=[inst(ball(PG(),2),A_([-.08,-.17,-.06])*R+r.normal(0,.03,3)*R*A_([1,.3,1]),s=r.uniform(.016,.028)*R,par=s.tro) for _ in range(14)]
        s.me=[]; P=[]
        for i in range(n): 
            q=.62*R*((i+.5)/n)**.5+.10*R; b=i*2.39996; m_=mero(.145*R,e); s.me.append((m_,A_([q*math.cos(b),-.16*R,q*math.sin(b)]),b))
        s.pc=[inst(ball(PG(),2),A_([0,-.18,0])*R+r.normal(0,.035,3)*R*A_([1,.3,1]),s=r.uniform(.02,.032)*R,par=e) for _ in range(20)]
    def set(s,g):
        a=1-sm((g-.55)/.25); put(s.ring,s.p0,s=max(a*(.75+.5*min(g/.5,1)),1e-3),hide=a<=.01); b=float(sm((g-.5)/.3)*(1-sm((g-1.45)/.25))); put(s.tro,s.p0*(1-min(1,g*.8)),s=max(b*(.6+.85*min(max(g-.5,0),1)),1e-3)); hide(s.tro,b<=.01); c=float(sm((g-1.35)/.35))
        for i,(m,p0,b_) in enumerate(s.me): put(m,p0*(.35+.65*c)*A_([1,0,1])+A_([0,p0[1],0]),(.3,b_,0),s=max(c,1e-3)); hide(m,c<=.01)
        for o in s.pc: o.hide_render=c<.3
