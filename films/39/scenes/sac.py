# one healthy air sac: oxygen crosses, blood turns from dark to bright. loop 0..149 ; BLOCK=1: sac full of fluid, blood stays dark
exec(open(HERE+'/lib.py').read()); mac=macrophage(.52,3,l=4); mac.at((-1.25,-.1,-1.55)); BL=bool(os.environ.get('BLOCK')); view=std((.3,-11.6,.7),(0,0,0))
if BL:
    v,f_=ico(5); obj(v*A_([1,.60,1])*R0*.985*(1+.05*nz(v,2.2,0))[:,None],f_[(v[:,1]>-.02)[f_].all(1)],wl); a=np.linspace(0,2*np.pi,200); rr=np.linspace(0,1,40); X=np.outer(rr,np.cos(a)*np.interp(a,RIN[0][0],RIN[0][1])).ravel()*.99; Z=np.outer(rr,np.sin(a)*np.interp(a,RIN[0][0],RIN[0][1])).ravel()*.99; V=np.column_stack([X,.10+.05*nz(np.column_stack([X,Z]),2.5,3),Z]); obj(V,grid(40,200),F_('exu',(.80,.56,.36),rough=.3,bump=.3,nscale=2.5,mottled=.35,coat=.6))
    N=[neutrophil(.26,i+3,l=3) for i in range(16)]; [n_.at((q*math.cos(b),-.05,q*math.sin(b)),(0,i,0)) for i,(n_,q,b) in enumerate(zip(N,2.0*((np.arange(16)+.6)/16)**.5,np.arange(16)*2.39996))]
def frame(f): caps(f,0. if BL else 1.); air(f,.12 if BL else 1.)
if BL:
    def air(f,amt=1.):
        for i,(o,u,v,rt) in enumerate(AIR): k=(f/150.+u)%1; put(o,A_([-3.+.5*v[0],-.6,3.6-0*k])+A_([.3*v[1],0,.8*v[2]])+.1*np.sin(f*.1+v*4),rt+f*.04,hide=i>24)
        for o,*_ in CC: o.hide_render=True
