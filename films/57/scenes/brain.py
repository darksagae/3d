# MODE: turn (0-119 loop), map (territories fade in 0-60), core (0-160: silent zone, then dead core grows), below (circle of Willis from underneath, 0-119), sah (berry aneurysm bursts 0-140), neck (four arteries climb, 0-119 loop)
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','turn'); c_=kit.camera(42); world(bg=(.030,.012,.016)); c_.data.dof.use_dof=False
def light(d): d=A_(d,float); cyc.area('k',tuple(d*1.0+A_([0,0,9])),(0,0,0),6,2300,(1,.95,.90)); cyc.area('f',tuple(d*.9+A_([4,-9,-5])),(0,0,0),8,900,(.9,.92,1)); cyc.area('r',tuple(-d*.8+A_([0,0,9])),(0,0,0),5,1500,(1,.68,.56))
CORE=A_([58,-98,1578.]); COL=[A_([.80,.26,.22]),A_([.24,.52,.76]),A_([.86,.66,.20])]
if MD in('turn','map','core'):
    B=brain(); MC=mca(); 
    if MD!='turn' or 1: base_arteries()
    light((13,-5,3))
    def frame(f):
        if MD=='turn': a=.55*math.sin(2*np.pi*f/120); kit.look(c_,(21*math.cos(a-.12),21*math.sin(a-.12)-1.,2.6),(0,0,-.5),(0,0,1))
        else: kit.look(c_,(21,-2.4,2.6),(0,-.1,-.5),(0,0,1))
        if MD=='map':
            u=ss(f,6,60)
            for o,V,c in B:
                if o.name[:3] in('cbl','pon','med','mid'): continue
                t_=terr(V); cc=A_(COL)[t_]*(1+.05*nz(V,.2,3))[:,None]; setc(o,c*(1-.62*u)+cc*.62*u); o.data.update()
        if MD=='core':
            for o,V,c in B:
                d=np.linalg.norm((V-CORE)*A_([.6,1,1]),axis=1)+3.5*nz(V,.12,7); pe=(1-sm((d-40)/7))*(V[:,0]>0)*ss(f,5,40); co=(1-sm((d-(34*ss(f,50,158)))/5))*(V[:,0]>0)*(f>50); cc=paint(c,pe*.62,(.40,.40,.56)); setc(o,paint(cc,co*.92,(.17,.09,.11))); o.data.update()
            for o,P in MC: o.hide_render=False
            if f<=2: [setattr(o,'hide_render',False) for o,_ in MC]
else:
    if MD=='neck':
        brain(alpha=None); base_arteries(); light((3,-14,2)); [art([(24*s,-108,1370),(23*s,-109,1400),(20*s,-112,1440)],3.0,2.7) for s in (1,-1)]; [art([(24*s,-96,1370),(19*s,-86,1400),(17*s,-80,1430),(12*s,-78,1455),(5*s,-86,1470)],1.9,1.9) for s in (1,-1)]
        ver=F_('vb_',(.88,.80,.64),bump=.4,nscale=2.5); 
        for k in range(6): z=1375+k*15.; v_,f_=ico(4); inst(data(v_*A_([1.35,.62,.42])*(1+.05*nz(v_,4,k))[:,None],f_,ver),W3((0,-72,z))); inst(data(v_*A_([1.0,.2,.18]),f_,ver),W3((0,-58,z-2)))
        def frame(f): a=.30*math.sin(2*np.pi*f/120); kit.look(c_,(26*math.sin(a),-26*math.cos(a),-2.5),(0,0,-3.6),(0,0,1))
    else:
        brain(); base_arteries(); cyc.area('k',(-4,-9,-14),(0,0,0),6,2600,(1,.95,.9)); cyc.area('f',(8,4,-14),(0,0,0),8,1300,(.9,.92,1)); cyc.area('r',(0,-14,3),(0,0,0),5,900,(1,.7,.6)); an_=None
        if MD=='sah':
            A0=W3((0,-138.5,1548.5)); an_=inst(ball(F_('ane',(.80,.10,.07),coat=.5,bump=.1),4,b=.05),A0); r=R3(3); me=rbcd(.075); RB=[(inst(me),r.normal(0,1,3),r.uniform(),r.uniform(0,6,3)) for _ in range(420)]; pool=ball(F_('pool',(.40,.02,.02),bump=.5,nscale=3,coat=.6),4,(1,1,.30),b=.10); PO=[(inst(pool,W3((x,y,1547.5))),s_) for x,y,s_ in ((0,-136,.75),(9,-128,.55),(-9,-128,.55),(0,-120,.7),(10,-112,.45),(-10,-112,.45),(0,-146,.55))]
        def frame(f):
            if MD=='below': a=.35*math.sin(2*np.pi*f/120); kit.look(c_,(2.6*math.sin(a),-6.2,-15.0),(0,-1.3,-.8),(0,-1,0))
            else:
                kit.look(c_,(.7,-5.2,-9.2),(0,-2.1,-1.35),(0,-1,0)); g=.20+.13*ss(f,0,44)+(.03*math.sin(f*.8) if f<50 else 0); b=ss(f,52,60); put(an_,A0,s=(g*(1-.45*b),)*3)
                for i,(o,v,u,rt) in enumerate(RB): t0=54+u*46; q=(f-t0)/44.; d=v/np.linalg.norm(v); put(o,A0+A_([d[0]*1.9,d[1]*1.9-.1,-.30-abs(d[2])*.55])*(max(q,0)**.6)*(.4+.8*abs(v[1])),rt+f*.03*(q<1),hide=q<=0)
                for o,s_ in PO: k=ss(f,64+20*s_,132); put(o,s=s_*k+1e-3,hide=k<=0)
