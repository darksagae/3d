# ammonia (violet) leaves a brain capillary, enters a star-shaped astrocyte, becomes glutamine (green); water follows and the cell swells and presses on its neighbours. 0..240
r=R3(9); view=std((.7,-14.0,1.8),(0,0,.1),fs=2.2); am=F_('am',(.62,.44,.66),bump=.4,nscale=5); ac=F_('acy',(.84,.70,.84),rough=.55,coat=.1); nk=F_('an',(.36,.18,.46),bump=.35)
AR=[(-2.0,1.9),(-.5,2.2),(1.2,2.1),(2.6,1.1),(2.7,-.8),(1.5,-2.2),(-.4,-2.6),(-2.2,-1.9),(-2.8,.2)]; Cc=A_([0,0,-.55]); AS=Cell(1.18,4,mem=am,cyt=ac,nucm=nk,nuc=((.05,.05,.40,.38,.3),),l=6,rough=.04,feet=[((x,-.1,z),.20,.03) for x,z in AR]); 
TV=Tube(x=(-8,8),z=3.05,y=.1,n=14,Rc=.24,sp=1.9,q=.7,wall=.12,seed=3); arms=[[None] for _ in AR]; 
def ap(k,n=46):
    x,z=AR[k]; e=A_([x*1.02,0,z]) if z<1.5 else A_([x*1.1,-.05,2.72]); t=np.linspace(0,1,n)[:,None]; s=A_([x,0,z]); s=s/np.linalg.norm(s)*.95; p=Cc+s; q=np.array(p)*(1-t)+e*t; nrm=A_([-(e-p)[2],0,(e-p)[0]]); nrm/=np.linalg.norm(nrm); return q+nrm*(.16*np.sin(t*np.pi*2+k)*np.sin(np.pi*t)),z>=1.5
PT=[ap(k) for k in range(len(AR))]; NE=[]
for x,z,s,sd in ((-3.0,-3.7,.9,1),(3.05,-3.3,.95,2),(3.6,2.6-1.2,.6,3)): NE.append((Cell(s,40+sd,mem=F_('nem',(.72,.56,.36),bump=.35),cyt=F_('nec',(.90,.78,.58),rough=.55),nucm=F_('nen',(.40,.24,.30)),nuc=((0,0,.42,.42,0),),l=4,rough=.10),A_([x,.3,z])))
for i in range(16): x0,z0=r.uniform(-4,4),r.uniform(-5.6,1.6); t=np.linspace(-1,1,40); a=r.uniform(0,3.14); tube(np.column_stack([x0+3*t*math.cos(a)+.2*np.sin(t*4+i),1.9+r.uniform(0,2)+0*t,z0+3*t*math.sin(a)+.2*np.cos(t*3+i)]),r.uniform(.05,.11),F_('axn%d'%(i%2),((.70,.56,.40),(.60,.46,.50))[i%2],bump=.25),8)
nh=beads([[0,0,0],[.07,0,.05],[-.07,0,.05],[0,0,-.085]],[.062,.036,.036,.036],glow('nh',(.55,.22,1.),1.4),l=2); gl=beads([[0,0,0],[.10,0,.04],[.20,0,-.02],[-.10,0,-.04],[-.18,0,.05]],[.07,.065,.07,.065,.075],F_('gln',(.22,.66,.30),coat=.5),l=2); wt=beads([[0,0,0],[.075,0,.055],[-.075,0,.055]],[.075,.045,.045],see('h2o',(.62,.82,.96),.72,rough=.15,coat=.9),l=2)
AM=[(inst(nh),inst(gl),r.integers(0,3),r.uniform(),r.uniform(0,2*np.pi),r.uniform()**.5,r.uniform(0,6,3)) for _ in range(110)]; WA=[(inst(wt),r.integers(0,9),r.uniform(),r.uniform(0,2*np.pi),r.uniform()**.5,r.uniform(0,6,3)) for _ in range(120)]; FR=[(inst(nh),r.uniform(0,1),r.uniform(-.35,.35),r.uniform(0,6,3)) for _ in range(40)]
def frame(f):
    sw=ss(f,96,232); g=1+.46*sw; TV.set(lambda x:.66*(1-.34*sw*np.exp(-(x/2.6)**2)),f,cz=lambda x:.10*np.sin(x*.7),T=26); AS.at(Cc,(0,.02*math.sin(f*.04),0),sc=g)
    for k,(h,(P,foot)) in enumerate(zip(arms,PT)):
        if h[0]: bpy.data.objects.remove(h[0])
        n=len(P); t=np.linspace(0,1,n); R=(.30*(1-t)**1.3+.10)*(1+.55*sw)+(.20*np.exp(-((t-1)/.10)**2)*(1+.4*sw) if foot else 0); R[-1]*=.3; R[-2]*=.75; h[0]=inst(tubedr(P+A_([0,.02,0]),R,am,14))
    for c,p in NE: c.at(p*(1+.09*sw),(0,.03*math.sin(f*.05+p[0]),0),sc=1-.12*sw)
    for o,u,q,ph in FR: x=(u*9+f*.055)%9-4.5; put(o,(x,-.42,3.05+q+.10*math.sin(x*.7)),ph+f*.02,s=ss(f,4,24)*min(1,4*(4.5-abs(x)))+1e-3)
    for a,b,k,u,an,q,ph in AM:
        k=(0,1,2)[k]; P=PT[k][0]; t0=14+150*u; w=(f-t0)/48.
        if w<=0: put(a,hide=True); put(b,hide=True); continue
        w=min(w,1.); s0=P[-1]+A_([.5*math.cos(an),-.45,.55]); i=(1-ss(w,.18,.72))*(len(P)-1); m=P[int(i)]+A_([.05*math.cos(ph[0]),-.38,.05*math.sin(ph[1])]); tg=Cc+A_([.98*q*math.cos(an),-.56,.98*q*math.sin(an)])*A_([g,1+.35*sw,g]); p=s0+(m-s0)*ss(w,0,.18); p=p+(tg-p)*ss(w,.70,1.); cv=ss(f,t0+50,t0+62); p=p+(.02*np.sin(f*.07+ph) if w>=1 else 0); put(a,p,ph+f*.02,s=1.05*ss(w,0,.1)*(1-cv)+1e-3,hide=cv>=1); put(b,p,(0,ph[0]+f*.01,0),s=1.0*cv+1e-3,hide=cv<=0)
    for o,k,u,an,q,ph in WA:
        t0=92+100*u; w=ss(f,t0,t0+40); d=A_([math.cos(an),0,math.sin(an)]); s0=Cc+d*A_([2.5,0,2.3])+A_([0,-.9,0]); tg=Cc+d*A_([q*1.0*g,0,q*1.0*g])+A_([0,-.62*(1+.35*sw),0]); put(o,s0+(tg-s0)*w+.05*np.sin(f*.06+ph),ph+f*.02,s=1.05*ss(f,t0-26,t0-6)+1e-3,hide=f<t0-26)
