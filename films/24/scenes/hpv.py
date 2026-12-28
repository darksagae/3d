# HPV slips through a tear, enters a basal cell, its genes join the DNA; E6 (red) destroys p53 (gold), E7 (violet) pulls RB (green) away. 0..240
r=R3(12); view=std((.5,-13.2,1.8),(0,0,.1)); mm=F_('km',(.72,.44,.42),bump=.35); cc_=F_('kc',(.88,.66,.62),rough=.55,coat=.1); nk=F_('kn',(.40,.16,.38),bump=.35)
big=Cell(2.05,5,mem=mm,cyt=cc_,nuc=(),l=5,rough=.035,squash=(1.12,1,1)); BC=A_([0,.6,-1.55]); big.at(BC); nu=data(ico(5)[0]*A_([1,.5,.92])*(1+.02*nz(ico(5)[0],4,3))[:,None]*1.22,ico(5)[1],nk); NU=BC+A_([.15,-.62,-.12]); inst(nu,NU)
for x in (-4.45,4.45): c=Cell(2.0,6+int(x>0),mem=mm,cyt=cc_,nuc=((0,0,.52,.48,0),),nucm=nk,l=4,rough=.035); c.at((x,.7,-1.55))
UP=[]; 
for j,(z,h) in enumerate(((1.35,.62),(2.45,.50),(3.4,.40),(4.2,.32))):
    for i in range(-3,4):
        x=i*2.05+(j%2)*1.0; gap=.62-.05*j; 
        if abs(x-.2)<1.03+0*gap: x+=(.42 if x>.2 else -.42)*(1+.0*j)
        c=Cell(1.0,20+j*7+i,mem=mm,cyt=cc_,nuc=((0,0,.30,.34,0),),nucm=nk,l=4,rough=.05); c.at((x+(.42 if x>1.5 else (-.42 if x<-1.1 else 0)),.7,z)); c.e.scale=(.98,1,h); UP.append(c)
m3=F_('km3',(.50,.28,.27),bump=.35); c3=F_('kc3',(.62,.42,.40),rough=.6,coat=.05)
for j,(z,h) in enumerate(((1.80,.62),(2.90,.50),(3.8,.42),(.75,.62))):
    for i in range(-4,5):
        x=i*1.75+(j%2)*.8+.1
        if -.1<x<1.6: x+=.75 if x>.77 else -.75
        c=Cell(1.0,60+j*9+i,mem=m3,cyt=c3,nuc=((0,0,.28,.32,0),),nucm=nk,l=4,rough=.05); c.at((x,2.3,z)); c.e.scale=(1.05,1,h*1.25)
bmz=F_('bmz',(.95,.80,.62),rough=.35,coat=.4); X=np.linspace(-7,7,60); tube(np.column_stack([X,0*X-.5,-3.75+.08*np.sin(X*1.3)]),.08,bmz,10); collagen(60,(-8,8),(-.4,3),(-6.6,-4.05),4)
vv=ico(3)[0]; kn=ico(2)[0]*1.0; phi=np.arange(72)+.5; inc=np.arccos(1-2*phi/72); az=np.pi*(1+5**.5)*phi; kp=np.column_stack([np.cos(az)*np.sin(inc),np.sin(az)*np.sin(inc),np.cos(inc)]); vir=beads(np.vstack([[0,0,0],kp*.23]),np.r_[.215,np.full(72,.052)],F_('cap',(.30,.52,.66),bump=.1,coat=.4),j=.02,l=2)
VI=[(inst(vir),r.uniform(.55,1.02),r.uniform(3.,9.),r.uniform(0,6,3),r.uniform(.7,1.3)) for _ in range(16)]; V0=inst(vir)
ep=np.linspace(0,2*np.pi,80); gm=glow('vg',(1.,.30,.16),1.0); ring=tubed(np.column_stack([.26*np.cos(ep),.04*np.sin(9*ep),.26*np.sin(ep)]),.035,gm,8); RG=inst(ring)
def host(t): return np.column_stack([-.95+1.9*t,-.08*np.cos(t*9)-.05,.34*np.sin(t*7.5)-.05])
hs=F_('hA',(.24,.46,.72),coat=.4); hq=F_('hB',(.82,.56,.24),coat=.4); HB=[]; PZ=NU+A_([0,-.72,0])
def strand(P,ph,rr=.075,k=26): T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.column_stack([-T[:,2],0*T[:,0],T[:,0]]); s=np.linspace(0,1,len(P)); a=s*k*2*np.pi/2+ph; return P+rr*(np.cos(a)[:,None]*N+np.sin(a)[:,None]*A_([0,1,0]))
p53=blob(glow('p53',(1.,.72,.18),.7),6,.21,2,l=3); fr=ball(glow('p53b',(1.,.66,.16),.6),2); rb=blob(F_('rb1',(.30,.62,.40),bump=.2,coat=.4),9,.25,4,l=3); e6=blob(F_('e6',(.86,.14,.12),bump=.2,coat=.4),5,.17,6,l=3); e7=blob(F_('e7',(.56,.30,.86),bump=.2,coat=.4),5,.17,8,l=3); gt=beads([[x,0,0] for x in np.linspace(-.24,.24,4)],.10,F_('e2f',(.86,.80,.70),coat=.3),l=3)
P5=[(inst(p53),NU+A_([.72*math.cos(a)*1.0,-.80,.70*math.sin(a)]),a,[inst(fr,s=.05) for _ in range(6)],inst(e6)) for a in (.5,1.55,2.6,3.6,5.6)]
R_=[(inst(gt),inst(rb),inst(e7),NU+A_([x,-.86,z])) for x,z in ((-.42,-.52),(.50,-.50))]
gl=inst(ball(see('ng',(1.,.5,.4),.0),2),(0,20,0))
def frame(f):
    for o in HB: bpy.data.objects.remove(o)
    HB.clear()
    for o,x,z,rt,sp in VI: q=f*.030*sp; zz=max(z-q,.52+.09*(z-3)); put(o,(x+.10*math.sin(f*.05+z),-.25+.1*math.sin(z*3),zz+.03*math.sin(f*.08+z)),rt+f*.015,s=.9)
    # one virus enters the cell and opens at the nucleus
    a=ss(f,0,34); b=ss(f,34,72); p=A_([.80,-.45,4.8])*(1-a)+A_([.62,-.50,.66])*a; tg=NU+A_([.1,-.62,1.32]); p=p+(tg-p)*b; op=ss(f,70,86); put(V0,p,(f*.03,0,f*.02),s=max(1e-3,1-op),hide=op>=1)
    g=ss(f,72,86); mv=ss(f,86,108); jn=ss(f,106,132); c=tg+(PZ+A_([0,-.12,.0])-tg)*mv; put(RG,c,(0,f*.03,0),s=max(1e-3,g*(1-jn)),hide=g<=0 or jn>=1)
    t=np.linspace(0,1,150); w=.11*jn; P=host(t)+PZ; lo,hi=.5-w,.5+w; k=26
    for ph,m in ((0,hs),(2.4,hq)): 
        S=strand(P,ph)
        for q in ((t<=lo+.004),(t>=hi-.004)): HB.append(tube(S[q],.032,m,7))
        if w>.012: HB.append(tube(S[(t>=lo-.004)&(t<=hi+.004)],.036,gm,7))
    for i,(o,q,an,fg,e) in enumerate(P5):
        t0=140+i*11; come=ss(f,t0,t0+22); br=ss(f,t0+26,t0+42); src=PZ; pe=src+(q+A_([.02,-.22,.16])-src)*come; put(e,pe+A_([.5*math.cos(an),0,.5*math.sin(an)])*0,(f*.04,i,0),s=max(1e-3,ss(f,t0-6,t0+6)),hide=f<t0-6)
        put(o,q+A_([0,.0,.03*math.sin(f*.08+i)]),(0,i,f*.01),s=max(1e-3,1-br),hide=br>=1)
        for j,h in enumerate(fg): an2=j*1.05+i; fly=ss(f,t0+26,t0+66); put(h,q+A_([math.cos(an2),-.3,math.sin(an2)])*(.08+.42*fly),s=.055*br*(1-ss(f,t0+48,t0+68))+1e-3,hide=br<=0 or f>=t0+68)
    for i,(o,b_,e,q) in enumerate(R_):
        t0=150+i*18; come=ss(f,t0,t0+22); go=ss(f,t0+26,t0+58); d=A_([-.72 if i==0 else .62,-.12,-.12])*go; put(o,q,(0,.3*(i-.5),0),s=1.); put(b_,q+A_([0,-.16,.12])+d,(0,i*2+go*1.5,0)); put(e,PZ+(q+A_([.05,-.40,.30])-PZ)*come+d,(f*.03,0,i),s=max(1e-3,ss(f,t0-6,t0+6)),hide=f<t0-6)
