# chromosome 8 (blue) and 14 (amber) break and swap their ends; MYC lands beside the antibody gene and is switched on. 0..240
r=R3(6); view=std((.5,-13.2,.9),(0,0,0)); A8=F_('c8',(.24,.44,.68),rough=.5,bump=.45,nscale=9,coat=.2); B8=F_('c8b',(.12,.24,.44),rough=.5,bump=.45,nscale=9,coat=.2); A14=F_('c14',(.84,.56,.22),rough=.5,bump=.45,nscale=9,coat=.2); B14=F_('c14b',(.55,.32,.10),rough=.5,bump=.45,nscale=9,coat=.2)
nm=F_('cyn',(.52,.40,.62),bump=.35,nscale=4,rough=.7,coat=.05); v,f_=ico(6); inst(data(v*A_([10,5,13])*(1+.03*nz(v,5,2))[:,None],f_[(v[f_][:,:,1]>.12).all(1)][:,::-1],nm),(0,2.2,0)); CH=[]
for i in range(34):   # loose chromatin behind
    P=[A_([r.uniform(-4,4),r.uniform(3.0,5.5),r.uniform(-6,6)])]; d=r.normal(0,1,3)
    for _ in range(40): d=d*.8+r.normal(0,.5,3); d/=np.linalg.norm(d); P.append(P[-1]+d*.20)
    tube(A_(P),r.uniform(.05,.09),F_('chr%d'%(i%2),((.34,.20,.44),(.44,.26,.50))[i%2],bump=.3),7)
def arm(z0,z1,xs,R,ma,mb,bands,par,off=0):   # one chromatid piece from z0 to z1 with dark bands
    n=max(12,int(abs(z1-z0)*26)); z=np.linspace(z0,z1,n); 
    x=xs+.16*np.sign(xs)*sm(np.abs(z-off)/.5); e=np.minimum(np.abs(z-z0),np.abs(z-z1)); rad=R*(1-.42*np.exp(-((z-off)/.16)**2))*np.sqrt(np.clip(1-(1-np.clip(e/R,0,1))**2,.0,1)*.98+.02); 
    P=np.column_stack([x,0*z,z]); inst(tubedr(P,rad,ma,18),par=par)
    for a,b in bands:
        k=(z>=a)&(z<=b)
        if k.sum()>3: q=rad[k]*1.035; q[0]*=.96; q[-1]*=.96; inst(tubedr(P[k],q,mb,18),par=par)
X8,X14=-1.55,1.55; e8,e14,t8,t14=[empty() for _ in range(4)]; R=.36; BR8,BR14=-2.15,-1.75; S=.34
for s_ in (-1,1):
    arm(2.75,BR8,s_*.22,R,A8,B8,((2.0,2.35),(1.2,1.55),(-.3,-.05),(-.95,-.6),(-1.65,-1.45)),e8,.9); arm(1.95,BR14,s_*.22,R,A14,B14,((1.0,1.2),(.2,.5),(-.55,-.35),(-1.25,-1.0)),e14,1.55)
    arm(0,-.95,s_*.38,R,A8,B8,((-.74,-.60),),t8,3.); arm(0,-.72,s_*.38,R,A14,B14,((-.46,-.32),),t14,3.)
myc0=F_('m0',(.30,.80,.86),coat=.4); ring=lambda m:data(np.vstack([(lambda a:np.column_stack([1.05*R*np.cos(a),1.05*R*np.sin(a),0*a+z]))(np.linspace(0,2*np.pi,40)) for z in (-.09,-.03,.03,.09)]),grid(4,40),m)
mg=glow('m1',(.25,1.,.95),1.6); ig=glow('ig',(1.,.85,.30),1.2); MY=[(inst(ring(myc0),(s_*.54,0,-.40),par=t8),inst(ring(mg),(s_*.54,0,-.40),s=1.02,par=t8)) for s_ in (-1,1)]; IG=[inst(ring(ig),(s_*.38,0,BR14+.42),par=e14) for s_ in (-1,1)]
sig=ball(glow('rna',(.35,1.,.95),1.2),2); RN=[(inst(sig),r.normal(0,1,3),r.uniform(),s_) for i in range(90) for s_ in ((-1,1)[i%2],)]; brk=ball(glow('brk',(1.,.30,.14),1.8),2); BK=[(inst(brk),r.normal(0,1,3),r.uniform(),k) for i in range(28) for k in (i%2,)]
def frame(f):
    br=ss(f,44,60); sw=ss(f,66,124); jn=ss(f,120,138); w=.05*math.sin(f*.06)
    put(e8,(X8,0,.9+w),(0,.05*math.sin(f*.04),0)); put(e14,(X14,0,.9-w),(0,.05*math.sin(f*.04+2),0)); gap=.30*br*(1-jn)
    for e,xa,xb,ba,bb,sg in ((t8,X8,X14,BR8,BR14,1),(t14,X14,X8,BR14,BR8,-1)):
        z0=.9+(w if sg>0 else -w)+ba; z1=.9+(-w if sg>0 else w)+bb; put(e,(xa+(xb-xa)*sw,-.9*math.sin(np.pi*sw)*sg-.0,z0+(z1-z0)*sw-gap-.75*math.sin(np.pi*sw)*(1 if sg>0 else .25)),(0,.5*math.sin(np.pi*sw)*sg+.05*math.sin(f*.04+(0 if sw<.5 else 2)*1.),0))
    on=ss(f,140,158); pu=1+.03*math.sin(f*.3)*on
    for a,b in MY: b.scale=(1.03*pu,1.03*pu,1.02*pu); b.hide_render=on<.5; a.hide_render=on>=.5
    for o in IG: q=1+.025*math.sin(f*.22); o.scale=(q,q,1)
    for o,d,u,s_ in RN: k=((f-142)/60.-u); k=k%1 if k>0 else -1; d_=d/np.linalg.norm(d); put(o,A_([X14+s_*.54,-.3,.9+BR14-.40])+d_*A_([1.,.5,1.])*(.35+2.4*k)+A_([0,-.3,0]),s=.055*min(1,8*max(k,0),5*(1-k))+1e-3,hide=k<0)
    for o,d,u,k in BK: q=ss(f,42+6*u,66+10*u); d_=d/np.linalg.norm(d); c=A_([X8,-.3,.9+BR8]) if k==0 else A_([X14,-.3,.9+BR14]); put(o,c+d_*A_([1,.4,.7])*(.2+.75*q),s=.05*math.sin(np.pi*min(1,q)) +1e-3,hide=q<=0 or q>=1)
