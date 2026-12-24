# between kidney tubules: oxygen falls, the interstitial cells feel it and make erythropoietin (0-160). MODE=ckd: scarred, silent cells; erythropoietin comes with the blood after an injection
exec(open(HERE+'/lib.py').read()); CK=os.environ.get('MODE')=='ckd'; r=R3(9); ZV=.35; RS=.80
TV=Tube(x=(-6.4,6.4),y=-.1,z=ZV,wall=.07,m=F_('si',(.78,.32,.30),bump=.3,nscale=4),m2=F_('so',(.84,.54,.46),bump=.3,nscale=4),n=8,Rc=.32,seed=3,sp=1.6,q=.85); closeloop(TV); tv=vmat('tub',rough=.45,bump=.25,ns=6,coat=.2)
def tubule(x,z,R,ri,nc,sd,col=(.80,.50,.44)):   # tubule cut across: ring of cuboidal cells with round nuclei and a brush border
    na,nr=300,40; a=np.linspace(0,2*np.pi,na); u=np.linspace(0,1,nr); A,U=np.meshgrid(a,u,indexing='ij'); w=1+.05*np.sin(3*A+sd)+.03*np.sin(5*A+2*sd); cell=(A/(2*np.pi)*nc)%1; bul=-.05*np.abs(cell-.5)*2; Rr=(ri+(R-ri)*U+bul*(1-U)*2)*w; V=np.stack([x+Rr*np.cos(A),0*A-.35-.10*np.sin(np.pi*U)*np.sin(np.pi*cell)**.5,z+Rr*np.sin(A)],-1).reshape(-1,3)
    c=np.tile(A_(col),(na*nr,1))*(1+.05*nz(V[:,[0,2]],5,sd))[:,None]; cl,uu=cell.ravel(),U.ravel(); c=paint(c,(np.abs(cl-.5)>.47),(.58,.28,.27)); c=paint(c,uu>.955,(.90,.72,.60)); c=paint(c,uu<.10,(.95,.76,.66)); c=paint(c,(((cl-.5)*2*np.pi*R/nc*.85/.15)**2+((uu-.60)*(R-ri)/.15)**2<1),(.38,.15,.36)); cmesh('tb',V,grid(na,nr),np.clip(c,0,1),tv)
    for rr,cc in ((ri,(.86,.56,.48)),(R,(.80,.56,.46))): Y=np.linspace(-.35,3.5,8); Ag,Yg=np.meshgrid(a,Y,indexing='ij'); q=rr*(1+.05*np.sin(3*Ag+sd)+.03*np.sin(5*Ag+2*sd)); V=np.stack([x+q*np.cos(Ag),Yg,z+q*np.sin(Ag)],-1).reshape(-1,3); cmesh('tw',V,grid(na,8),np.tile(A_(cc)*.9,(len(V),1)),tv)
for x,z,R,ri,nc,sd in ((-1.75,3.65,1.38,.62,11,1),(1.45,3.95,1.45,.70,12,2),(-3.0,-3.15,1.5,.72,12,3),(.25,-3.05,1.36,.60,11,4),(3.3,-3.1,1.45,.7,12,5),(-3.6,6.2,1.4,.6,11,6),(-.2,6.3,1.35,.65,11,7),(3.3,6.6,1.4,.6,11,8),(-1.6,-5.7,1.4,.6,11,9),(1.9,-5.7,1.4,.6,11,10)): tubule(x,z,R,ri,nc,sd)
collagen(150 if CK else 26,(-7,7),(1.1,3.2),(-2.0,2.7),4,col=(.86,.70,.60))
if CK: AV=lambda c:(np.abs(c[:,2]-ZV)<RS+.12).any(); collagen(60,(-7,7),(-.30,.2),(1.45,2.25),7,avoid=AV,r=(.02,.05)); collagen(60,(-7,7),(-.30,.2),(-1.55,-.95),8,avoid=AV,r=(.02,.05))
fm=F_('fib',(.52,.56,.50) if CK else (.22,.60,.58),bump=.35,nscale=5,coat=.2); fn_=F_('fnu',(.36,.15,.40),bump=.3); FC=[(-1.0,1.78),(1.9,1.80),(-2.6,-1.05),(.9,-1.0)]; AMS=.72 if CK else 1.
for i,(x,z) in enumerate(FC):
    q=R3(i+3); inst(ball(fm,4,(.62*AMS,.30,.24*AMS),b=.10,seed=i),(x,-.38,z),(0,q.uniform(-.2,.2),0)); inst(ball(fn_,3,(.24*AMS,.12,.13*AMS)),(x,-.62,z))
    for sg in (-1,1):
        for dz in (-.22,.18): u=np.linspace(0,1,26); L_=q.uniform(1.0,1.5)*AMS; inst(tubedr(np.column_stack([x+sg*(.35*AMS+u*L_),-.36+.1*u,z+dz*u*1.2+.06*np.sin(u*7+i)]),.13*(1-u)**1.2+.02,fm,8))
fg=glow('fg',(.98,.66,.16),0.) if False else None
o2=O2(.075); OX=[(inst(o2),r.uniform(-4.5,4.5),r.uniform(-1.2,-.4),r.choice([-1,1]),r.uniform(),r.uniform(0,6,3)) for _ in range(80)]
ep=[blob(glow('epo',(.98,.64,.14),.25),8,.15,3+i,.6,2) for i in range(3)]; EP=[(inst(ep[i%3],s=1e-3),i%4,r.uniform(),r.normal(0,1,3)) for i in range(72)]; EI=[(inst(ep[i%3],s=1e-3),r.uniform(),r.uniform(-1,1),r.uniform(-1,0),r.uniform(0,6,3)) for i in range(46)]
view=std((.7,-11.8,1.7),(.05,0,.55),fs=1.4)
def frame(f):
    TV.set(lambda x:RS+0*x,f,T=20,v=1.); low=1. if CK else ss(f,6,56)
    if CK:
        for j,(o,*_a) in enumerate(TV.c):
            if j//round(TV.per/TV.sp)>=4: o.hide_render=True
    for i,(o,x,y,sg,u,ph) in enumerate(OX):   # oxygen leaves the vessel and spreads into the tissue; fewer and fewer leave
        lap=(f/55.+u); h=lap%1; born=(math.floor(lap)-u)*55; k=1-.86*(1. if CK else ss(born,0,44)); put(o,(x+.5*h+.15*math.sin(5*h+ph[0]),y,ZV+sg*(.25+2.1*h)+.12*math.sin(4*h+ph[1])),ph+f*.05,s=math.sin(np.pi*h)**.4+1e-3,hide=(i%20)/20.>=k)
    for i,(o,c,u,v) in enumerate(EP):
        t0=52+u*46; d=f-t0; h=(d/58.)
        if CK or d<0: put(o,hide=True); continue
        lap=math.floor(h); h=h%1; x,z=FC[c]; sg=1 if z>ZV else -1; a=A_([x+.3*v[0],-.66,z]); b=A_([x+.5+.4*v[0],-.70,ZV+.35*v[1]]); g=min(1,h/.45); g=g*g*(3-2*g); p=a*(1-g)+b*g+A_([max(0,h-.40)*7.2,-.05*math.sin(np.pi*g),0]); put(o,p,v+f*.04,s=.50*min(1,h*7)*min(1,(1-h)*9)+1e-3,hide=False)
    for o,u,a,b,ph in EI:
        x=-7.4+((f-24)*.080-u*5.0); put(o,(x,-.55+.35*b,ZV+.52*a),ph+f*.05,s=.52,hide=(not CK) or x<-6.6 or x>6.6)
