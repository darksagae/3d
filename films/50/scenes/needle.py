# skin of the belly cut open: insulin under the skin. 5-45 the needle goes straight in; 45-90 the insulin pool forms in the fat, in groups of six; 95-120 needle out; 110-239 the groups come apart, single molecules enter the capillary
exec(open(HERE+'/lib.py').read()); r=R3(16); ZT=3.35
def tx(x,z,d):
    n=nz(np.column_stack([x,z]),4,3); c=np.tile(A_([.93,.68,.58]),(len(x),1))*(1+.05*n)[:,None]; c=paint(c,(np.sin(z*8+.9*np.sin(x*1.6)+.6*n)>.7)*.5,(.99,.83,.74)); b=ZT-.34+.07*np.sin(x*6.5); c=paint(c,z>b,(.62,.36,.27)); c=paint(c,z>b+.16,(.76,.52,.40)); c=paint(c,z>ZT-.06,(.90,.76,.62))
    fz=1.55+.16*np.sin(x*2.1); g=.62; gx=x+.12*nz(np.column_stack([x,z]),1.6,8); gz=z+.12*nz(np.column_stack([x,z]),1.6,9); row=np.round(gz/(g*.86)); cx=(np.round(gx/g-.5*(row%2))+.5*(row%2))*g; e=np.hypot(gx-cx,(gz-row*g*.86)); ft=mix((1.,.86,.42),(.96,.74,.34),np.clip(e/.36,0,1)); ft=paint(ft,e>.315,(.93,.62,.42)); c=np.where((z<fz)[:,None],ft,c); mz=-3.6+.10*np.sin(x*1.3); mu=mix((.62,.17,.14),(.80,.34,.28),.5+.5*np.sin(z*11+1.2*np.sin(x*.9))); c=np.where((z<mz)[:,None],mu,c); return paint(c,np.abs(z-mz)<.06,(.95,.86,.80))
section((-5.5,5.5),lambda x,y:0*x+ZT+.03*np.sin(x*2.2+y),-8.2,tx,y=-.9,nx=760,nz_=620,back=3.6,topcol=(.62,.38,.27))
cx_=np.linspace(-6,6,220); cz_=lambda x:-1.75+.28*np.sin(np.asarray(x)*.95+.6); vm=F_('vsn',(.72,.10,.08),coat=.4); wl=see('vwn',(.96,.55,.45),.34,coat=.4); inst(tubedr(np.column_stack([cx_,0*cx_-.98,cz_(cx_)]),.36,wl,18)); me=rbcd(.24); RB=[(inst(me),i/16.,r.uniform(0,6,3),r.normal(0,1,3)) for i in range(16)]
nl=F_('ndl',(.66,.67,.70),rough=.25,bump=.02,coat=.5); nl.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.9; ND=empty(); z=np.linspace(0,8.5,40); inst(tubedr(np.column_stack([0*z,0*z,z]),np.r_[.012,.05,.085,np.full(37,.095)],nl,16),par=ND); inst(tubedr(np.column_stack([0*z[:12],0*z[:12],np.linspace(4.1,5.6,12)]),np.r_[.12,.34,np.full(10,.40)],F_('hub',(.25,.50,.80),rough=.3,coat=.5),24),par=ND)
im=beads(A_([[0,0,0],[.9,.1,.2],[-.8,0,.4],[.2,.2,-.9],[.1,-.3,.9]])*.075,.062,glow('insn',(.90,.26,.015),.10),l=2); DP=A_([0,-1.32,.05]); H=[]
for i in range(400):
    v=r.normal(0,1,3); v/=np.linalg.norm(v); p=DP+v*A_([1.42,.22,.98])*r.uniform()**.4
    if len(H)<16 and all(np.hypot(p[0]-q[0],p[2]-q[2])>.50 for q,_ in H): H.append((p,r.uniform(0,6)))
MO=[]
for h,(p,a) in enumerate(H):
    for j in range(6): b=a+j*np.pi/3; MO.append((inst(im),h,j,A_([.155*math.cos(b),-.04*(j%2),.155*math.sin(b)]),r.uniform(),r.normal(0,1,3)))
pool=see('pol',(.70,.85,.98),.20,rough=.1,coat=.8); PO=inst(ball(pool,5,(1.72,.34,1.24),b=.05,fr=2.5,seed=3),DP)
view=std((.5,-13.0,1.6),(.0,0,.35),fs=2.8)
def frame(f):
    tip=ZT+2.0-(ZT+2.0-.35)*ss(f,5,42)+(ZT+4.2)*ss(f,96,122); put(ND,(0,-1.18,tip),hide=False); hide(ND,f>121)
    for o,u,rt,v in RB: x=((u+f/170.)%1)*12-6; put(o,(x,-1.0+.05*v[1],float(cz_(x))+.05*np.clip(v[2],-1,1)),rt+f*.04)
    g=ss(f,40,66); put(PO,s=max(1e-3,g*(1-.75*ss(f,125,235))),hide=g<=0)
    for o,h,j,d,u,v in MO:
        t=46+h/len(H)*36; q=ss(f,t,t+12); c=DP+A_([0,.05,.28])*(1-q)+(H[h][0]-DP)*q; p=c+d*q; tb=112+90*((h*.618)%1)+3*j; k=(f-tb)/58.
        if k>0:
            ex=A_([p[0]*.6+.5*v[0],-1.40,0]); ex[2]=float(cz_(ex[0])); w=ss(k,0,.55); y=ss(k,.55,.68); p=(p+d*1.4*ss(k,0,.2))*(1-w)+(ex+A_([0,-.05,.42]))*w; p=p*(1-y)+(ex+A_([0,.10,.08*np.clip(v[2],-1.5,1.5)]))*y; dx=max(0,k-.66)*4.2; p[0]+=dx; p[2]+=float(cz_(p[0]))-float(cz_(p[0]-dx)) if dx>0 else 0
        put(o,p+.015*np.sin(f*.12+v*3),v*.6+f*.02*(k>0),s=max(q,.02)*(1-ss(k,1.0,1.15)),hide=f<t or k>1.14)
