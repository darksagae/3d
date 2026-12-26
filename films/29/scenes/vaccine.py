# the upper arm cut open: skin, fat, muscle. A needle leaves antigen in the muscle; dendritic cells pick it up and leave by a lymph vessel. 0..240
exec(open(HERE+'/lib.py').read()); r=R3(5); ZF=3.55; Y0=-1.3; DF=1.95
zt=lambda x,y:ZF+.10*np.cos(x*.35)+.018*np.sin(x*9+2*np.sin(y*3))*np.sin(y*8)
def fat(x,z):   # rounded fat lobules
    q=R3(9); P=np.column_stack([q.uniform(-5.6,5.6,170),q.uniform(1.3,3.1,170)]); d,i=cKDTree(P).query(np.column_stack([x,z]),k=2); return d[:,1]-d[:,0]
def col(x,z,d):
    n=nz(np.column_stack([x,z]),3,3); n2=nz(np.column_stack([x*1.,z*6]),2.2,4); c=np.tile(A_([.70,.20,.17]),(len(x),1)); w=z+.10*np.sin(x*.8)+.06*np.sin(x*2.1); L=(w*2.6)%1; k=np.floor(w*2.6)
    c=c*(1+.10*n2[:,None]+.07*np.sin(k*2.4)[:,None]); c=paint(c,(np.abs(L-.5)>.455),(.92,.70,.60)); c=paint(c,(np.sin(x*42+3*np.sin(k*1.7))>.55)*(np.abs(L-.5)<.44)*.28,(.92,.42,.34)); c=paint(c,(np.sin(w*62)>.75)*.30,(.50,.10,.10))
    c=paint(c,d<DF+.12,(.95,.84,.74)); D=d+.05*n; c=paint(c,D<DF,(.97,.80,.42)); c=paint(c,(D<DF)*(D>.72)*(fat(x,z)<.035),(.90,.62,.36)); c=paint(c,D<.72,(.90,.62,.52)); c=paint(c,(D<.72)*(np.sin(x*6+z*30+3*n)>.6)*.5,(.97,.78,.68)); e=.17+.05*np.sin(x*11); c=paint(c,d<e,(.36,.18,.11)); c=paint(c,(d<e)*(d>e-.035),(.22,.10,.07)); return paint(c,d<.035,(.60,.38,.27))
section((-5.4,5.6),zt,-6.2,col,topcol=(.40,.23,.15),nx=1000,nz_=620,ny=90,back=3.6)
ly=see('lyv',(.94,.90,.74),.30,rough=.3,coat=.5); u=np.linspace(0,1,70); LP=np.column_stack([1.55+u*3.6,Y0-.42+0*u,-2.55+.25*np.sin(u*5)+u*.5]); inst(tubedr(LP,.47+.05*np.sin(u*14)**2,ly,20)); LP2=np.column_stack([1.62+.0*u,Y0-.10+0*u,-2.6-1.2*u]); inst(tubedr(np.column_stack([1.6-1.3*u,Y0-.42+.3*u,-2.55-.9*u**1.4]),.47*(1-u)**.8+.05,ly,14))
for z0,m_,R in ((-3.95,F_('vs',(.72,.07,.06),coat=.4),.13),(-4.35,F_('vb',(.24,.22,.52),coat=.4),.16)): X_=np.linspace(-5.4,5.6,60); inst(tubedr(np.column_stack([X_,0*X_+Y0,z0+.10*np.sin(X_*1.1)]),R,m_,12))
st=F_('steel',(.78,.80,.84),rough=.16,bump=.0,mottled=.0,coat=.6); st.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=1.; NX_=-.75; ND=empty(); an=np.linspace(0,2*np.pi,33); H=np.linspace(0,1,40); LN=6.2
tip=lambda a:.34*(1+np.sin(a))/2     # bevel: the opening faces the camera
V=np.stack([np.repeat(.075*np.cos(an)[None],40,0),np.repeat(.075*np.sin(an)[None],40,0),tip(-an)[None]*(1-H[:,None])+LN*H[:,None]],-1).reshape(-1,3); o=obj(V,grid(40,33),st); o.parent=ND; hubm=F_('hub',(.20,.44,.72),rough=.35,bump=0,mottled=0,coat=.5); inst(tubedr([[0,0,LN-.1],[0,0,LN+.3],[0,0,LN+.8]],[.12,.26,.30],hubm,20),par=ND)
ag=beads([[0,0,0],[.06,0,.05],[-.05,.03,.05],[0,0,.11]],[.055,.05,.05,.045],glow('ag',(.98,.36,.20),.25),l=2); AG=[(inst(ag),r.uniform(),A_([r.normal(0,.62),r.uniform(-.35,-.05),r.normal(0,.42)]),r.uniform(0,6,3),i%3) for i in range(130)]; J=A_([NX_,Y0,-.55])
drop=inst(ball(see('dep',(.86,.90,.96),.20,rough=.1,coat=.8),4,b=.06,fr=3))
DC=[dendritic(.46,5+i,arms=8,La=1.05) for i in range(3)]; S0=[A_([-3.9,Y0-.5,-1.9]),A_([3.9,Y0-.5,.2]),A_([-1.2,Y0-.55,-4.9])]; S1=[A_([-1.55,Y0-.5,-1.0]),A_([.55,Y0-.5,-.55]),A_([-.55,Y0-.55,-1.75])]; LV=[(206,250),(168,212),(188,232)]
view=std((.5,-13.0,1.3),(0,0,-.1))
def frame(f):
    a=2*np.pi*f/120; dn=ss(f,6,40)*(1-ss(f,108,140)); put(ND,(NX_,Y0-.03,4.6*(1-dn)-.55*dn-.0)); inj=ss(f,46,96); put(drop,J+A_([0,-.02,-.06]),s=A_([1.25,.30,.80])*(max(inj,.01))*(1-.0*ss(f,120,190)),hide=inj<.02 or f>=196); drop.scale=tuple(A_([1.25,.30,.80])*max(inj*(1-ss(f,110,190)),.004))
    pos=[]
    for i,c in enumerate(DC):
        k=ss(f,96+8*i,150+8*i); p=S0[i]*(1-k)+S1[i]*k; q=ss(f,LV[i][0]-14,LV[i][0]+18); e_=A_([1.75,Y0-.42,-2.5]); p=p*(1-q)+e_*q; g=ss(f,LV[i][0]+14,LV[i][0]+70); p=p+A_([3.4*g,0,.45*g+.16*math.sin(g*5)]); p=p+A_([0,0,.05*math.sin(a+i)]); c.at(p,(0,.35*math.sin(f*.035+i),0),sc=1-.18*q); pos.append((p,1-.18*q))
    for o,u,v,rt,i in AG:
        t0=48+44*u; k=ss(f,t0,t0+34); p=J+v*k*A_([1,.6,1])+A_([0,-.10,-.02]); t1=128+8*i+34*u; w=ss(f,t1,t1+22); c,s_=pos[i]; an_=u*40; ed=c+A_([math.cos(an_),0,math.sin(an_)])*.36*s_*(.35+.65*((u*7)%1))+A_([0,-.20,0]); put(o,p*(1-w)+ed*w,rt+f*.02,s=min(1,max(f-t0,0)/8)*(1-.35*w)+1e-4,hide=f<=t0)
