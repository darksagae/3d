# muscle cell surface. 0-45 sugar waits outside; insulin lands on its receptors, the signal runs inward, bubbles bring GLUT4 up, sugar flows in (0-200). MODE=resist: insulin lands, the signal is weak, one bubble only (0-160)
exec(open(HERE+'/lib.py').read()); RS=os.environ.get('MODE')=='resist'; r=R3(6); ZM=.9
M_=Mem(x=(-4.6,4.7),y=(-1.3,3.2),h=.17,r=.088,col=(.80,.44,.36)); e0=empty((0,0,ZM)); [setattr(o,'parent',e0) for o,*_ in M_.o]
def st(x,z,d): c=mix((.62,.20,.18),(.84,.42,.36),.5+.5*np.sin(x*4.2+.25*nz(np.column_stack([x,z]),1.2,2))); c=paint(c,np.abs(((x*4.2/(2*np.pi)+.25)%1)-.5)<.035,(.34,.08,.08)); return paint(c,np.abs(np.sin(z*3.6+.15*np.sin(x)))<.07,(.40,.10,.10))
section((-6,6),lambda x,y:0*x-1.9+.05*np.sin(x),-9.,st,y=1.6,nx=560,nz_=340,back=4.,topcol=(.62,.24,.20))
ra,rb_=F_('ira',(.36,.30,.66),coat=.35),F_('irb',(.54,.46,.80),coat=.35); RC=[]
for x in (-.55,2.45):
    for s_ in (-1,1): inst(beads(A_([[s_*.14,0,1.02],[s_*.36,0,1.22],[s_*.52,0,.98],[s_*.40,0,.70],[s_*.24,0,.42],[s_*.20,0,.10],[s_*.20,0,-.22],[s_*.22,0,-.52],[s_*.34,0,-.78],[s_*.24,0,-1.02]]),[.17,.19,.18,.18,.17,.13,.12,.14,.20,.19],ra if s_<0 else rb_),(x,-1.05,ZM))
    RC.append(x)
im=insd(.13); IN=[(inst(im),A_([x+.2*k,-1.6-.2*k,6.6+k*.8]),A_([x,-1.12,ZM+1.36]),14*i) for i,x in enumerate(RC) for k in (0,)]+[(inst(im),A_([r.uniform(-3,3),r.uniform(-1.5,.5),6.3+r.uniform(0,2)]),A_([r.uniform(-2.8,2.8),r.uniform(-1.2,.6),r.uniform(3.2,5.)]),r.uniform(0,20)) for _ in range(12 if RS else 5)]
gg=F_('gt4',(.20,.56,.44),coat=.35); gd=beads([[s_*x,y,z] for s_ in (-1,1) for x,y,z in ((.17,0,.24),(.21,-.05,0),(.17,0,-.24),(.12,.16,.1))],[.13,.14,.13,.12]*2,gg)
SL_=[-2.75,-2.15,-1.5,.35,.95,1.6]; ve=see('ves',(.90,.62,.50),.34,rough=.25,coat=.4); vb=ball(ve,4,(.62,.62,.62),b=.02); V=[]
for i,(x,z) in enumerate(((-2.35,-2.1),(1.25,-2.4),(-.9,-3.1),(.4,-1.45),(2.5,-3.0),(-2.6,-3.9))): V.append((inst(vb),A_([x,-1.0,z]),[inst(gd) for _ in range(2)],i))
UP=[3] if RS else [0,1,3]; SLOT={0:(0,1),1:(4,5),3:(2,3)}; T0={0:92,1:104,3:(104 if RS else 84)}
sg=ball(glow('sig',(1.,.72,.20),1.6),2,(.07,)*3); SG=[(inst(sg),i%2,r.uniform(),r.normal(0,1,3)) for i in range(34)]
gm=glucd(.058); GO=[(inst(gm),A_([r.uniform(-3.,3.),r.uniform(-1.6,1.2),r.uniform(2.35,5.6)]),r.uniform(0,6,3)) for _ in range(84)]; GF=[(inst(gm),i,r.uniform(),r.normal(0,1,3)) for i in range(6) for _ in range(9)]; GI=[(inst(gm),A_([r.uniform(-2.9,2.9),r.uniform(-1.6,-1.2),r.uniform(-4.6,-1.2)]),r.uniform(0,6,3),u) for u in np.linspace(0,1,34)]
view=std((.7,-12.8,2.4),(.05,0,.55),fs=2.8); OPEN=lambda i:next((T0[v]+30 for v in UP if i in SLOT[v]),9e9)
def frame(f):
    for o,a,b,d in IN: u=ss(f,28+d,60+d); put(o,a*(1-u)+b*u+.10*np.sin(f*.08+a)*(1 if b[2]>2.9 else 1-u),(f*.05*(1-u)+a[0],0,0))
    n=.35 if RS else 1.
    for q,(o,i,u,v) in enumerate(SG): k=(f/36.+u)%1; b=f-36*k; on=b>62+i*14 and q<n*34 and (RS or b<150); s_=A_([RC[i],-1.35,ZM-1.1]); put(o,s_+A_([(1.5*v[0]*.7-.35*(1 if i else -1))*k,-.05,(-2.3*k if not RS else -1.0*k)+.12*v[2]]),s=(1-ss(k,.75,1))+1e-3,hide=not on)
    for o,p,T,i in V:
        up=i in UP; w=.06*math.sin(f*.07+i*2); 
        if up:
            t0=T0[i]; u=ss(f,t0,t0+26); m=ss(f,t0+24,t0+38); a,b=SLOT[i]; c=A_([(SL_[a]+SL_[b])/2,-1.0,ZM-.80]); q=p*(1-u)+c*u+A_([0,0,w*(1-u)]); q[2]+=.55*m; o.scale=(1+.5*m,1+.2*m,max(.02,1-m)); o.location=q; o.hide_render=m>.97
            for j,(g,s_) in enumerate(zip(T,(a,b))): v=A_([(-1)**(j+1)*.42,-.40,.22]); tg=A_([SL_[s_],-1.22,ZM-.17]); put(g,(q+v)*(1-m)+tg*m,(0,(1-m)*(-1)**(j+1)*1.0,0))
        else:
            q=p+A_([w*.6,0,w]); put(o,q)
            for j,g in enumerate(T): put(g,q+A_([(-1)**(j+1)*.42,-.40,.22]),(0,(-1)**(j+1)*1.0,0))
    lv=1-(.72 if not RS else .06)*ss(f,130,200)
    for i,(o,p,ph) in enumerate(GO): put(o,p+.16*np.sin(f*.06+ph),ph+f*.03,s=max(1e-3,min(1,lv*len(GO)-i)))
    for o,i,u,v in GF: k=(f/42.+u)%1; b=f-42*k; put(o,(SL_[i]+.55*v[0]*max(0,abs(k-.45)-.12),-1.30-.05*v[1]*0,ZM+1.5-3.5*k),v+f*.04,s=min(1,k*8+.01)*(1-ss(k,.9,1))+1e-3,hide=not b>OPEN(i))
    for o,p,ph,u in GI: z=ss(f,142+50*u,158+50*u)*(1 if not RS or u<.12 else 0); put(o,p+.12*np.sin(f*.06+ph),ph+f*.02,s=z+1e-3,hide=z<=0)
