# MODE=nk: a natural killer cell checks flags on lining cells and kills the one without. MODE=ctl: a killer T cell meets a virus-filled cell. 0..220
exec(open(HERE+'/lib.py').read()); NK=os.environ.get('MODE','ctl')=='nk'; r=R3(6); tm_=F_('tgm',(.90,.60,.50),bump=.3); tc=F_('tgc',(.97,.77,.68),rough=.6,bump=.25,coat=.05); km=(.80,.58,.40) if NK else (.72,.44,.48)
Rk=.95 if NK else 1.12; K=lymphocyte(Rk,5 if NK else 8,col=km); vi_=ball(F_('vir',(.96,.68,.10),bump=.5,nscale=9,coat=.3),2,b=.06,fr=9)
TG=[(-2.15,-1.55,.98),(0.,-1.75,.98),(2.15,-1.55,.98)] if NK else [(0.,-1.75,1.42)]; SICK=1 if NK else 0; T=[]
for i,(x,z,R) in enumerate(TG):
    c=Cell(R,20+i,mem=tm_,cyt=tc,nuc=((0,-.22,.36,.33,.2),),gran=((F_('mit',(.60,.22,.18)),12,.04,.055),),rough=.05); c.at((x,0,z)); fl=[]
    for k in range(11):
        a=np.pi*(k+.5)/11 if k<9 else -np.pi*(k-8)/3.; a+= .0
        if i==SICK and NK: continue
        o=flag(1,(.98,.70,.10) if not NK else (.95,.84,.45),c.e); d=A_([math.cos(a),0,math.sin(a)]); o.location=tuple(d*R*1.0+A_([0,-.33*R,0])*.9); o.rotation_euler=(0,np.pi/2-a,0); fl.append(o)
    vs_=[]
    if i==SICK: 
        for x_,z_ in pack(16 if NK else 30,lambda u,w:u*u+w*w<(R*.84)**2 and (u)**2+(w+.22*R)**2>(R*.44)**2,(-R,R),(-R,R),.20,4): vs_.append((inst(vi_,(x_,-.40*R,z_),s=.068,par=c.e),A_([x_,-.40*R,z_])))
    T.append((c,A_([x,0,z]),R,fl,vs_))
# behind: more of the lining and fibres
for x,z in ((-1.2,-3.9),(1.2,-3.8),(-3.3,-3.6),(3.3,-3.7),(0,-5.6),(-2.3,-5.5),(2.3,-5.6)): Cell(.98,int(abs(x*7+z*3))+3,mem=tm_,cyt=tc,nuc=((0,-.1,.36,.33,.2),),rough=.05,l=4).at((x,.7,z))
collagen(50,(-8,8),(2.2,5),(-6.6,6.6),4)
gm=ball(glow('gzm',(.98,.30,.34),.7),2); GR=[(inst(ball(F_('grl',(.76,.22,.40),coat=.4),2),par=K.e),A_([Rk*.86*math.cos(a),-.40*Rk,Rk*.86*math.sin(a)]),r.uniform(),j) for j,a in enumerate(np.linspace(.2,2*np.pi,16)[:15])]; GZ=[(inst(gm),r.uniform(),r.normal(0,1,3)) for _ in range(40)]
pf=F_('prf',(.40,.78,.60),coat=.4); PF=[(inst(tubed(np.column_stack([.13*np.cos(np.linspace(0,2*np.pi,20)),.13*np.sin(np.linspace(0,2*np.pi,20)),0*np.linspace(0,1,20)]),.045,pf,7)),x) for x in (-.42,-.14,.14,.42)]
tr_=beads([[-.05,0,-.05],[.05,0,-.05],[-.06,0,.10],[.06,0,.10],[-.05,0,.24],[.05,0,.24]],[.05,.05,.065,.065,.065,.065],F_('tcr',(.92,.70,.22) if not NK else (.66,.80,.36),bump=.2,coat=.35),l=2)
for k in range(13): a=2*np.pi*k/13+.1; o=inst(tr_,A_([math.cos(a),0,math.sin(a)])*Rk+A_([0,-.33*Rk,0]),(0,np.pi/2-a,0),1.,par=K.e)
BLB=[(inst(ball(tc if k%2 else tm_,3,b=.05,seed=k)),k*2*np.pi/15+.2*(k%3),.10+.10*r.uniform()) for k in range(15)]; NF=[(inst(ball(F_('nu'),3,b=.08,seed=k)),A_(p)) for k,p in enumerate(((.0,.12),(.22,-.02),(-.20,.04),(.10,-.22),(-.12,-.20)))]
S0,TT=T[SICK][1],T[SICK][2]; ZK=S0[2]+TT+Rk+.36; view=std((.5,-13.0,1.4),(0,0,-.35))
def kpos(f):
    if NK:
        a=A_([-3.6,0,4.8]); b=A_([-1.95,-.05,T[0][1][2]+.98+Rk+.42]); m=A_([-1.0,-.05,1.55]); c=A_([0,-.05,ZK]); d=A_([3.3,-.2,3.5]); u=ss(f,0,32); v=ss(f,56,88); w=ss(f,176,220); p=a*(1-u)+b*u; p=p*(1-v)+c*v+A_([0,0,.55])*math.sin(np.pi*v); return p*(1-w)+d*w
    a=A_([-3.2,0,5.0]); c=A_([0,-.05,ZK]); d=A_([2.9,-.2,3.7]); u=ss(f,0,46); w=ss(f,168,215); return (a*(1-u)+c*u)*(1-w)+d*w
t_l,t_g,t_d=(92,112,140) if NK else (52,78,116)     # lock, granules out, death
def frame(f):
    p=kpos(f); w=ss(f,t_l,t_l+16)*(1-ss(f,168,186)); q=math.sin(f*.05); K.at(p+A_([.04*q,0,.03*math.cos(f*.06)*(1-w)-.10*w]),(0,.10*q*(1-w),0))
    K.deform(lambda V:V*A_([1+.10*w,1,1])*np.column_stack([np.ones(len(V)),np.ones(len(V)),1-.16*w*(V[:,2]<0)]))
    for o,g0,u,j in GR:
        k=ss(f,t_l+4+8*u,t_g+4*u); a0=math.atan2(g0[2],g0[0]); a1=-np.pi/2+(j-7)*.075; a1=a1+(2*np.pi if a1<a0-np.pi else 0); a1=a1 if abs(a1-a0)<=np.pi else a1-2*np.pi; aa=a0+(a1-a0)*k; R_=Rk*(.84-.08*(j%2)*k); out=ss(f,t_g+j*2.2,t_g+10+j*2.2)*(j<11); re=ss(f,190,220); put(o,(R_*math.cos(aa),-.40*Rk,R_*math.sin(aa)*(1-.16*w)-.12*out),s=.075*(1-out)+.002)
    d=ss(f,t_d,t_d+44); c,p0,R,fl,VV=T[SICK]; top=S0[2]+TT
    for o,u,v in GZ:
        g=(f-t_g-6-40*u)/26.; k=min(max(g,0),1); tgt=S0+A_([v[0]*.30,-.46*TT,.10+v[2]*.25])*A_([TT,1,TT]); st=A_([(.45*math.tanh(v[1])),-.42*Rk,top+.26]); put(o,st*(1-k)+tgt*k,s=.034*min(1,6*k)*(1-ss(f,t_d+20,t_d+50))+1e-4,hide=g<=0)
    for i,(o,x) in enumerate(PF): k=ss(f,t_g+2+3*i,t_g+14+3*i); put(o,(x*TT*.9,-.37*TT,top-.02-.30*x*x+.10*(1-k)),(0,x*.8,0),s=k*(1-ss(f,t_d+6,t_d+24))+1e-4,hide=k<=0 or f>t_d+24)
    sh=1-.30*d
    def fn(V): n=V/np.linalg.norm(V,axis=1)[:,None]; return V*sh*(1+.13*d*np.sin(n[:,0]*9+2)*np.sin(n[:,2]*8+1))[:,None]
    c.deform(fn); co=ss(f,t_d+4,t_d+30)
    for o,q_ in c.nuc: ctr=q_.mean(0); setv(o,(q_-ctr)*max(1-co*1.0,.01)*sh+ctr*sh); o.hide_render=co>.96
    for (o,s2) in NF: k=co; e=ss(f,t_d+30,t_d+80); put(o,S0+A_([s2[0]*(1.0+1.2*e),-.42*TT*sh-.05,-.22*TT+s2[1]*(1.0+1.2*e)])*A_([TT,1,1]) ,s=.13*TT*k+1e-4,hide=k<=.02)
    for o in fl: o.scale=(max(1-d,.01),)*3; o.hide_render=d>.97
    for o,b in VV: o.location=tuple(b*sh); o.scale=(.068*max(1-1.0*d,.02),)*3; o.hide_render=d>.97
    for i,(o,a,s2) in enumerate(BLB): k=ss(f,t_d+6+i*1.5,t_d+34+i*1.5); go=ss(f,t_d+40+i,220+20); a_=a; dd=TT*sh*1.0+s2*.4+.75*go; put(o,S0+A_([dd*math.cos(a_),-.30-.1*(i%3),dd*math.sin(a_)*(1 if math.sin(a_)<.5 else .92)]),(i,i,0),s=s2*TT*k+1e-4,hide=k<=.02)
    for i,(c2,p2,R2,f2,_) in enumerate(T):
        if i!=SICK: c2.at(p2+A_([.02*math.sin(f*.05+i),0,.03*math.sin(f*.06+i)]))
