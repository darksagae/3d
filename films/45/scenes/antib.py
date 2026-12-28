# the blood of a newborn: antibodies of the mother settle on the red cells. 0-60. A macrophage of the spleen eats them and yellow bilirubin comes out. 55-170
exec(open(HERE+'/lib2.py').read()); r=R3(5); view=std((.3,-13.6,1.5),(0,0,-.35),fs=2.8); wall((.30,.09,.09)); ab=igg(.26); rc=rbcd(.92); IGm(); RC=[]; S_=_Xr*.92
for i,(p,t0) in enumerate((((-2.1,-.6,3.3),62),((.5,-.6,2.4),84),((2.5,-.6,3.5),106),((-.9,.8,4.6),999),((2.2,.9,1.2),999),((-3.1,.6,.9),999))):
    e=empty(); inst(rc,par=e); q=S_[r.choice(len(S_),26,replace=False)]; no=q/np.linalg.norm(q,axis=1)[:,None]; L=[]
    for a,n in zip(q,no): o=inst(ab,par=e); aim(o,-n); L.append((o,a,n,r.uniform()))
    RC.append((e,A_(p),t0,L,r.uniform(0,6,3)))
FR=[(inst(ab),A_([r.uniform(-4,4),r.uniform(-1.2,.5),r.uniform(-.4,5.2)]),r.uniform(0,6,3)) for _ in range(34)]
mc=macrophage(1.75,3); ph=see('phag',(.66,.44,.62),.35); PH=[inst(ball(ph,4)) for _ in range(3)]; by=bilir(.40); BY=[(inst(by),r.uniform(),r.uniform(-1.3,1.3),r.uniform(0,6)) for _ in range(46)]; hb=ball(F_('hbx',(.66,.07,.06),coat=.4),2); HB=[(inst(hb),i%3,fib(16)[i//3]*r.uniform(.3,1)) for i in range(48)]; CE=A_([0,-.35,-2.45])
def frame(f):
    w=f*.05; mc.at(CE,(0,.05*math.sin(w),0)); mc.deform(lambda V:V*(1+.035*np.sin(V[:,[0]]*2+w*2)))
    SL=[A_([-.95,-1.35,-2.9]),A_([.75,-1.35,-3.1]),A_([.25,-1.35,-1.75])]
    for i,(e,p,t0,L,rt) in enumerate(RC):
        k=ss(f,t0-26,t0) if t0<900 else 0; g=ss(f,t0,t0+18) if t0<900 else 0; q=p+.12*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]); m=CE+A_([(-1.2,.2,1.3)[i%3],-.75,1.75]); pos=q*(1-k)+m*k
        if t0<900: pos=pos*(1-g)+SL[i]*g; dg=ss(f,t0+20,t0+38); put(PH[i],SL[i],s=.62*g+1e-3,hide=g<.01); put(e,pos,rt*.35+A_([.3*math.sin(w),w*.5,0]),s=(1-.52*g)*(1-dg)+1e-3,hide=dg>.98)
        else: put(e,pos,rt*.35+A_([.3*math.sin(w),w*.5,0]))
        for o,a,n,u in L: s=ss(f,4+44*u,22+44*u); o.location=tuple(a+n*(.24+2.4*(1-s))); o.scale=(s*.9+1e-3,)*3
    for o,i,d in HB: t0=RC[i][2]; a=ss(f,t0+20,t0+36); b=ss(f,t0+40,t0+66); put(o,SL[i]+d*.46*A_([1,.5,1])+A_([0,-.1,0]),s=.09*a*(1-b)+1e-3,hide=a<=0 or b>=1)
    for o,p,rt in FR: put(o,p+.2*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]),rt+A_([0,w,0]),s=1)
    for i,(o,u,x,a) in enumerate(BY): t0=RC[i%3][2]+44+20*u; k=(f-t0)/52.; put(o,bez(SL[i%3],SL[i%3]+A_([1.2*x,-.3,.6]),A_([2.9*x,-1.2,-4.9+.8*u]) if i%2 else A_([3.6*np.sign(x),-1.1,-1.+2*u]),sm(min(max(k,0),1))),(0,a+f*.04,0),s=min(1,max(0,5*k))+1e-3,hide=k<=0)
