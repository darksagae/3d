# a line of three enzymes. First all work; then the middle one falls apart: what comes before piles up, what comes after runs out, and a side road makes something new. 0..240
exec(open(HERE+'/lib.py').read()); r=R3(8); view=std((.5,-14.6,1.8),(0,0,.1),fs=2.2); Z=(2.75,.05,-2.65); EX=[Enz((0,0,z),.80) for z in Z]
E3,E4=F_('ec',(.62,.50,.34),bump=.35,nscale=5,coat=.35),F_('ed',(.54,.42,.28),bump=.35,nscale=5,coat=.35); E5,E6=F_('ee',(.40,.58,.42),bump=.35,nscale=5,coat=.35),F_('ef',(.32,.50,.36),bump=.35,nscale=5,coat=.35)
for E,(a,b),s in ((EX[1],(E3,E4),21),(EX[2],(E5,E6),31)): E.l.data=jaw_(-1,a,s); E.r.data=jaw_(1,b,s+1)
sd=blob(F_('sid',(.56,.40,.58),bump=.3,coat=.3),12,.42,5,sp=.6,l=4); SD=inst(sd,(2.35,.25,-.75))
def mol(col,n,k): return beads([[.13*math.cos(a)*(1+.3*(i%2)),0,.13*math.sin(a)*(1+.3*(i%2))] for i,a in enumerate(np.arange(n)*2*np.pi/n)]+([[.30,0,.05]] if k else []),[.095]*n+([.085] if k else []),F_('mol%s'%(col,),col,bump=.08,coat=.5),l=2)
ME=[mol((.94,.68,.20),5,0),mol((.86,.24,.24),5,1),mol((.42,.36,.86),4,1),mol((.30,.74,.46),6,0),mol((.40,.22,.12),6,1)]; PER=34.; TR=74.
FL=[(n,[inst(m) for m in ME],None) for n in ()]; FL=[(n*.5,[inst(m) for m in ME],R3(n+50)) for n in range(-18,15)]
BIT=[(inst(ball(E3 if i%2 else E4,3,b=.15,seed=i%5)),r.normal(0,1,3),r.uniform(.16,.34),r.uniform(0,6,3)) for i in range(18)]
PIL=[(inst(ME[1]),r.uniform(0,2*np.pi),r.uniform()**.5,r.uniform(),r.uniform(0,6,3)) for _ in range(95)]; BR=[(inst(ME[4]),r.uniform(),r.uniform(-1,1,3)) for _ in range(34)]; POOL=[(inst(ME[k]),k,r.uniform(-1,1,3),r.uniform(),r.uniform(0,6,3)) for k in (2,3) for _ in range(16)]
B0=92.
def frame(f):
    cl=[0,0,0]; brk=ss(f,86,112)
    for n,O,q in FL:
        s=q.uniform(-1,1,8); t=f-n*PER; [setattr(o,'hide_render',True) for o in O]
        pk=[A_([0,0,z])+PK*.80 for z in Z]; top=A_([.7*s[0],-1.1,5.2]); seg=[(top,pk[0],0),(pk[0],pk[1],1),(pk[1],pk[2],2),(pk[2],A_([1.0*s[1],-1.1,-5.2]),3)]; LEG=40.; ST=12.
        if t<0: continue
        k=int(t//(LEG+ST)); u=t-k*(LEG+ST)
        if k>3: continue
        arr=n*PER+LEG+(LEG+ST)   # arrival at the middle enzyme
        if k>=1 and arr>B0-6 and not (k==1 and u<0): 
            if k>1: continue
            a,b,m=seg[1]; v=min(1,u/LEG); stop=pk[1]+A_([.9*s[2],-.5,1.05+.35*s[3]]); w=ss(v,0,1); p=a+(stop-a)*w+A_([.3*math.sin(np.pi*w)*s[4],-.35*math.sin(np.pi*w),0]); O[1].location=tuple(p+.03*np.sin(f*.08+s[:3]*4)); O[1].rotation_euler=(0,f*.03,0); O[1].scale=(1.1*(1-ss(u,LEG+ST-8,LEG+ST)),)*3; O[1].hide_render=u>=LEG+ST; continue
        a,b,m=seg[k]
        if u<LEG: w=ss(u,0,LEG); p=a+(b-a)*w+A_([.45*math.sin(np.pi*w)*s[4],-.45*math.sin(np.pi*w),0]); fade=1-(ss(u,LEG-8,LEG) if k==3 else 0); put(O[m],p,(0,f*.03*(1-w),0),s=1.1*fade+1e-3,hide=False)
        else:
            if k==3: continue
            v=(u-LEG)/ST; cl[k]=max(cl[k],math.sin(np.pi*v)); mm=ss(v,.4,.6); put(O[m],b,s=1.1*(1-mm)+1e-3,hide=mm>=1); put(O[m+1],b,s=1.1*mm+1e-3,hide=mm<=0)
    for i,E in enumerate(EX): E.pose(cl[i] if i!=1 else cl[i]*(1-brk),brk*.6 if i==1 else 0,f)
    E=EX[1]; k=max(1e-3,1-brk); E.l.scale=(k,)*3; E.r.scale=(k,)*3; hide(E.e,brk>=.99)
    for o,d,s,ph in BIT: g=ss(f,92,150); put(o,A_([0,0,Z[1]])+d*A_([.45,.25,.45])*(1+1.1*g)+A_([0,0,-.9*g]),ph+f*.01,s=s*ss(brk,.2,.9)*(1-ss(f,150,205))+1e-3,hide=brk<=.2 or f>=205)
    for o,an,q,u,ph in PIL: t0=112+112*u; w=ss(f,t0,t0+22); c=A_([1.9*q*math.cos(an),-.55-.5*abs(math.sin(ph[0])),.95+.85*q*math.sin(an)]); s0=A_([0,-.9,Z[0]-.2]); put(o,s0+(c-s0)*w+.05*np.sin(f*.07+ph)*w,ph*A_([.2,1,.2])+A_([0,f*.012,0]),s=1.05*min(1,w*6)+1e-3,hide=w<=0)
    SD.rotation_euler=(0,.1*math.sin(f*.05),0); on=ss(f,128,146)
    for o,u,s in BR:
        t=(f-140)/70.-u; 
        if t<=0: put(o,hide=True); continue
        t=min(t,1.35); p0=A_([1.95,-.5,-.35]); p1=A_([2.45+.7*s[0],-.75-.4*abs(s[1]),-2.0-2.2*(.5+.5*s[2])]); w=ss(t,0,1); put(o,p0+(p1-p0)*w+.05*np.sin(f*.06+s*5),(0,s[0]*3+f*.01,0),s=1.05*min(1,t*6),hide=False)
    for o,k,s,u,ph in POOL: k_=1-ss(f,104+60*u,140+60*u); z=(-1.35 if k==2 else -4.05); put(o,A_([(1.5+.9*abs(s[0]))*(1 if s[0]>0 else -1)*(1 if s[0]<0 or k==3 else 1),-.4+.4*s[1],z+.65*s[2]])+.06*np.sin(f*.06+ph)+A_([0,0,-1.2*(1-k_)]),(0,ph[0]+f*.012,0),s=1.0*k_+1e-3,hide=k_<=0)
