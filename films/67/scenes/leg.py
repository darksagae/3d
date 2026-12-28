# two motor nerve cells and their muscle fibres. Both fire, fibres twitch (0-50). The left cell dies (56-92), its branches fall apart, its fibres go limp and shrink (90-150). The survivor grows new branches (146-196) and those fibres recover in part (190-219)
exec(open(HERE+'/lib.py').read()); r=R3(8); NF=8; XF=np.linspace(-2.66,2.66,NF); OWN=[0,1,0,0,1,0,1,0]; ADOPT=[2,3,5]; ZT,ZB_=-.55,-7.6
# muscle fibre with cross bands; drawn with vertex colour, rebuilt from rings when it moves
th=np.linspace(0,2*np.pi,33); zz=np.linspace(0,1,190); Zg,Th=np.meshgrid(zz,th,indexing='ij'); FG=grid(190,33); fm=vmat('fib',rough=.36,bump=.22,ns=9,coat=.4,mott=.06)
def fv(k,rad,sh,sag):
    z=ZT+(ZB_-ZT)*zz; e=np.clip(zz/.045,0,1); R=rad*np.sqrt(1-(1-e)**2)*(1+.05*np.sin(z*2.3+k)*(1+2*sag)); z=ZT-(1-.0)*sh*np.exp(-zz*3)*.25+(z-ZT)*(1-sh); x=XF[k]+sag*.10*np.sin(z*1.7+k*1.3); return np.stack([x[:,None]+R[:,None]*np.cos(Th),.1+R[:,None]*np.sin(Th),z[:,None]+0*Th],-1).reshape(-1,3)
def fc(k,pale): band=.5+.5*np.sin(Zg.ravel()*300+0*k); c=mix((.52,.075,.065),(.78,.22,.17),band*.85); lo=.5+.5*np.cos(Th.ravel()*13); c=c*(1-.13*lo)[:,None]; return paint(c,pale*.62,(.74,.58,.44))
FB=[cmesh(f'f{k}',fv(k,.30,0,0),FG,fc(k,0),fm) for k in range(NF)]
for k in range(NF-1): # rows behind, for depth
    o=cmesh(f'g{k}',fv(k,.29,0,0)+A_([.38,.62,.05]),FG,fc(k,.12)*.8,fm)
nuk=ball(F_('mnk',(.34,.14,.34)),2,(.045,.03,.13)); NK=[(inst(nuk),k,z,s) for k in range(NF) for z,s in zip(r.uniform(-6.8,-1.6,5),r.choice([-1,1],5))]
# nerve cells
CP=[A_([-1.45,0,3.55]),A_([1.45,0,3.55])]; CO=[]; nu=ball(F_('mnn',(.36,.16,.40),coat=.3),4,(.27,.12,.27))
from scipy.interpolate import PchipInterpolator as PI
def sp(P,n=80): P=A_(P,float); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; return PI(d/d[-1],P)(np.linspace(0,1,n))
for s in (0,1):
    v,f_=starcell(5+s,6,R=.66); m=F_('mnc%d'%s,((.62,.52,.82),(.50,.60,.84))[s],bump=.3,nscale=6,mottled=.12,coat=.4); o=inst(data(v,f_,m),CP[s],s=.78); n=inst(nu,CP[s]+A_([0,-.40,0]),s=.85); CO.append((o,n))
ILL=[F_('mnx',(.62,.30,.36),bump=.45,mottled=.3)]
axm=[F_('ax0',(.80,.72,.92),bump=.15,coat=.4),F_('ax1',(.66,.76,.95),bump=.15,coat=.4)]; mym=F_('mye',(.93,.83,.58),bump=.15,coat=.4,mottled=.12); BR=[]; TR=[sp([CP[s]+A_([0,-.05,-.40]),CP[s]+A_([(-.05,.05)[s],-.12,-1.3]),(CP[s][0]*.92,-.2,1.05)]) for s in (0,1)]; SEG=[]
def twig(P,m,ra,col=True,n=8):   # a branch cut in short pieces so that it can fall apart
    Q=sp(P,n*12+1); o=[]
    for j in range(n): q=Q[j*12:j*12+13]; c=q.mean(0); o.append((inst(tubedr(q-c,ra,m,9),c),c,j/n))
    return Q,o
for s in (0,1):
    _,o=twig(TR[s][::1][[0,20,40,60,79]],axm[s],.075,n=6); SEG+=[(x,c,j*.3,s,r.normal(0,1,3)) for x,c,j in o]
    Q=TR[s]; L=5
    for j in range(L): q=Q[6+j*14:6+j*14+13]; c=q.mean(0); rr=.085+.085*np.sqrt(np.clip(np.minimum(np.linspace(0,1,13),np.linspace(1,0,13))/.12,0,1)); SEG.append((inst(tubedr(q-c,rr,mym,16),c),c,j*.06,s,r.normal(0,1,3)))
PT=[{},{}]; EPm=[ball(axm[s],3,(.17,.07,.12),b=.12,fr=5) for s in (0,1)]; EP=[]
def branch_path(s,k): a=TR[s][-1]; b=A_([XF[k],-.30,-1.35]); return [a,a*.72+b*.28+A_([0,-.12,-.05]),a*.25+b*.75+A_([0,-.16,.42]),b]
for k in range(NF):
    s=OWN[k]; Q,o=twig(branch_path(s,k),axm[s],.045); PT[s][k]=Q; SEG+=[(x,c,.35+j*.5,s,r.normal(0,1,3)) for x,c,j in o]; e=inst(EPm[s],Q[-1]+A_([0,.03,-.05])); EP.append((e,s,k)); SEG.append((e,Q[-1]+A_([0,.03,-.05]),.95,s,r.normal(0,1,3)))
NB={}; near={2:1,3:4,5:6}
for k in ADOPT:
    j=near[k]; a=PT[1][j][62]; b=A_([XF[k],-.32,-1.95]); Q=sp([a,a*.6+b*.4+A_([0,-.22,.12]),a*.15+b*.85+A_([0,-.16,.16]),b]); NB[k]=(Q,[inst(tubedr(Q,.042,axm[1],9))],inst(EPm[1],b+A_([0,.03,0]))); bpy.data.objects.remove(NB[k][1].pop())
sg=glow('sg',(1.,.88,.45),3.2); sb=ball(sg,2,(.085,.085,.085)); SG=[]
for s in (0,1):
    SG.append((inst(ball(sg,2,(.12,.12,.2))),s,None)); SG+=[(inst(sb),s,k) for k in range(NF) if OWN[k]==s]
SG+=[(inst(sb),1,k) for k in ADOPT]; PM=polio_me(.075); VI=[(inst(PM),r.normal(0,1,3),r.uniform(),r.uniform(0,6,3)) for _ in range(60)]
collagen(16,(-6,6),(2.2,3.6),(-1,6.5),4); view=std((1.8,-15.6,2.2),(0,0,-.85),fs=6.,lens=44); GN={}
PER=36
def frame(f):
    al0=1-ss(f,56,92); ph=(f%PER)/float(PER)
    for s,(o,n) in enumerate(CO):
        if s==0:
            sw=ss(f,44,62); g=(1+.14*sw)*(1-ss(f,66,94)); put(o,s=.78*max(g,1e-3),hide=g<.02); put(n,s=.85*max(1-ss(f,60,84),1e-3),hide=f>84); 
            if f>=52 and o.data.materials[0]!=ILL[0]: o.data.materials[0]=ILL[0]
            if f<52 and o.data.materials[0]==ILL[0]: o.data.materials[0]=F_('mnc0')
        else: g=1+.13*ss(f,150,200); o.scale=(.78*g,)*3
    for o,c,j,s,d in SEG:
        if s==1: continue
        t0=84+34*j; u=ss(f,t0,t0+26); put(o,c+d*A_([.10,.06,.10])*u+A_([0,0,-.16*u]),d*.5*u,max(1-u,1e-3),u>.97)
    for o,v,q,rt in VI:
        a=ss(f,18+16*q,42+16*q); b=ss(f,72+12*q,104+12*q); p=CP[0]+A_([-4.2,-.6,1.4])*(1-a)+v*A_([.24,.10,.24])*(1+3.2*b)+A_([0,-.62,0]); put(o,p,rt+f*.02,max(1-ss(f,96+14*q,116+14*q),1e-3),hide=f<18+16*q or f>116+14*q)
    for k in range(NF):
        s=OWN[k]; tw=0; col=0; rad=.30; sag=0
        fire=max(0,math.sin(np.clip((ph-.56)/.40,0,1)*math.pi))**1.0
        if s==1: tw=.055*fire; rad=.30+.035*fire+.02*ss(f,190,215)
        else:
            tw=.055*fire if f<72 else 0; w=ss(f,92,150); sag=w; col=w; rad=.30-.145*w+(.035*fire if f<72 else 0)
            if k in ADOPT: rec=ss(f,194,219); rad+=.045*rec; sag*=1-.6*rec; col*=1-.55*rec; tw+=.035*fire*ss(f,192,200)
        setv(FB[k],fv(k,rad,tw,sag)); setc(FB[k],fc(k,col)); FB[k].data.update(); GN[k]=(rad,tw,sag)
    for o,k,z,s in NK: rad,tw,sag=GN[k]; zz_=ZT+(z-ZT)*(1-tw); put(o,(XF[k]+sag*.10*math.sin(zz_*1.7+k*1.3)+s*rad*.55,.1-rad*.84,zz_))
    for k,(Q,ob,e) in NB.items():
        u=ss(f,146+6*(k%3),190+3*(k%3)); 
        for o in ob: bpy.data.objects.remove(o)
        ob.clear(); n=int(u*79)
        if n>3: ob.append(inst(tubedr(Q[:n+1],.044*np.r_[np.ones(max(n-3,0)),np.linspace(1,1.7,n+1-max(n-3,0))],axm[1],9)))
        w=ss(f,186,198); put(e,s=max(w,1e-3),hide=w<=0)
    for o,s,k in SG:
        if s==0 and f>=72: o.hide_render=True; continue
        if k is None: u=ph/.30; p=TR[s][int(np.clip(u,0,1)*79)]+A_([0,-.19,0]); put(o,p,hide=not 0.02<u<1)
        elif s==1 and k in ADOPT: u=(ph-.38)/.22; p=NB[k][0][int(np.clip(u,0,1)*79)]+A_([0,-.09,0]); put(o,p,hide=not 0<u<1 or f<198)
        else: Q=PT[s][k]; u=(ph-.30)/.28; p=Q[int(np.clip(u,0,1)*(len(Q)-1))]+A_([0,-.09,0]); put(o,p,hide=not 0<u<1)
    view()
