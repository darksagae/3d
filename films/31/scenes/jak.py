# two cells side by side: left a T cell, right a cell of the hair root. Each signal enters through a JAK switch. From f 120 a small drug sits in the switch and the signal stops. 0..230
exec(open(HERE+'/lib.py').read()); r=R3(5); Y0=-1.; ZM=2.15; pro=lambda P,R,m:beads(A_(P),A_(R),m,l=3)
CO=((.46,.58,.76),(.86,.60,.52)); MB=[Mem(x=x,y=(-1.2,2.6),h=.165,r=.085,col=c) for x,c in (((-5.0,-.32),CO[0]),((.36,5.0),CO[1]))]
for s,c in zip((-1,1),CO):
    hb=ball(F_(f'hd{c}',c),2); [inst(hb,(s*(.24+.17*k),Y0-.1+.16*j,z),s=.085) for z in np.arange(ZM-.05,-6.8,-.165) for k in (0,2) for j in range(3)]
XR=(-1.75,1.75); rc=[((.36,.62,.70),(.60,.82,.84)),((.80,.44,.56),(.94,.66,.72))]; J=[]; 
for i,x in enumerate(XR):
    for s,c in zip((-1,1),rc[i]): m=F_(f'rc{i}{s}',c,bump=.3,coat=.35); inst(pro([[s*.17,0,-.95],[s*.17,0,-.65],[s*.17,0,-.35],[s*.17,0,-.05],[s*.18,0,.25],[s*.24,0,.55],[s*.32,0,.85]],[.10,.09,.09,.09,.14,.17,.15],m),(x,Y0,ZM))
    for s in (-1,1): e=empty((x+s*.50,Y0-.08,ZM-1.20)); inst(blob(F_('jak',(.62,.50,.84),bump=.35,coat=.35),10,.36,5,.62),par=e); L=inst(ball(glow('lmp',(.98,.92,.36),.9),3),(-s*.06,-.44,0),s=.12,par=e); J.append((e,L,i,s))
SGc=[glow('il15',(.98,.56,.16),.35),glow('ifg',(.40,.90,.50),.35)]; SM_=[beads([[0,0,0],[.10,0,.05],[-.09,0,.05],[0,.03,.13]],[.10,.085,.085,.08],m,l=2) for m in SGc]; NP=16; SG=[(inst(SM_[i]),i,j/NP,r.normal(0,1,3)) for i in (0,1) for j in range(NP)]
DK=[inst(SM_[i],(XR[i],Y0-.12,ZM+1.02),s=1.5) for i in (0,1)]
# nuclei with a gene
nv,nf_=ico(5); nm=F_('nuo',(.50,.30,.56),bump=.35,nscale=5,coat=.25); ni=F_('nui',(.20,.09,.24),bump=.3,nscale=3,rough=.7,coat=0); PORE=[]
for i,x in enumerate((-2.05,2.05)):
    NC=A_([x,.6,-3.9]); SZ=A_([1.62,2.2,1.75]); V=nv*SZ*(1+.02*nz(nv,3,3+i))[:,None]; k=V[:,1]>-1.15; obj(V+NC,nf_[k[nf_].all(1)],nm); obj(V*.95+NC,nf_[k[nf_].all(1)][:,::-1],ni); an=np.linspace(0,2*np.pi,160); c_=math.sqrt(1-(1.15/2.2)**2); tube(np.column_stack([1.58*c_*np.cos(an),0*an-1.15,1.71*c_*np.sin(an)])+NC,.075,nm,10); e=empty((x,-1.02,-3.95)); dna(2.1,.20,2.4,par=e); PORE.append((x*.93,-1.25,-2.42))
stm=[F_('st1',(.30,.72,.66),bump=.3,coat=.4),F_('st2',(.30,.72,.66),bump=.3,coat=.4)]; sb=blob(stm[0],6,.20,4,.62); ph=ball(glow('pho',(.98,.96,.70),.5),2); SX=[]
for i in (0,1):
    for j in range(5): e=empty(); inst(sb,(-.16,0,0),par=e); inst(sb,(.16,0,0),(0,np.pi,0),par=e); [inst(ph,(q,-.24,.06),s=.06,par=e) for q in (-.12,.12)]; SX.append((e,i,j/5.))
mr=tubed(np.column_stack([np.linspace(-.35,.35,40),0*np.linspace(0,1,40),.07*np.sin(np.linspace(0,12,40))]),.035,F_('mrn',(.90,.30,.36),coat=.4),7); RN=[(inst(mr),i,j/4.) for i in (0,1) for j in range(4)]
dm=beads([[0,0,0],[.12,0,.03],[-.12,0,.02],[.0,0,.13],[.20,0,.10]],[.10,.085,.09,.075,.07],glow('jin',(.98,.30,.30),.45),l=2); DR=[(inst(dm),i%4,i,r.uniform(-.4,.4)) for i in range(4)]+[(inst(dm),-1,i,r.uniform(0,6)) for i in range(4,12)]; FX=[(-3.0,.2),(-2.9,-1.2),(-.85,-.9),(2.95,.1),(3.0,-1.3),(.9,-.7),(-.8,.5),(.95,.55)]
view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120; act=lambda i:ss(f,24+6*i,36+6*i)*(1-ss(f,150+4*i,168+4*i)); [m.go(lambda x,y:ZM+.03*np.sin(x*1.1+a)*0+0*y) for m in MB]
    for o,i,u,v in SG:   # interleukin fifteen comes from the hair root cell to the T cell, interferon gamma goes the other way
        g=(f+40)/70.-u; q=g%1; on=1-ss(f,170+30*u,185+30*u); s=(1,-1)[i]; K=[A_([s*(3.1+.2*v[0]),Y0-.1,ZM-.5]),A_([s*(2.95+.2*v[0]),Y0-.2,ZM+.5]),A_([s*(1.6),Y0-.25*(1 if i else -1)-.2,ZM+(2.6 if i==0 else 1.95)+.18*v[2]]),A_([-s*.6,Y0-.2,ZM+(2.45 if i==0 else 1.75)+.18*v[2]]),A_([XR[i],Y0-.15,ZM+1.10])]
        p=A_([np.interp(q,[0,.18,.45,.75,1],[k_[n] for k_ in K]) for n in range(3)]); put(o,p,v+f*.02,min(1,8*q,6*(1-q))*on+1e-4,hide=g<0 or on<.02)
    for i,o in enumerate(DK): put(o,s=1.5*ss(f,14,26)+1e-4)
    for e,L,i,s in J: k=act(i); put(e,(XR[i]+s*(.52-.07*ss(f,20,32)),Y0-.08,ZM-1.20),(0,.04*math.sin(a+s),0)); put(L,s=max(.17*k*(1+.12*math.sin(f*.35)),.001))
    for e,i,u in SX:
        g=(f-40-6*i)/66.-u; q=g%1; t_s=(math.floor(g)+u)*66+40+6*i if g>=0 else 0; ok=g>=0 and t_s<152; x0=XR[i]; px=PORE[i]; K=[A_([x0,Y0-.45,ZM-1.75]),A_([x0*1.03,Y0-.35,-.6]),A_([px[0],-1.55,px[2]+.35]),A_([px[0],-1.5,px[2]-.4]),A_([px[0],-1.45,-3.72])]; p=A_([np.interp(q,[0,.3,.5,.65,.85],[k_[n] for k_ in K]) for n in range(3)]); s=min(1,7*q)*(1-ss(q,.92,1)); put(e,p,(0,.3*math.sin(q*6+u*9),0),max(s,.001)); hide(e,not ok or s<.01)
    for o,i,u in RN: g=(f-100)/60.-u; q=g%1; t_s=(math.floor(g)+u)*60+100; ok=g>=0 and t_s<198; x=(-2.05,2.05)[i]; p=A_([x+(.55 if i else -.55)+.35*q*(1 if i else -1)*1.0,-1.5,-3.6+2.9*q]); put(o,p,(0,.6*math.sin(q*6),0),min(1,6*q,6*(1-q))+1e-4,hide=not ok)
    for o,k,i,q in DR:
        t0=112+5*(i%8); m=ss(f,t0,t0+42)
        if k>=0: e,L,ii,s=J[k]; end=A_([XR[ii]+s*.42,Y0-.56,ZM-1.20])
        else: end=A_([FX[i-4][0],Y0-.3,FX[i-4][1]])
        st=A_([end[0]*1.1+.3*math.sin(i*2.),Y0-.35,6.6]); put(o,st*(1-m)+end*m+.03*A_([math.sin(a+i),0,math.cos(a+i)])*(1 if k<0 else 0),(0,3*(1-m)+q,0),1.35 if k>=0 else 1.1,hide=m<=0)
