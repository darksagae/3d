# T4 enters a cell, loses one iodine, becomes T3, goes to its receptor on the DNA; messages leave, mitochondria work harder. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(5); CP=A_([0,.2,.35]); C=Cell(3.35,7,mem=F_('mm',(.70,.34,.30),bump=.35,nscale=4),cyt=F_('cc',(.92,.70,.58),rough=.55,bump=.2,coat=.1),nuc=(),rough=.035); C.at(CP); YF=CP[1]+C.cut; NC=A_([.45,YF,-.35]); RN=1.62
v,f=ico(5); V=v*RN*(1+.02*nz(v,3,2))[:,None]; V[:,1]=np.maximum(V[:,1]*.5,-.24); obj(V+NC,f,F_('nin',(.58,.34,.66),bump=.3,rough=.5)); a=np.linspace(0,2*np.pi,160); cr=np.column_stack([np.cos(a)*RN*1.005,0*a-.24,np.sin(a)*RN*1.005])+NC; tube(cr,.075,F_('nen',(.36,.13,.34),coat=.3),10)
P1=F_('por',(.80,.62,.80),coat=.3); [inst(ball(P1,3,(.11,.11,.11)),NC+[math.cos(q)*RN*1.005,-.30,math.sin(q)*RN*1.005]) for q in np.arange(14)/14*2*np.pi]
fn=lambda P:np.column_stack([P[:,0]+NC[0],P[:,1]+NC[1]-.44,P[:,2]+NC[2]-.22+.16*np.sin(P[:,0]*1.6)]); dna(2.9,.19,4.5,fn=fn)
RX=-.35; rp=fn(A_([[RX,0,0]]))[0]; rc=F_('trr',(.26,.50,.80),coat=.35); inst(beads([[-.30,0,-.02],[-.24,-.05,.22],[-.30,0,.44],[-.10,-.05,.56],[.30,0,-.02],[.24,-.05,.22],[.30,0,.44],[.10,-.05,.56],[0,.1,.12]],[.17,.17,.16,.14,.17,.17,.16,.14,.14],rc),rp+[0,-.16,.16]); pk=rp+A_([0,-.36,.62])
pol_=inst(blob(F_('pol',(.90,.55,.24),coat=.35),9,.24,5)); mr=F_('mrn',(.96,.34,.46),coat=.4,rough=.3); MR=[inst(tubed(np.column_stack([np.linspace(-.5,.5,40),0*np.linspace(0,1,40),.10*np.sin(np.linspace(0,11,40))]),.035,mr,8)) for _ in range(7)]
EZ=A_([-1.55,YF-.12,2.0]); inst(beads([[-.28,0,-.10],[-.22,0,.16],[.0,0,.26],[.24,0,.15],[.28,0,-.12],[0,.12,-.05]],[.19,.18,.17,.18,.19,.2],F_('dio',(.24,.60,.42),coat=.35)),EZ)
TRX=A_([-1.1,YF-.02,CP[2]+math.sqrt(3.35**2-1.21)*.94-.02]); e=inst(beads([[s*.2,0,z] for s in (-1,1) for z in (.26,0,-.26)],.15,F_('mct',(.70,.52,.24),coat=.35)),TRX,(0,-.33,0))
h3=hormd(3,.075); im=iod(.075*.95); ib=ball(F_('ibd',(.56,.22,.92)),2,(.071,)*3); ib=inst(iod(.071)).data; HS=[]
for k in range(26): e=horm(h3); x=inst(ib,(1.75*.075*1.25*1.0,0,-.95*.075*1.25),par=e); HS.append((e,inst(ib),r.uniform(0,1,3),r.normal(0,1,3)))
MT=[]
import types
def mitoc(L,R,seed): v,f=ico(4); V=v*A_([L,R,R])*(1+.03*nz(v,4,seed))[:,None]; k=v[:,1]>-.25; e=empty(); inst(data(V,f[k[f].all(1)],F_('mo',(.70,.28,.20),bump=.35)),par=e); a=np.linspace(0,2*np.pi,90); q=np.linspace(0,1,20); X=(q[:,None]*np.cos(a)*L*.955).ravel(); Z=(q[:,None]*np.sin(a)*R*.955).ravel(); w=np.sin(X/L*17+.5*np.sin(Z/R*3)); D=q.repeat(90); c=mix((.96,.66,.46),(.62,.20,.16),np.clip((w-.1)*3,0,1)*(np.abs(Z)/R<.78)*(D<.93)); _n[0]+=1; o=cmesh(f'mi{_n[0]}',np.column_stack([X,-.25*R-.02*w,Z]),grid(20,90),c,vmat('mitf',rough=.5,bump=.1)); o.parent=e; return e
for i,(x,z,a) in enumerate(((-1.95,.35,1.2),(-2.05,-1.1,.9),(-.95,-2.35,.35),(1.95,1.95,-.6),(2.6,.6,1.4),(1.0,2.55,-.2),(2.35,-1.35,-.9),(.6,-2.55,-.1))): m=mitoc(.44,.20,i); m.location=(x,YF-.05,z); m.rotation_euler=(0,a,0); MT.append((m,x,z))
at=blob(glow('atp',(.98,.40,.14),.7),4,.085,3); AT=[(inst(at),i%8,r.uniform(),r.normal(0,1,3)) for i in range(48)]
view=std((.5,-13.2,1.6),(0,0,.45),fs=2.8)
def leg(pts,ts,k): i=min(max(np.searchsorted(ts,k)-1,0),len(ts)-2); u=ss(k,ts[i],ts[i+1]); return pts[i]*(1-u)+pts[i+1]*u
def frame(f):
    act=ss(f,92,125); lead=0
    for n,(e,x,u,v) in enumerate(HS):
        t0=-8+n*13. if n<17 else 999; T=96.; k=(f-t0)/T; first=n==0
        j=.16*v; pts=[A_([-3.2-.5*v[0]*.5,-1.0,6.2]),TRX+A_([-.12,-.12,.62]),TRX+A_([.08,-.12,-.6]),EZ+A_([.0,-.30,0]),EZ+A_([.02,-.32,.02]),NC+A_([-.55*RN*1.05,-.40,.98*RN*.88]),pk+(0 if n%3==0 else 1)*A_([.75*v[0],-.05,.35+.3*abs(v[2])]),pk+(0 if n%3==0 else 1)*A_([.75*v[0],-.05,.35+.3*abs(v[2])])]
        p=leg(pts,[0,.24,.36,.52,.60,.80,.94,1.0],min(k,1)); 
        if n==0 and k>1: p=pk
        gone=(k>1.35 if n%3 else k>1.3) and n!=0; g=1-ss(k,1.15,1.3) if n else 1
        if n and n%3==0: p=p+A_([.9,-.05,.6])*ss(k,.80,.94)
        put(e,p,(0,(v[0]*2+f*.03)*(1-ss(k,.85,.95)),0),s=max(g,1e-3)); hide(e,k<0 or gone); e.children[2].hide_render=k<0 or k>.56 or gone
        w=ss(k,.56,.95); put(x,EZ+A_([.15,-.32,-.1])+A_([-1.4+.4*v[0]*.5,-.1,1.4+.3*v[2]*.5])*w,s=1-.99*ss(k,.88,1.0),hide=not .56<k<1.0)
    q=(f/50.)%1; put(pol_,fn(A_([[RX+.55+1.0*((f-92)/50.%1 if f>92 else 0),0,0]]))[0]+A_([0,-.22,.05]),(f*.04*act,0,0))
    for i,o in enumerate(MR):
        T=70.; k=((f-100-i*10)/T); k=k%1 if k>0 else -1; s_=fn(A_([[1.0,0,0]]))[0]+A_([0,-.3,.1]); a=-1.9+.42*i; e_=A_([NC[0]+2.25*math.cos(a),-1.15,NC[2]+2.1*math.sin(a)]); p=s_*(1-ss(k,0,.8))+e_*ss(k,0,.8); put(o,p,(0,a*.5+.2*math.sin(f*.1+i),0),s=max(1e-3,ss(k,0,.2)*(1-ss(k,.88,1))),hide=k<0)
    for i,(m,x,z) in enumerate(MT): g=1+.32*ss(f,115+i*3,165+i*3)+.02*math.sin(f*.2+i)*act; m.scale=(g,)*3
    for i,(o,j,u,v) in enumerate(AT): k=(f/46.+u)%1; b=f-46*k; on=(i/48.)<(.15+.85*ss(b,112,160)); m,x,z=MT[j]; put(o,A_([x+.40*v[0]*k,YF-.30,z+.40*v[2]*k]),v+f*.05,s=ss(k,0,.15)*(1-ss(k,.75,1))+1e-3,hide=not on)
