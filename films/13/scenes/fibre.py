# sickle haemoglobin (0-200): free molecules lose their oxygen (0-40), one locks into the next, 14 strands twist into a stiff rope (30-190). MODE=fetal: green fetal haemoglobin cannot join, the rope stays short
exec(open(HERE+'/lib.py').read()); FT=os.environ.get('MODE')=='fetal'; r=R3(7); s=.27
def tet(ca,cb,cd,nm): # four chains, two and two, with the small sticky spot on the beta chains
    V=[];F=[];M=[]; me=beads([[.62*s,.42*s,.40*s],[-.62*s,-.42*s,.40*s]],s*.80,F_(nm+'a',ca,bump=.35,nscale=9,coat=.3),j=.10,l=2); mb=beads([[-.62*s,.42*s,-.40*s],[.62*s,-.42*s,-.40*s]],s*.80,F_(nm+'b',cb,bump=.35,nscale=9,coat=.3),j=.10,l=2); L_=[me,mb]
    if cd: L_.append(beads([[-1.18*s,.62*s,-.62*s],[1.18*s,-.62*s,-.62*s]],s*.24,glow('stk',(1.,.78,.16),.35),l=2))
    return L_
HS=tet((.66,.13,.13),(.44,.04,.09),True,'hs'); HF=tet((.10,.52,.40),(.05,.34,.30),False,'hf')
def mol(kind): e=empty(); [inst(d,par=e) for d in kind]; return e
dz=1.62*s*1.02; L=13; TI=.16; sites=[]
for j in range(14):
    if j<4: R,a=1.42*s*1.05,j*np.pi/2+.4
    else: R,a=3.28*s*1.05,(j-4)*2*np.pi/10
    for q in range(-L,L):
        z=(q+.5*(j%2))*dz*1.25; tw=math.radians(7.5)*z/(dz*1.25); x,y=R*math.cos(a),R*math.sin(a); sites.append((A_([x*math.cos(tw)-y*math.sin(tw),x*math.sin(tw)+y*math.cos(tw),z]),j,tw+a))
OB=[]
for p,j,tw in sites:
    t0=26+abs(p[2])/(L*dz*1.25)*100+(0 if j<2 else 10+3.1*j)+r.uniform(0,9)
    if FT and (abs(p[2])>3.0*dz*1.25 or j>8): continue
    q=r.uniform(-1,1,3); q[1]=abs(q[1])*.8-.15; q[:2]/=np.linalg.norm(q[:2])+.2; OB.append((mol(HS),p,t0,p*A_([1,1,1])+q*r.uniform(2.2,5.0)*A_([1,1.25 if q[1]>0 else .5,1]),tw,r.uniform(0,6,3)))
FRE=[]
for i in range(150 if FT else 74):
    p=A_([r.uniform(-4.2,4.2),r.uniform(-2.2,4.),r.uniform(-5.4,5.8)])
    if np.hypot(p[0]-.35*0,p[1])<1.35: p[0]+=1.9*np.sign(p[0]+1e-3)
    FRE.append((mol(HF if FT and i%2 else HS),p,r.uniform(0,6,3)))
o2=O2(.055); OX=[(inst(o2),i,r.normal(0,1,3),r.uniform()) for i in range(90)]
root=A_([0,0,.55]); T_=A_(Euler((0,TI,0)).to_matrix()); view=std((.8,-11.6,2.2),(0,0,.45),fs=1.6)
def frame(f):
    P=[]; sp=.006*f
    c,s_=math.cos(sp),math.sin(sp); Z=A_([[c,-s_,0],[s_,c,0],[0,0,1]])
    for e,p,t0,st,tw,rt in OB:
        k=ST(cl((f-t0)/26.)); w=.10*A_([math.sin(f*.06+rt[0]),math.cos(f*.05+rt[1]),math.sin(f*.045+rt[2])]); q=(st+w)*(1-k)+(Z@p)*k; q=root+T_@q; put(e,q,(rt+f*.012)*(1-k)+A_([0,TI,tw+sp])*k); P.append(q)
    for e,p,rt in FRE: q=root+p+.16*A_([math.sin(f*.045+rt[0]),math.cos(f*.04+rt[1]),math.sin(f*.035+rt[2])]); put(e,q,rt+f*.011); P.append(q)
    for o,i,v,u in OX:   # oxygen lets go at the beginning
        d=max(0,f-(4+34*u)); q=P[(i*3)%len(P)]; n=v/np.linalg.norm(v); e_=d*d/(d+14.); put(o,q+n*(.34+.075*e_)+A_([0,-.1,.02*e_]),(v[0]+f*.05,v[1],v[2]),hide=e_>75)
