# one whole nephron in front of the kidney tissue; a golden drop travels from the filter to the end of the collecting duct. loop 0..239
exec(open(HERE+'/lib.py').read()); r=R3(4)
G=A_([-1.15,0,3.05]); RG=.62
pct=[G+[.60,0,-.12],G+[.95,-.25,.30],G+[.75,-.10,.95],G+[1.35,.25,1.05],G+[1.60,-.20,.45],G+[1.15,.10,-.05],G+[1.75,.25,-.35],G+[2.15,-.10,.15],G+[2.55,.10,-.30],G+[1.75,-.05,-.95],G+[.95,0,-1.30],G+[.62,0,-1.9]]
des=[[-.55,0,.4],[-.55,0,-.8],[-.53,0,-1.9]]; asc=[[-.42,0,-2.55],[-.18,0,-2.86],[.06,0,-2.55],[.10,0,-1.8],[.10,.05,-.6],[.05,.20,.6],[-.35,.45,1.55],[-1.25,.10,2.05],[-1.72,-.35,2.42]]
dct=[[-2.05,-.30,2.05],[-2.15,.05,1.45],[-1.65,-.15,1.10],[-1.75,.05,.60],[-1.10,-.55,.55],[-.30,-.75,.95],[.55,-.65,.60],[1.15,-.35,.95],[1.72,-.10,.75]]
cd=[[1.98,0,.10],[2.0,0,-1.2],[2.0,0,-3.0],[2.0,0,-7.6]]
RAW=pct+des+asc+dct+cd; P=curve(RAW,1500); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; P=arcl(P,1200); T=cKDTree(P)
idx=lambda q,a=0,b=1200:a+int(np.argmin(np.linalg.norm(P[a:b]-A_(q),axis=1)))
iA=idx([-.55,0,.4]); iB=idx([-.18,0,-2.86],iA); iC=idx([.10,0,-1.8],iB); iD=idx([-1.72,-.35,2.42],iC); iE=idx([1.72,-.1,.75],iD)   # ends of: proximal, thin descending, thin ascending, thick ascending, distal
RAD=np.interp(np.arange(1200),[0,iA-40,iA+30,iC-15,iC+25,iD,iD+20,iE,iE+30,1199],[.20,.20,.095,.095,.17,.17,.185,.19,.24,.27])
COL=[('pct',(.95,.50,.34),0,iA+10),('thin',(.98,.84,.66),iA+10,iC),('tal',(.86,.20,.22),iC,iD),('dct',(.96,.60,.24),iD,iE+10),('cd',(.92,.70,.34),iE+10,1199)]
for n_,c,a,b in COL:
    q=slice(max(a-1,0),b+1); inst(tubedr(P[q],RAD[q],see(n_,c,.50,rough=.25,coat=.5),18)); inst(tubedr(P[q],RAD[q]*.80,see(n_+'i',c,.10,rough=.3),14))
# filter: ball of capillaries in a cup that opens into the tube
v,f=ico(4); keep=~((v[:,1]<-.28)); obj(v*RG+G,f[keep[f].all(1)],F_('cup',(.90,.62,.54),bump=.3,nscale=5)); k_=curve([G+A_([math.cos(a)*RG*.96,-.28*RG,math.sin(a)*RG*.96]) for a in np.linspace(0,2*np.pi,25)],120); tube(k_,.035,F_('cupr',(.94,.70,.62)),8)
cap=F_('gcap',(.74,.16,.13),bump=.25,coat=.35)
for i in range(9): w=r.normal(0,1,(9,3)); w=w/np.linalg.norm(w,axis=1)[:,None]*r.uniform(.22,.44,9)[:,None]; w[0]=w[-1]=[-.38,-.05,.10]; tube(G+curve(w,110),.068,cap,9)
art=F_('art',(.78,.12,.09),bump=.25,coat=.35); 
AF=curve([[-4.2,.25,3.75],[-3.0,.15,3.62],[-2.2,0,3.40],[-1.55,-.05,3.18]],100); EF=curve([[-1.55,-.05,3.10],[-2.25,-.05,2.95],[-2.95,.25,2.5],[-2.9,.55,1.2],[-1.35,.60,.2],[-1.18,.45,-1.3],[-1.02,.40,-2.7],[-.2,.45,-3.42],[.62,.45,-2.7],[.72,.55,-.5],[.95,.7,1.2],[3.2,.9,2.4],[4.6,1.,2.8]],700)
tube(AF,.17,see('af',(.86,.16,.12),.38,coat=.5),14); tube(EF,.12,see('ef',(.80,.14,.14),.36,coat=.5),12)
rb=rbcd(.105); NB=52; EP=arcl(EF,400); AP=arcl(AF,120); BL=[(inst(rb),i/NB,r.uniform(0,6,3)) for i in range(NB)]; BA=[(inst(rb,s=1.2),i/10,r.uniform(0,6,3)) for i in range(10)]
# tissue behind: pale cortex above, dark striped medulla below
X=np.linspace(-6,6,260); Z=np.linspace(-8,8,340); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); n1,n2=nz(q,1.3,3,24),nz(q,4.5,4,40); e=q[:,1]-(.15+.25*np.sin(q[:,0]*1.1+.5)+.08*n1); md=1-sm(e/.7+.5); 
c=mix((.56,.25,.20),(.30,.065,.075),md)*(1+.05*n1)[:,None]; st=np.sin(q[:,0]*13+.5*n1)*md; c*=(1+.13*st)[:,None]; gl=np.zeros(len(q))
for i in range(26): p=A_([r.uniform(-5,5),r.uniform(1.0,6)]); gl=np.maximum(gl,1-sm((np.linalg.norm(q-p,axis=1)-.30)/.06))
c=paint(c,gl*.45,(.50,.12,.10)); yb=2.3-.10*np.abs(st)-.12*n2*(1-md)*.6; cmesh('bed',np.column_stack([q[:,0],yb,q[:,1]]),grid(260,340)[:,::-1],np.clip(c,0,1),vmat('bed',rough=.55,bump=.5,ns=3,coat=.1))
big=inst(ball(glow('gold2',(1.,.50,.03),1.1),3)); sml=DROPL(); FL=[(inst(sml),i/44.,r.normal(0,1,3)) for i in range(44)]; view=std((.4,-14.6,1.3),(0,0,.35),fs=30)
mdn=[inst(ball(F_('mdc',(.98,.80,.30),coat=.4),3),P[iD]+A_([.17*math.cos(a),-.12,.17*math.sin(a)])+A_([.03,.0,.03]),s=.055) for a in np.linspace(-.5,2.1,6)]   # macula densa: the cells that taste the salt
def vol(i): return float(np.interp(i,[0,iA,iB,iC,iE,1199],[1.,.62,.44,.42,.36,.22]))   # the fluid shrinks as water is taken back
TM=lambda u:np.interp(u,[0,.04,.30,.42,.60,.78,1.],[-60,0,iA,iB,iD,iE,1240])
def frame(f):
    u=f/240.; i=TM(u); s=.21*(vol(max(i,0))**.33)*(1 if i>=0 else 1)
    if i<0: p=G+A_([.1,-.34,.05])*(-i/60.)+(P[0]-G)*(1+i/60.); s*=sm((60+i)/30.)
    else: p=on(P,i/1199.)
    lim=RAD[int(np.clip(i,0,1199))]*.98; put(big,p,s=max(min(s,lim*1.05),1e-3),hide=i>1199)
    for o,a,v in FL:
        j=((a+f/240.)%1)*1199; R=RAD[int(j)]; near=abs(j-i)<16; put(o,on(P,j/1199.)+v*R*.16,s=.052*vol(j)**.33+.004,hide=near)
    for o,a,rt in BL: k=(a+f/240.*4*4/NB)%1; put(o,on(EP,k),BL[0][2]+k*9,hide=k<.02)
    for o,a,rt in BA: k=(a+f/240.*4*.4)%1; put(o,on(AP,k),BA[0][2]+k*7,hide=k>.97)
