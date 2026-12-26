# a lymph node cut open. A dendritic cell comes in by a lymph vessel, slips between the follicles and meets T cells, until one stops. 0..230
exec(open(HERE+'/lib.py').read()); RX,RZ=2.75,3.55; YF=-1.0; r=R3(5); C0=A_([0,0,.25])
def hil(a): return 1-.30*np.exp(-((np.arctan2(np.sin(a+.25),np.cos(a+.25)))/.34)**2)      # dent of the hilum on the right
FO=[(1.02,.76),(1.62,.77),(2.22,.75),(2.86,.75),(3.50,.75),(4.12,.77),(4.74,.77),(5.36,.76)]; FO=[(RX*q*math.cos(a),RZ*q*math.sin(a),.50+.05*math.sin(i*3)) for i,(a,q) in enumerate(FO)]
def zone(x,z):
    a=np.arctan2(z/RZ,x/RX); q=np.hypot(x/RX,z/RZ)/hil(a); d=np.min([np.hypot(x-u,z-w)/R for u,w,R in FO],0); m=np.hypot((x-1.35)/1.35,(z+.25)/1.7); return a,q,d,m
N1,N2=150,420; A,Q=np.meshgrid(np.linspace(0,2*np.pi,N2),np.linspace(0,1,N1),indexing='ij'); X=RX*Q*hil(A)*np.cos(A); Z=RZ*Q*hil(A)*np.sin(A); x,z=X.ravel(),Z.ravel(); a_,q,d,m=zone(x,z); n=nz(np.column_stack([x,z]),4,3); n2=nz(np.column_stack([x,z]),9,5)
c=np.tile(A_([.80,.66,.80]),(len(x),1))*(1+.05*n[:,None]); c=paint(c,(m<1+.06*n),(.90,.72,.70)); c=paint(c,(m<1+.06*n)*(np.sin(x*7+3*np.sin(z*3)+n)>.35),(.64,.44,.68)); c=paint(c,(q>.905)*(q<.955),(.96,.90,.76)); c=paint(c,q>=.955,(.86,.62,.54)); c=paint(c,(d<1.0)*(q<.90),(.40,.22,.56)); c=paint(c,(d<.62)*(q<.90),(.78,.62,.84))
f_=cmesh('face',np.column_stack([x,np.full_like(x,YF)+.015*n,z]),grid(N2,N1),np.clip(c,0,1),vmat('nd',rough=.55,bump=.2,ns=6,coat=.12)); f_.location=tuple(C0)
P_,A2=np.meshgrid(np.linspace(0,np.pi/2,50),np.linspace(0,2*np.pi,240),indexing='ij'); kq=1.012; V=np.stack([RX*kq*hil(A2)*np.cos(P_)*np.cos(A2),YF+2.5*np.sin(P_),RZ*kq*hil(A2)*np.cos(P_)*np.sin(A2)],-1).reshape(-1,3); o=obj(V+C0,grid(50,240),F_('cap',(.84,.56,.46),bump=.3,nscale=3,coat=.3))
al=np.linspace(0,2*np.pi,200); tube(np.column_stack([RX*hil(al)*np.cos(al),0*al+YF,RZ*hil(al)*np.sin(al)])+C0,.055,F_('cap'),8)
# cells on the cut face
ins=lambda x,z:zone(np.array([x]),np.array([z])); ME=lambda c_,k:ball(F_(k,c_,coat=.3),2)
mb,mg,mt=ME((.36,.19,.54),'ndb'),ME((.68,.48,.78),'ndg'),ME((.40,.52,.74),'ndt')
for u,w,R in FO:
    for px,pz in pack(64,lambda x,z:np.hypot(x-u,z-w)<R*.58,(u-R,u+R),(w-R,w+R),.075,int(abs(u*50+w))): inst(mg,A_([px,YF-.01,pz])+C0,s=.040)
    for px,pz in pack(170,lambda x,z:R*.62<np.hypot(x-u,z-w)<R*.97,(u-R,u+R),(w-R,w+R),.056,int(abs(u*50+w))+1): inst(mb,A_([px,YF-.01,pz])+C0,s=.030)
HOT=A_([-.62,-.10]); HR=1.10     # the meeting place: kept free of the small dots, larger T cells live there
def tz(x,z): a,q,d,m=ins(x,z); return q[0]<.88 and d[0]>1.05 and m[0]>1.02 and np.hypot(x-HOT[0],z-HOT[1])>HR
for px,pz in pack(620,tz,(-RX,RX),(-RZ,RZ),.092,9): inst(mt,A_([px,YF-.01,pz])+C0,s=.040)
for px,pz in pack(120,lambda x,z:ins(x,z)[3][0]<.98 and ins(x,z)[1][0]<.86,(-1,RX),(-RZ,RZ),.13,10): inst(ME((.46,.52,.80),'ndp') if (px*10)%1<.6 else mb,A_([px,YF-.01,pz])+C0,s=.044)
# vessels: lymph in (several, pale), lymph out, artery and vein at the hilum
ly=see('lyv',(.94,.90,.74),.46,rough=.3,coat=.5); IN_=[]
for k,a in enumerate((2.36,3.25,1.45,4.35)):
    e0=A_([RX*math.cos(a),YF+.05,RZ*math.sin(a)]); dr=A_([math.cos(a),0,math.sin(a)]); u=np.linspace(0,1,50)[:,None]; P=e0+dr*u*2.8+A_([-math.sin(a),0,math.cos(a)])*.30*np.sin(u*4+k); IN_.append(P+C0); inst(tubedr(P+C0,.17+.03*np.sin(u[:,0]*16)**2,ly,14))
u=np.linspace(0,1,50); hx=RX*.70; 
for z0,m_,R,s in ((.10,F_('vs',(.72,.07,.06),coat=.4),.10,.3),(-.55,F_('vb',(.24,.22,.52),coat=.4),.13,-.1),(-1.05,ly,.19,-.4)): inst(tubedr(np.column_stack([hx-.35+u*3.2,YF-.02+0*u,z0+s*u*1.2+.08*np.sin(u*7)])+C0,R,m_,12))
# the travellers
DC=dendritic(.30,5,arms=9,La=1.25); PT=np.vstack([IN_[0][::-1],[C0+A_([-1.78,YF-.05,2.30]),C0+A_([-1.38,YF-.12,1.40]),C0+A_([-.95,YF-.15,.55]),C0+A_([HOT[0],YF-.18,HOT[1]])]]); sg=np.r_[0,np.cumsum(np.linalg.norm(np.diff(PT,axis=0),axis=1))]; UU_=np.linspace(0,sg[-1],400); PD=np.column_stack([np.interp(UU_,sg,PT[:,j]) for j in range(3)]); PD=np.column_stack([np.convolve(np.r_[[PD[0,j]]*20,PD[:,j],[PD[-1,j]]*20],np.ones(41)/41,'valid') for j in range(3)]); path=lambda u:A_([np.interp(u*399,np.arange(400),PD[:,j]) for j in range(3)])
pg=[inst(ball(glow('pg',(.95,.30,.22),.6),2),A_([math.cos(a),0,math.sin(a)])*.30*1.02+A_([0,-.10,0]),s=.028,par=DC.e) for a in np.arange(9)*2*np.pi/9+.35]
TC=[]; tl=[lymphocyte(.165,30+i,l=3) for i in range(17)]; sp=pack(16,lambda x,z:.42<np.hypot(x,z)<HR-.10,(-HR,HR),(-HR,HR),.38,3)
rc=glow('rec',(.98,.80,.22),.5); rm_=beads([[-.02,0,0],[.02,0,0],[-.026,0,.05],[.026,0,.05]],.022,rc,l=2); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.168,(0,np.pi/2-a,0),par=tl[16].e) for a in np.arange(14)*2*np.pi/14]
view=std((1.0,-17.4,1.6),(-.15,0,.15),lens=40,fs=30)
def frame(f):
    u=.02+.98*ss(f,0,128)**1.0; p=path(u); a=2*np.pi*f/120; DC.at(p,(0,.35*math.sin(f*.05)*(1-ss(f,150,190)),0)); k=ss(f,70,150); H_=C0+A_([HOT[0],0,HOT[1]]); view((1.0-.9*k+(-.1)*k,-17.4+10.6*k,1.6-.6*k),tuple(A_([-.15,0,.15])*(1-k)+(H_+A_([0,0,-.25]))*k))
    dc=C0+A_([HOT[0],YF-.18,HOT[1]])
    for i,c in enumerate(tl[:len(sp)]):
        x0,z0=sp[i]; w=.10; q=A_([x0+w*math.sin(f*.045+i*1.7),0,z0+w*math.cos(f*.04+i*2.3)]); near=ss(f,124,140); vis=.5+.5*math.sin(f*.075+i*2*np.pi/len(sp)*3); R_=np.hypot(q[0],q[2]); q=q*(1-(1-.44/R_)*near*vis**3*.85*(1-ss(f,178,196))); c.at(dc+q+A_([0,.02,0]),(0,f*.02+i,0))
    k=ss(f,150,186); st=dc+A_([1.55,0,-1.15])*(1-k)+A_([.33,-.10,-.30])*k; tl[16].at(st if f>140 else dc+A_([1.55,.0,-1.15]),(0,.3*(1-k),0),sc=1.2)
