# one hollow thread of a dialysis filter, opened. blood runs to the right inside, clean fluid runs to the left outside; potassium (violet), urea (green) and acid (small red) cross the wall, cells and albumin stay. loop 0..119
exec(open(HERE+'/lib.py').read()); r=R3(5); Z0,R0,WL=.55,1.62,.42; a=np.linspace(0,np.pi,70); X=np.linspace(-7,7,220)
def shell(rad,y,z,n=70): A2=np.linspace(0,np.pi,n); Xg,Ag=np.meshgrid(X,A2,indexing='ij'); return np.stack([Xg,y+rad*np.sin(Ag),z+rad*np.cos(Ag)],-1).reshape(-1,3),grid(220,n)
wm=F_('mem',(.93,.92,.88),bump=.55,nscale=22,mottled=.12,rough=.6,coat=.1); V,g=shell(R0,-.2,Z0); obj(V,g,wm); V,g=shell(R0+WL,-.2,Z0); obj(V,g[:,::-1],wm)
# cut edge: a sponge with pores
sp=vmat('spg',rough=.6,bump=.35,ns=9,coat=.1)
for s in (1,-1):
    U=np.linspace(0,1,60); XX=np.linspace(-7,7,1500); Xg,Ug=np.meshgrid(XX,U,indexing='ij'); q=np.column_stack([Xg.ravel(),Ug.ravel()*WL]); n1=nz(q,16,3,40); n2=nz(q,34,4,40); u=Ug.ravel(); hole=(n1>.55+1.0*np.exp(-((u-0)/.10)**2)*1.+.3*np.exp(-((1-u)/.08)**2))|((n2>1.0)&(u>.05)); c=np.tile(A_([.95,.94,.90]),(len(u),1)); c=paint(c,hole*1.,(.60,.52,.46)); cmesh('ed',np.column_stack([q[:,0],np.full(len(u),-.2)+.03*hole,Z0+s*(R0+u*WL)]),grid(1500,60) if s<0 else grid(1500,60)[:,::-1],np.clip(c,0,1),sp)
for z,y in ((Z0+4.6,.9),(Z0-4.6,.9),(Z0+2.6,5.2),(Z0-2.2,5.4)):   # neighbouring threads
    A2=np.linspace(0,2*np.pi,60); Xg,Ag=np.meshgrid(X,A2,indexing='ij'); obj(np.stack([Xg,y+(R0+WL)*np.cos(Ag),z+(R0+WL)*np.sin(Ag)],-1).reshape(-1,3),grid(220,60),F_('nei',(.42,.58,.68),bump=.4,nscale=18,rough=.6,coat=.1))
bk=obj(A_([[-14,8,-14],[14,8,-14],[14,8,14],[-14,8,14]],float),A_([[0,1,2,3]]),F_('bk',(.20,.34,.42),bump=.1,nscale=1.,mottled=.15,coat=0,rough=.9))
me=rbcd(.46); L=14.; RB=[]
for i in range(1200):
    if len(RB)>=26: break
    p=A_([r.uniform(0,L),r.uniform(-.75,.85),r.uniform(-1.05,1.05)])
    if p[1]**2+p[2]**2<1.3 and all(np.linalg.norm((p-q[1])*A_([1,1,1]))>.70 for q in RB): RB.append((inst(me),p,r.uniform(0,6,3)))
al=beads([[-.13,0,.05],[.13,0,.05],[0,0,-.10],[0,.03,.07]],[.115,.115,.115,.09],F_('alb',(.96,.64,.20),bump=.35,nscale=8,coat=.35),j=.07); AL=[(inst(al),r.uniform(0,L),r.uniform(-.85,-.1),r.uniform(-1.2,1.2),r.uniform(0,6,3)) for _ in range(16)]
S=lambda n,c,s:ball(F_(n,c,rough=.28,coat=.4,mottled=.04,bump=.08),2,(s,)*3); KA,UR_,HI=S('ka',(.60,.26,.86),.092),S('ure',(.42,.74,.36),.080),S('hyd',(.98,.42,.30),.052); BI=S('bic',(.55,.80,.96),.066); PT=[]
for i in range(210): m=(KA,KA,UR_,UR_,UR_,HI)[i%6]; PT.append((inst(m),r.uniform(),r.uniform(-4.2,3.4),1 if r.uniform()<.5 else -1,r.uniform(-1.05,-.35),r.uniform(-.85,.85),r.uniform(.5,1.9),r.normal(0,1,3)))
FL=[(inst(BI),r.uniform(0,L),r.uniform(-1.3,.2),s*r.uniform(R0+WL+.2,5.2),r.uniform(0,6)) for i in range(70) for s in ((1,-1)[i%2],)]
view=std((.4,-12.2,2.2),(0,0,.25),fs=20.,bg=(.03,.05,.065))
def frame(f):
    cy=2*np.pi*f/60.; t=f/120.
    for o,p,rt in RB: put(o,((p[0]+L*t)%L-L/2,p[1],Z0+p[2]+.04*math.sin(cy+rt[0])),rt+.35*np.sin(cy+rt))
    for o,x,y,z,rt in AL: put(o,((x+L*t)%L-L/2,y-.25,Z0+z),rt+.3*np.sin(cy+rt))
    for o,x,y,z,ph in FL: put(o,((x-L*t)%L-L/2,y,Z0+z+.05*math.sin(cy+ph)))
    for o,u,xc,s,y,z,d,v in PT:   # rides with the blood, crosses at xc, leaves with the clean fluid
        k=(u+t)%1; z0=z; z1=s*(R0+.0); z2=s*(R0+WL+d); 
        if k<.42: a_=k/.42; x=-7.4+(xc+7.4)*a_; q=sm((a_-.62)/.38); Z=z0*(1-q)+z1*.93*q
        elif k<.54: q=(k-.42)/.12; x=xc+.10*math.sin(q*9+v[0]); Z=z1*.93+(s*(R0+WL+.12)-z1*.93)*q
        else: a_=(k-.54)/.46; x=xc+(-7.6-xc)*a_; q=sm(a_/.35); Z=s*(R0+WL+.12)*(1-q)+z2*q
        put(o,(x,min(y,-.42),Z0+Z+.04*math.sin(cy+v[1]*4)))
