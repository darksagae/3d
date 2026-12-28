# the lining in section: flat cells above, small dividing cells below. 0-25 healthy; 25-115 the bottom cells grow wrong and the order is lost; 120-200 a group breaks through the floor and reaches a lymph vessel
exec(open(HERE+'/lib.py').read()); r=R3(5); view=std((.3,-13.8,1.2),(0,0,-.45),fs=2.8); ZB=-1.55
backwall((.34,.12,.12),4.6); X=np.linspace(-7.5,7.5,260)
NK=9; CM=[F_('sq%d'%k,mixc((.93,.70,.64),(.70,.42,.56),k/8.),rough=.45,bump=.35,nscale=5,coat=.25,mottled=.14) for k in range(NK)]; NM_=[F_('sn%d'%k,mixc((.52,.30,.56),(.24,.07,.26),k/8.),bump=.4,nscale=6,coat=.3) for k in range(NK)]
def sq(R=(1,1,1),p=3.2,sd=1): v,f=ico(4); w=v/((np.abs(v)**p).sum(1)**(1/p))[:,None]; w=w*(1+.05*nz(v,2.5,sd))[:,None]; return data(w*A_(R),f,CM[0])
MS=[sq((1,1,1),2.7,k) for k in range(5)]; MN=[lump(80+k,1.,NM_[0],.10 if k<3 else .22,3) for k in range(5)]
ROW=[(.36,.62),(.42,.52),(.48,.46),(.54,.42),(.62,.36),(.72,.30),(.84,.24),(.96,.19),(1.05,.15),(1.12,.13)]; C=[]; zc=ZB+.10
for j,(w,h) in enumerate(ROW):
    zc+=h*.98/1.; n=int(8.6/w)+1
    for i in range(n):
        for y in ((0,1.0) if j<3 else (0,)):
            x=(i-(n-1)/2)*w*1.0*2*.5*1.02+(j%2)*w*.5+(w*.4 if y else 0)
            if abs(x)>4.6: continue
            o=inst(MS[(i+j)%5]); q=inst(MN[(i*3+j)%5]); [setattr(a.material_slots[0],'link','OBJECT') for a in (o,q)]; C.append(dict(o=o,n=q,p=A_([x,y,zc-h*.5]),w=w*.515,h=h*.53,j=j,u=r.uniform(),rt=r.uniform(-1,1,3),d=math.hypot(x-.1,(zc-ZB)*1.15),y=y))
# floor (basement membrane): two halves that open
fm=F_('bsm',(.98,.88,.66),bump=.2,coat=.4); FL=[inst(tubed(np.c_[np.linspace(0,7,70),0*np.linspace(0,7,70)-1.0,.05*np.sin(np.linspace(0,7,70)*2)],.075,fm,10),(0,0,ZB)) for _ in (0,1)]; FL2=[inst(data(np.stack(np.meshgrid(np.linspace(0,7,30),np.linspace(-1.,4.4,20),[0.],indexing='ij'),-1).reshape(-1,3),grid(30,20),fm),(0,0,ZB)) for _ in (0,1)]
cm=F_('co',(.88,.66,.58),rough=.5,nscale=5,coat=.1)
for i in range(38): t=np.linspace(-7,7,60); tube(np.c_[t,0*t+r.uniform(-.3,2.4),r.uniform(-6.2,-2.0)+.18*np.sin(t*r.uniform(.5,1.2)+i*2)],r.uniform(.025,.06),cm,7)
LV_=Tube(x=(-7.5,7.5),z=-4.75,y=-.1,wall=.09,m=F_('lyi',(.96,.90,.72),bump=.25,coat=.3),m2=F_('lyw',(.90,.84,.60),bump=.25,coat=.35)); LV_.set(lambda x:.78+.05*np.sin(x*1.3)); LC=[(lymphocyte(.24,60+i),i/4.,r.uniform(-.3,.3)) for i in range(4)]
bad=[c for c in C if c['j']<4 and abs(c['p'][0]-.1)<1.25 and c['y']==0]; bad.sort(key=lambda c:(c['p'][2],abs(c['p'][0]))); IV=[]; 
for i in range(26): o=inst(MS[i%5]); q=inst(MN[3+i%2]); [setattr(a.material_slots[0],'link','OBJECT') for a in (o,q)]; o.material_slots[0].material=CM[-1]; q.material_slots[0].material=NM_[-1]; IV.append((o,q,i))
EN=spread(26,((-.95,1.25),(-1.15,-.35),(-4.0,-1.75)),.47,9); EN=EN[np.argsort(-EN[:,2])]
sm_=ball(F_('smo',(.16,.13,.12),rough=.6),2); SK=[(inst(sm_),r.uniform(-3.4,3.4),r.uniform(),r.uniform(.03,.07),r.uniform(0,6)) for _ in range(90)]; ZT=zc
def frame(f):
    for c in C:
        t0=22+20*c['d']+10*c['u']; k=ss(f,t0,t0+40) if c['d']<4.3 else 0; k=k*(1 if c['d']<3.6 else .5); l=int(round(k*(NK-1))); big=1+.10*k; w,h=c['w'],c['h']; m=(w*h)**.5*1.24; w2=w*(1-k)+m*(1+.25*c['rt'][0])*k; h2=h*(1-k)+m*(1+.25*c['rt'][1])*k; br=.05*k*math.sin(f*.09+c['u']*6)
        p=c['p']+k*A_([.10*c['rt'][1],-.10*abs(c['rt'][2]),.10*c['rt'][2]]); put(c['o'],p,(0,.7*k*c['rt'][0]+br,0)); c['o'].scale=(w2,.42,h2); c['o'].material_slots[0].material=CM[l]
        ns=min(w,h)*(.62 if c['j']<6 else .75); n1=ns*(1-k)+m*(.62+.16*c['rt'][2])*k; put(c['n'],p+A_([0,-.40,0]),(c['u']*3,.7*k*c['rt'][0],0)); c['n'].scale=(n1*(1+(1.1 if c['j']>4 else 0)*(1-k)),n1*.45,n1); c['n'].material_slots[0].material=NM_[l]
    op=ss(f,118,142); 
    for g in (FL,FL2):
        for o,sg in zip(g,(-1,1)): o.scale=(sg,1,1); o.location=(.15+sg*.95*op,0,ZB-.0*op); o.rotation_euler=(0,sg*.10*op,0)
    for o,q,i in IV:
        t0=122+1.9*i; k=ss(f,t0,t0+30); st=A_([.15+.55*math.sin(i*2.4),-.75,ZB+.35]); e=EN[i%len(EN)]; p=st*(1-k)+e*k+A_([0,-.15*math.sin(np.pi*k),0])
        if i in (0,3,6,9): t1=166+3*(i//3); k2=ss(f,t1,t1+20); v=A_([.3+.25*i/3+1.5*ss(f,t1+12,t1+40),-.55,-4.70]); p=p*(1-k2)+v*k2
        s=ss(f,t0-4,t0+6)*.30; put(o,p,(0,i+.02*f,0)); o.scale=(s*1.1,s*.9,s*(1+.35*math.sin(np.pi*k))); put(q,p+A_([0,-.90*s,0]),(i,i,0)); q.scale=(s*.62,s*.35,s*.62); hide(o,f<t0-4); hide(q,f<t0-4)
    for c,u,dz in LC: kk=(u+f/170.)%1; c.at((-5+10*kk,-.35,-4.75+dz),(0,f*.03,0))
    for o,x,u,s,ph in SK: q=(f/44.+u); kk=q%1; put(o,(x+.2*math.sin(ph+3*kk),-.8,7.2-(7.2-ZT-.1)*min(1,kk*1.25)),s=s*(1-ss(kk,.8,1))*(1-ss(f,56,86))+1e-3,hide=f>86)
