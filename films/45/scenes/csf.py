# where brain fluid is made: blood below, a tight wall of cells, clear fluid above. 0-60. Bacteria come, the zips open, neutrophils and protein flood in, the sugar disappears. 70-200
exec(open(HERE+'/lib2.py').read()); r=R3(8); view=std((.3,-13.6,1.6),(0,0,-.35),fs=2.8); wall((.13,.17,.25),5.); ZV=-3.15; TB=Tube(x=(-7.5,7.5),z=ZV,y=0,wall=.13,m=F_('ti',(.80,.32,.28),bump=.3)); TB.set(lambda x:1.12+0*x); RB=LoopRed(5,(-6,6),(-.2,.3),(ZV-.5,ZV+.5),.50,120,4); fibres(8,(-.9,2),(-1.95,-1.8),4)
ep=F_('epm',(.80,.52,.60),bump=.3,coat=.3); ec=F_('epc',(.95,.76,.74),rough=.5,bump=.35,nscale=5,mottled=.15); v,fF=ico(5); sq=v/((np.abs(v)**5).sum(1)**.2)[:,None]; nu=ball(F_('epn',(.46,.22,.46),bump=.3),4,(1,.5,1)); EC=[]
for i in range(9):
    for y in (0,1.35,2.7): e=empty(); inst(data(sq*A_([.54,.62,.66])*(1+.02*nz(v,3,i))[:,None],fF,ep if y else ec),par=e); (inst(nu,(.03*(i%3),-.52,-.10),s=.24,par=e),[inst(tubedr([[0,0,0],[0,0,.13],[0,0,.24]],[.045,.045,.02],ep,7),(-.42+.105*j,-.45,.62+.02*math.sin(j)),par=e) for j in range(9)]) if y==0 else 0; EC.append((e,(i-4)*1.12,y))
zp=ball(F_('zp',(.98,.90,.50),coat=.5),2); ZP=[(inst(zp,s=.055),i,j) for i in range(8) for j in range(5)]
alm=albumin(.32); wt=water(.050); gl=hexring(.085,F_('gluc',(.95,.93,.86),coat=.4)); rod=[rodd(.18,.075,F_('bac%d'%i,c,coat=.4),.0) for i,c in enumerate(((.40,.62,.32),(.52,.66,.28)))]
AL=[(inst(alm),p,r.uniform(0,6,3),i,r.uniform(),A_([r.uniform(-3.5,3.5),r.uniform(-1.3,-.7),r.uniform(-.1,4.8)])) for i,p in enumerate(spread(34,((-3.9,3.9),(-.95,-.5),(ZV-.9,ZV+.9)),.46,7))]; WT=[(inst(wt),A_([r.uniform(-3.8,3.8),r.uniform(-1.3,.8),r.uniform(-.3,5.2)]),r.uniform(0,6,3)) for _ in range(90)]; GL=[(inst(gl),A_([r.uniform(-3.7,3.7),r.uniform(-1.3,.3),r.uniform(-.2,5.1)]),r.uniform(0,6,3),r.uniform()) for _ in range(34)]
BC=[(inst(rod[i%2]),p,r.uniform(0,6,3),r.uniform()) for i,p in enumerate(spread(40,((-3.6,3.6),(-1.3,.4),(.1,4.9)),.6,3))]; NE=[(neutrophil(.50,50+i),A_(p),t0,g) for i,(p,t0,g) in enumerate((((-2.6,-.95,1.5),92,1),((.2,-.95,3.0),106,4),((2.6,-.95,1.7),118,6),((-1.2,-.95,.6),134,3),((1.5,-.95,.35),148,5)))]
def frame(f):
    w=f*.05; RB.go(f); op=ss(f,84,120); gap=lambda i:(i-3.5)*1.12
    for e,x,y in EC: e.location=(x,y,-1.05+.0*op); e.scale=(1-.24*op,1,1+.04*op)
    for o,i,j in ZP: k=ss(f,82+3*i,96+3*i); put(o,(gap(i)+.0*k,-.62,-1.05+.12*(j-2)-1.0*k*0),s=.055*(1-k)+1e-3,hide=k>.98)
    for o,p,rt,i,u,tg in AL:
        x=(p[0]+3.9+7.8*f/120.)%7.8-3.9; q=A_([x,p[1],p[2]]); s=min(1,6*(3.9-abs(x))+.01)
        if i%5:
            t0=98+70*u; k=(f-t0)/36.
            if k>0: x0=(p[0]+3.9+7.8*t0/120.)%7.8-3.9; g=min(range(8),key=lambda a:abs(gap(a)-x0)); k1,k2=sm(min(1,k*2)),sm(min(1,max(0,k*2-1))); q=(A_([x0,p[1],p[2]])*(1-k1)+A_([gap(g),-.85,-1.1])*k1)*(1-k2)+(tg+.1*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]))*k2; s=1
        put(o,q,rt+A_([0,w,0]),s=s)
    for o,p,rt in WT: put(o,p+.12*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]),rt+A_([0,w,0]))
    for o,p,rt,u in GL: put(o,p+.12*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]),(0,rt[1]+w,0),s=1-ss(f,100+60*u,116+60*u)*(u<.82)+1e-3)
    for o,p,rt,u in BC: a=ss(f,62+44*u,84+44*u); put(o,p+A_([0,0,2.5*(1-a)*(1 if p[2]>2 else 1)])+.12*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]),rt+A_([0,.4*math.sin(w+rt[2]),0]),s=a+1e-3,hide=a<=0)
    for c,p,t0,g in NE: k=ss(f,t0-20,t0); k2=ss(f,t0,t0+30); a=A_([gap(g)-2.2,-.9,ZV+.4]); b=A_([gap(g),-.95,-1.9]); q=(a*(1-k)+b*k)*(1-k2)+p*k2; z=math.sin(np.pi*k2); c.deform(lambda V:V*A_([1-.45*z,1,1+.5*z])); c.at(q+.05*A_([math.sin(w+t0),0,math.cos(w+t0)]),(0,.2*math.sin(w+t0),0),sc=ss(f,t0-28,t0-14)+1e-3); hide(c.e,f<t0-28)
