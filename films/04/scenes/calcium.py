# membrane of a muscle cell in the artery wall: calcium channels. 0-79 open, calcium runs in; 60-110 amlodipine sits in the channel; 120-200 closed
M_=Mem(h=.17,r=.088,col=(.80,.50,.30)); r=R3(5); pa=F_('ca',(.36,.44,.60),bump=.3,nscale=7,coat=.35); pb_=F_('cb',(.50,.58,.72),bump=.3,nscale=7,coat=.35); C=[]
for x,y in ((-1.95,-.95),(.15,-.90),(2.25,-.80),(-.95,1.25),(1.35,1.6),(-3.2,1.6),(3.4,1.4)):
    e=empty((x,y,-.17)); H=[]
    for q in range(4):        # four parts around one pore
        a=np.pi/4+q*np.pi/2; h=empty((0,0,0)); h.parent=e; inst(beads([[.33*math.cos(a),.33*math.sin(a),zz] for zz in (.46,.16,-.16,-.48)]+[[.50*math.cos(a+.25),.50*math.sin(a+.25),zz] for zz in (.60,.05,-.55)],[.19,.20,.20,.18,.17,.19,.17],pa if q%2 else pb_),par=h); H.append((h,a))
    C.append((e,H,x,y))
ca=ball(F_('cal',(.16,.55,.98),rough=.2,coat=.7,mottled=.05),3,(.10,)*3); I=[(inst(ca),i,u,r.normal(0,1,3)) for i in range(len(C)) for u in (np.arange(9)+.5)/9]
FR=[(inst(ca),r.uniform(0,1),r.uniform(-1.3,3.2),r.uniform(.8,4.6),r.uniform(0,6,3)) for _ in range(75)]; IN=[(inst(ca),r.uniform(-4.5,4.5),r.uniform(-1.2,3.),r.uniform(-4.,-1.5),r.uniform(0,6,3)) for _ in range(6)]
# muscle threads inside the cell, they slide together while calcium is there
act=F_('act',(.86,.52,.26),bump=.25,nscale=9,coat=.25); myo=F_('myo',(.52,.10,.12),bump=.3,nscale=8,coat=.25); at=tubed(np.array([[x_,0,0] for x_ in np.linspace(0,2.6,12)]),.055,act,10); mt=tubed(np.array([[x_,0,0] for x_ in np.linspace(-1.15,1.15,12)]),.10,myo,12); TH=[]
for x0 in (-3.1,0.,3.1):
    for z0,y0 in ((-2.0,.2),(-2.6,.5),(-3.2,.3)): TH.append((inst(mt),x0,z0,y0,0)); [TH.append((inst(at),x0,z0+dz,y0,s)) for s in (-1,1) for dz in (-.20,.20)]
dm=glow('aml',(.98,.62,.10),.35); d2=F_('aml2',(.92,.90,.40),coat=.4); q6=np.arange(6)/6*2*np.pi; D1=beads(np.column_stack([.15*np.cos(q6),.15*np.sin(q6),0*q6]),[.088]*6,dm,l=2); D2=beads([[0,0,.16],[.05,0,.30],[-.10,.06,.40],[.16,0,.40],[.0,0,-.13]],[.09,.085,.075,.075,.09],d2,l=2); DD=[]
for i in range(len(C)): e=empty(); inst(D1,par=e); inst(D2,par=e); DD.append((e,i,r.normal(0,1,3)))
view=std((.9,-11.8,2.9),(.05,0,-.30),lens=39)
def frame(f):
    g=0.
    for i,(e,H,x,y) in enumerate(C):
        lk=ss(f,84+i*4,104+i*4); g+=lk/len(C)
        for h,a in H: o=.10*(1-lk)-.09*lk; h.location=(o*math.cos(a),o*math.sin(a),0)
    for o,i,u,v in I:
        e,H,x,y=C[i]; k=(u+f/80.)%1; t0=f-k*80.; ok=t0<44+i*4 or k>.5 and t0<60+i*4      # the last ones pass before the drug closes the pore
        if k<.45: q=sm(k/.45); p=A_([x+.9*v[0]*(1-q),y-.5*(1-q)*abs(v[1]),2.4-1.75*q])
        elif k<.60: p=A_([x,y-.02,.65-1.55*(k-.45)/.15])
        else: q=(k-.60)/.40; p=A_([x+.7*v[0]*q,y-.3*q,-.90-1.7*q])
        put(o,p,v,s=max(1e-3,min(1.,9*k,7*(1-k))),hide=not ok)
    for o,x,y,z,ph in FR: q=(x+f/160.)%1; put(o,(-5.2+10.4*q,y,z+.12*math.sin(2*np.pi*f/40+ph[0])),ph,s=max(1e-3,min(1,12*q,12*(1-q))))
    for o,x,y,z,ph in IN: put(o,(x+.10*math.sin(2*np.pi*f/40+ph[0]),y,z+.1*math.cos(2*np.pi*f/40+ph[1])),ph)
    rl=ss(f,112,180); d=.62*rl
    for o,x0,z0,y0,s in TH: put(o,(x0+(0 if s==0 else s*(.12+d)),y0,z0),(0,0,0 if s>=0 else np.pi))
    for e,i,v in DD: _,H,x,y=C[i]; a=ss(f,40,60); q=ss(f,58+i*4,96+i*4); p0=A_([x-2.6+.4*v[0],y-.3,3.4+.3*v[1]+2.4*(1-a)]); put(e,p0*(1-q)+A_([x,y-.02,.18])*q,(.3*(1-q)*math.sin(f*.1+i),(1-q)*(f*.06+i),0),s=1.25); hide(e,f<41)
