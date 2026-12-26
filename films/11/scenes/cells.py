# blood film seen from the front (0-160). MODE=pale: normal cells are replaced, cell after cell, by small pale ones, some long like pencils. MODE=up: with iron, large new cells come and the film turns normal again
exec(open(HERE+'/lib.py').read()); UP=os.environ.get('MODE')=='up'; r=R3(14); nu,nv=60,30; X0,FF=SL.cell_grid(nu,nv); rr=np.hypot(X0[:,0],X0[:,1]); vm=vmat('film',rough=.42,bump=.18,ns=9,coat=.15)
def shape(R,flat,pen,sd):   # disc -> thin disc with a wide hollow; pen stretches it like a pencil
    V=X0.copy(); q=nz(V[:,:2],2.2,sd)*.05*(pen>0 or flat>.3); hol=1-.55*flat*np.exp(-(rr/.55)**2); V[:,2]*=hol*(1-.25*flat); V[:,:2]*=(1+q)[:,None]; V[:,0]*=1+1.05*pen; V[:,1]*=1-.52*pen; V=V*R; return np.column_stack([V[:,0],-V[:,2],V[:,1]])
def colr(pal,blue=0): c0=A_([.50,.012,.012]); c=np.tile(c0,(len(rr),1)); c=c*(1+.25*np.exp(-(rr/.45)**2))[:,None]; w=pal*sm((.80-rr)/.22); c=paint(c,.90*w,(.90,.62,.58)); c=paint(c,.35*pal,(.80,.36,.34)); return paint(c,.55*blue,(.44,.24,.50))
n=120; P,ks=pack(n,np.full(n,.62),(-3.6,3.6),(-6.6,6.6),4,it=300); CE=[]
for i in ks:
    h=r.uniform(); pen=float(r.uniform(.6,1.) if h<.16 else 0); R1=r.uniform(.38,.54); a=r.uniform(0,np.pi); o=cmesh(f'c{i}',shape(.62,0,0,i),FF,colr(0),vm); CE.append((o,P[i],r.uniform(-.25,.25),pen,R1,a,r.uniform(-.28,.28,2),r.uniform(),i,r.uniform(0,6),r.uniform(.75,1.)))
LY=lymphocyte(.66,4,l=5); put(LY.e,(1.35,.1,2.6)); PT=F_('plt',(.80,.58,.74),bump=.35,nscale=8); PLT=[(inst(ball(PT,3,(.17,.10,.14),b=.12,seed=i)),r.uniform(-3.4,3.4),r.uniform(-5,5.5)) for i in range(9)]
bgm=F_('gls',(.30,.13,.12),rough=.7,bump=.05,mottled=.08,coat=0); obj([[-14,1.6,-16],[14,1.6,-16],[14,1.6,16],[-14,1.6,16]],[[0,1,2,3]],bgm)
view=std((.35,-12.4,.9),(0,0,.0),fs=3)
def frame(f):
    for o,p,y,pen,R1,a,tl,h,i,ph,pal in CE:
        if np.hypot(p[0]-1.35,p[1]-2.6)<1.05: o.hide_render=True; continue
        t=ss(f,8+100*h,44+100*h); k=1-t if UP else t
        if UP: big=.10*math.sin(np.pi*t)+.05*(h>.5)*t; bl=math.sin(np.pi*t)*.9
        else: big=0; bl=0
        R=.62*(1-k)+R1*k+big; setv(o,shape(R,k,pen*k,i)); setc(o,colr(k*pal,bl)); put(o,(p[0]+.05*math.sin(f*.03+ph),y+.05*k,p[1]+.05*math.cos(f*.035+ph)),(tl[0],a+.05*math.sin(f*.02+ph),tl[1]))
    for o,x,z in PLT: put(o,(x,-.2,z+.03*math.sin(f*.04+x)))
