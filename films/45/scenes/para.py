# inside a liver cell. Paracetamol (pale) gets a tag and leaves; a part turns into a red poison; green guards (glutathione) catch it. 0-60. The guards run out, the poison hits the mitochondria, they swell and break. 60-140. The antidote brings new guards. 145-215
exec(open(HERE+'/lib2.py').read()); r=R3(8); view=std((.3,-13.4,1.6),(0,0,-.35),fs=2.8); wall((.62,.33,.24),3.6)
def mito(sd):   # opened at the front, with inner folds
    e=empty(); v,f=ico(5); v=v*A_([1.12,.62,.60])*(1+.03*nz(v,3,sd))[:,None]; k=v[:,1]>-.12; F=f[k[f].all(1)]; o=obj(v,F,F_('mto%d'%sd,(.66,.26,.22),bump=.25,coat=.35)); o.parent=e; i=obj(v*.90,F[:,::-1],F_('mti%d'%sd,(.86,.50,.36),bump=.2,coat=.3)); i.parent=e; cr=[]
    cm=F_('mtc%d'%sd,(.78,.34,.26),bump=.2,coat=.35)
    for j,x in enumerate(np.linspace(-.80,.80,8)): h=.50*math.sqrt(max(.05,1-(x/1.05)**2)); sg=1 if j%2 else -1; z=np.linspace(sg*h,-sg*h*.45,20); cr.append(inst(tubedr(np.c_[x+.04*np.sin(z*7),0*z-.10,z],.055,cm,8),par=e))
    a=np.linspace(0,2*np.pi,90); rm=inst(tubedr(np.c_[np.cos(a)*1.08,0*a-.12,np.sin(a)*.57],.055,F_('mto%d'%sd),8),par=e); return e,o,i,cr
MT=[(mito(40+i),A_(p),a) for i,(p,a) in enumerate((((-1.75,-.4,2.05),.35),((1.75,-.4,1.35),-.3),((-1.55,-.4,-.75),-.25),((1.6,-.4,-1.75),.4),((-1.5,-.4,-3.25),.1)))]
fg=[beads(fib(5)*.16,.12,F_('mto%d'%(40+i)),l=2) for i in range(5)]; FR=[(inst(fg[i%5]),i%5,fib(9)[i//5]) for i in range(45)]
pc=beads(A_([[-.22,0,0],[-.10,0,.07],[-.10,0,-.07],[.03,0,.07],[.03,0,-.07],[.14,0,0],[.27,0,.05],[.37,0,-.02]]),A_([.065]+[.07]*5+[.06,.065]),F_('pcm',(.95,.92,.88),coat=.5),l=2); px=beads(A_([[-.22,0,0],[-.10,0,.07],[-.10,0,-.07],[.03,0,.07],[.03,0,-.07],[.14,0,0],[.27,0,.05],[.37,0,-.02]]),A_([.10]+[.08]*5+[.06,.065]),F_('npq',(.90,.10,.08),coat=.6),l=2); tg=hexring(.10,F_('gluc',(.72,.82,.95),coat=.4)); gs=beads(A_([[-.18,0,.03],[-.06,0,-.03],[.06,0,.03],[.18,0,-.03],[.02,0,.17]]),A_([.09,.09,.09,.09,.075]),F_('gsh',(.36,.70,.38),coat=.5),l=2); nac=beads(A_([[-.08,0,0],[.06,0,.03],[.10,0,.16]]),.10,F_('nac',(.36,.60,.95),coat=.6),l=2)
G0=spread(40,((-3.5,3.5),(-1.5,-1.0),(-4.3,4.6)),.72,3); GS=[(inst(gs),p,r.uniform(0,6),i/40.) for i,p in enumerate(G0)]
P1=[]   # tagged and leaving
for i in range(26): e=empty(); inst(pc,par=e); P1.append((e,inst(tg,(-.34,0,0),par=e),r.uniform(),r.uniform(-3,3),r.uniform(-3.5,3.8),r.uniform(0,6)))
P2=[(inst(pc),inst(px),i/44.,A_([r.uniform(-3.2,3.2),-1.2,5.6]),r.uniform(0,6),i) for i in range(44)]; NA=[(inst(nac),r.uniform(),r.uniform(0,6)) for _ in range(40)]
def frame(f):
    w=f*.05; D=[ss(f,78+9*j,118+9*j) if j in (0,2,3) else .42*ss(f,90,120)*(1-ss(f,170,212)) for j in range(5)]
    for j,((e,o,i,cr),p,a) in enumerate(MT):
        d=D[j]; br=ss(d,.80,1) if j in (0,2,3) else 0; put(e,p+.05*A_([math.sin(w+j),0,math.cos(w+j)]),(0,a,0),s=(1+.22*d)*(1-br)+1e-3,hide=br>.98)
        for n,c in (('mto',(.66,.26,.22)),('mti',(.86,.50,.36)),('mtc',(.78,.34,.26))): ramp(F_('%s%d'%(n,40+j)),mixc(c,(.62,.52,.46),d*.8))
        for q in cr: q.scale=(1,1,1-.6*d)
    for o,j,n in FR: d=D[j]; b=ss(d,.78,1.) if j in (0,2,3) else 0; put(o,MT[j][1]+n*A_([1.15,.5,.8])*(.55+.45*b),n*4,s=(b*1.0+1e-3),hide=b<.02)
    for o,p,ph,u in GS:
        gone=ss(f,20+58*u,30+58*u); new=ss(f,156+40*u,168+40*u); q=p+.10*A_([math.sin(w+ph),0,math.cos(w+2*ph)]); put(o,q,(0,ph+w,0),s=(1-gone)+new*.999*(gone)+1e-3)
    for e,t,u,x,z,ph in P1:
        q=f/70.+u; k=q%1; g=ss(k,.35,.45); p=bez((x*.4,-1.3,5.8),(x,-1.3,z),(4.8 if x>0 else -4.8,-1.3,z-.8),k); put(e,p,(0,ph+2*k,0),s=min(1,9*k,9*(1-k))*(1-ss(f,196,214)*0)+1e-3); t.scale=(g+1e-3,)*3
    for a,b,u,p0,ph,i in P2:
        t0=4+112*u; k=ss(f,t0,t0+16); ch=ss(f,t0+12,t0+18); caught=u<.52; tgt=G0[int(min(39,u/.52*39))]+A_([.1,-.12,0]) if caught else MT[(0,2,3,1,4)[i%5]][1]+A_([.7*math.sin(i*2.),-.45,.35*math.cos(i*3.)]); k2=ss(f,t0+16,t0+30); mid=A_([p0[0]*.8,-1.3,2.8]); p=(p0*(1-k)+mid*k)*(1-k2)+tgt*k2; off=ss(f,t0+34,t0+50) if caught else ss(f,166+30*u*.8,186+30*u*.8); p=p+A_([(5. if p[0]>0 else -5.)*off,0,-.5*off]); vis=ss(f,t0-6,t0); hd=f<t0-6 or off>=1; put(a,p,(0,ph+f*.03,0),s=vis+1e-3,hide=hd or ch>.5); put(b,p,(0,ph+f*.03,0),s=1.1*vis,hide=hd or ch<=.5)
    for o,u,ph in NA: t0=146+44*u; k=(f-t0)/26.; tg_=G0[int(u*39)]; put(o,bez((tg_[0]*.5,-1.4,5.9),(tg_[0],-1.4,3),tg_,sm(min(max(k,0),1))),(0,ph+f*.05,0),s=min(1,max(0,6*k))*(1-ss(k,.85,1.1))+1e-3,hide=k<0 or k>1.1)
