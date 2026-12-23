# stomach wall as a painted section. ulcer depth U (0..1.6), infl 0..1, thin mucus
def lum(x,y,s):
    p=1.55*s.get('pit',1); z=-.05+.10*np.sin(x*.9)+.06*np.sin(y*1.3); u=(x/1.02)%1; pit=np.exp(-((u-.5)/.085)**2)*.95; ry=np.exp(-(((y+1.3)%1.02-.0)/.20)**2)+np.exp(-(((y+1.3)%1.02-1.02)/.20)**2); w=s.get('U',0); r=np.sqrt((x-.1)**2+((y+1.3)*.9)**2); cr=1/(1+np.exp((r-1.75+.05*np.sin(5*x))/.09)); return z-pit*np.clip(ry,0,1)*(1-cr*min(1,w*3))-w*3.0*cr
def wall(s):
    U,I=s.get('U',0),s.get('I',0)
    def col(x,z,d):
        z0=-.05+.10*np.sin(x*.9); D=z0-z; n=nz(np.column_stack([x,z]),4,3); n2=nz(np.column_stack([x,z]),11,4); u=(x/1.02)%1; k=np.abs(u-.5); c=np.tile(A_([.88,.58,.52]),(len(x),1))*(1+.05*n[:,None])
        gl=(D<3.35)*(k<.30+.03*np.sin(D*5)); c=paint(c,(D<3.35),(.90,.66,.60)); c=paint(c,gl,(.80,.46,.44)); cyx=np.sin(D*17+(k>0)*np.sign(u-.5)*1.); c=paint(c,gl*(D>1.1)*(D<2.35)*(k>.07)*(np.abs(cyx)>.35),(.92,.52,.44)); c=paint(c,gl*(D>2.35)*(k>.06),(.52,.40,.64)); c=paint(c,(k<.05)*(D<3.2)*(D>.8),(.96,.84,.78)); c=paint(c,gl*(D<1.1)*(k>.09),(.94,.74,.66)); nk=((k-.20)/.055)**2+(((D*2.7)%1-.5)/.24)**2<1; c=paint(c,gl*nk*(D>.2),(.36,.14,.34))
        c=paint(c,(D>3.35)*(D<3.62),(.60,.17,.15)); c=paint(c,(D>3.62)*(D<4.9),A_([.92,.76,.66])); c=paint(c,(D>3.62)*(D<4.9)*(np.sin(x*3+8*D+1.5*n)>.75)*.5,(.98,.88,.80)); c=paint(c,(D>4.9),(.64,.20,.17)); c=paint(c,(D>4.9)*(np.sin(D*26+1.2*n)>.3)*.5,(.76,.32,.27)); c=paint(c,(D>4.9)*(np.abs(D-5.6)<.05),(.90,.66,.56))
        inf=I*np.exp(-np.abs(D-.9)/1.6)*(D<3.4); c=paint(c,inf*.45,(.86,.20,.20)); c=paint(c,inf*(n2>1.05),(.30,.12,.40))
        if U>0: r=np.abs(x-.1); m=(r<1.95); c=paint(c,m*(d<.13),(.90,.84,.62)); c=paint(c,m*(d>=.13)*(d<.34),(.62,.16,.16)); c=paint(c,m*(d>=.34)*(d<.75)*(np.sin(x*13+n)>.55),(.80,.10,.10)); c=paint(c,m*(d>=.75)*(d<1.05)*.7,(.90,.80,.74))
        return c
    def top(x,y,z): c=np.tile(A_([.90,.50,.44]),(len(x),1))*(1+.06*nz(np.column_stack([x,y]),4,2)[:,None]); u=np.abs((x/1.02)%1-.5); c=paint(c,(u<.09)*.6,(.62,.20,.18)); c=paint(c,.35*I,(.88,.16,.15)); r=np.sqrt((x-.1)**2+((y+1.3)*.9)**2); return paint(c,(U>.03)*(r<1.72),(.92,.84,.62))
    return section((-6.3,6.3),lambda x,y:lum(x,y,s),-6.0,col,topf=top,nx=640,nz_=420,ny=130,hole=s.get('hole'))
_mu=[]
def mucus(s,h=.8,f=0,al=.30):
    for o in _mu: bpy.data.objects.remove(o)
    _mu.clear(); m=see('muc',(.80,.90,.76),al,rough=.12,coat=.8); X=np.linspace(-6.3,6.3,260); Y=np.linspace(-1.3,3.8,60); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); r=np.sqrt((Xg-.1)**2+(Yg+1.3)**2); w=min(1,s.get('U',0)*3); k=h*(1-w*np.exp(-(r/2.0)**6)); t=np.maximum(lum(Xg,Yg,dict(U=0)),-.05)+k+.05*np.sin(Xg*2+f*.03)*np.sin(Yg*2)+0; t=np.where(k<.05,-20,t); Z=np.linspace(0,1,14); Xf,Zf=np.meshgrid(X,Z,indexing='ij'); lo=np.where(k[:,:1]<.05,-20,lum(Xf,np.full_like(Xf,-1.3),s)); hi=np.where(k[:,:1]<.05,-20,t[:,:1])
    kp=lambda G,V:G[(V[G][:,:,2]>-15).all(1)]; V=np.stack([Xg,Yg,t],-1).reshape(-1,3); _mu.append(obj(V,kp(grid(260,60)[:,::-1],V),m)); V=np.stack([Xf,np.full_like(Xf,-1.31),lo+(hi-lo)*Zf],-1).reshape(-1,3); _mu.append(obj(V,kp(grid(260,14),V),m))
def pylori(L=.55,R=.075):   # curved body with a tuft of flagella
    t=np.linspace(-1,1,60); a=t*3.4; e=empty(); inst(tubedr(np.column_stack([t*L,.10*L*np.cos(a),.24*L*np.sin(a)]),R*np.sqrt(np.clip(1-np.abs(t)**8,.01,1)),F_('hp',(.20,.50,.42),bump=.25,nscale=9,coat=.3),12),par=e); FL=[]
    for i in range(5): u=np.linspace(0,1,40); b=i/5*2*np.pi; FL.append(tube(np.column_stack([-L-u*L*1.5,.10*L*np.cos(-3.4)+(.03+.30*u)*L*np.cos(b)+.07*L*np.sin(u*13+i),.24*L*np.sin(-3.4)+(.03+.30*u)*L*np.sin(b)+.07*L*np.cos(u*13+i)]),.013*L/.5,F_('hpf',(.56,.80,.66),coat=.3),6,e))
    return e,FL
hplus=lambda s=.05:ball(F_('hpl',(.98,.86,.14),rough=.3,coat=.4,mottled=.05),2,(s,s,s))
class Acid:
    def __init__(s,n,seed=3): r=R3(seed); me=hplus(); s.o=[(inst(me),r.uniform(-4.5,4.5),r.uniform(-1.7,2),r.uniform(1.1,5.6),r.uniform(0,6,3)) for _ in range(n)]
    def go(s,f,k=1.,lo=None): 
        for i,(o,x,y,z,ph) in enumerate(s.o): put(o,(x+.25*math.sin(f*.05+ph[0]),y,z+.25*math.sin(f*.06+ph[1])),hide=i>k*len(s.o))
