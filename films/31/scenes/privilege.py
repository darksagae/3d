# cells of the hair root normally show no flags; T cells pass. Then the flags come up, with a danger signal, and a killer T cell stops. 0..230
exec(open(HERE+'/lib.py').read()); r=R3(5); Y0=-1.; collagen(16,(-5.5,5.5),(1.4,2.6),(-6,5),3,r=(.015,.05),col=(.50,.30,.28))
FB=[]; XB=(-2.55,0.,2.55); HC=[]
for i,x in enumerate(XB):
    c=Cell(1.27,40+i,mem=F_('fom',(.72,.44,.50),bump=.35,nscale=5),cyt=F_('foc',(.90,.64,.64),rough=.55,bump=.3,coat=.1),nuc=((.02,-.05,.46,.44,i),),gran=((F_('mel',(.22,.10,.07),coat=.4),26,.04,.075),),rough=.035); FB.append((c,x))
    for an in (30,52,74,96,118,140):
        t=math.radians(an+3*i); e=flag(1,(.98,.24,.20),par=c.e); HC.append((e,A_([1.25*math.cos(t),-.38,1.25*math.sin(t)]),np.pi/2-t,i,an,0))
    for an in (41,85,129):
        t=math.radians(an+3*i); e=empty(); e.parent=c.e; inst(beads([[0,0,-.1],[0,0,.05],[-.05,0,.18],[.06,0,.24],[0,0,.32]],[.05,.05,.08,.08,.07],glow('dng',(.72,.42,.98),.35),l=2),par=e); HC.append((e,A_([1.25*math.cos(t),-.38,1.25*math.sin(t)]),np.pi/2-t,i,an,1))
# ordinary skin cells above: they always show their flags
UP=[]
for i,x in enumerate((-3.1,-1.05,1.05,3.1)):
    c=Cell(1.0,50+i,mem=F_('kom',(.90,.60,.52),bump=.35,nscale=5),cyt=F_('koc',(.97,.78,.68),rough=.55,bump=.3,coat=.1),nuc=((0,.1,.38,.36,i),),rough=.03); UP.append((c,x))
    for an in (-150,-122,-90,-58,-30): t=math.radians(an); e=flag(1,(.98,.82,.30),par=c.e); put(e,(.98*math.cos(t),-.38,.98*math.sin(t)),(0,np.pi/2-t,0),.95)
rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); T=[]
for j in range(6):
    c=lymphocyte(.74,30+j,col=(.40,.58,.80) if j<4 else (.34,.66,.70)); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.74,(0,np.pi/2-a,0),.75,par=c.e) for a in np.arange(14)*2*np.pi/14]; T.append(c)
gz=ball(glow('gzm',(.98,.34,.22),.7),2); GZ=[(inst(gz),r.uniform(),r.normal(0,1,3),i%2) for i in range(60)]
view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120
    for c,x in FB: c.at(A_([x,-.9,-2.55+.03*math.sin(a+x)]),(0,.02*math.sin(a+x),0))
    for c,x in UP: c.at(A_([x,-.9,4.15+.03*math.sin(a+x)]),(0,.02*math.cos(a+x),0))
    for e,p,ro,i,an,k in HC:
        t0=100+(an-30)*.14+[14,0,22][i]+(16 if k else 0); g=ss(f,t0,t0+26); put(e,p,(0,ro+.05*math.sin(a+an),0),max((.95 if k==0 else 1.05)*g,.001)); hide(e,g<.01)
    for j in range(4): x=-5.2+(f-(-62+44*j))*.080; c=T[j]; c.at(A_([x,-1.0,.62+.22*math.sin(x*1.1+j)]),(0,.035*(f)+j,0)); hide(c.e,not -5.3<x<5.3)
    for j,(t0,xe) in enumerate(((112,.05),(134,2.35))):
        k=ss(f,t0,t0+62); c=T[4+j]; c.at(A_([-5.2*(1-k)+xe*k,-1.0-.35*(1-k)*k*4*j,.62+.20*math.sin(6*k)-.02*k]),(0,-2.6*(1-k),0),sc=1+.10*ss(f,t0+62,t0+76)); hide(c.e,k<=0)
    for o,u,v,j in GZ:
        t0=(112,134)[j]+66; xe=(.05,2.35)[j]; g=(f-t0)/34.-u; q=g%1; put(o,(xe+.20*v[0],-1.45,.10-1.35*q+.05*v[2]),s=.05*min(1,8*q,5*(1-q))+1e-4,hide=g<0)
