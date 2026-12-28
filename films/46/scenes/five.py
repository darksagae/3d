# the five hepatitis viruses, drawn to the same scale. A and E naked; B cut open; D wears the coat of B; C with its own coat. loop 0..119
exec(open(HERE+'/lib.py').read()); rb=LoopRed(8,(-20,20),(17,24),(-15,14),4.6,120,5); view=std((.3,-14.2,.5),(0,0,-.55),fs=.28); E5=[]
a=empty((-1.55,0,3.25)); shellbeads(162,.70,.105,F_('hav',(.56,.36,.70),bump=.25,nscale=9,coat=.35),a); inst(ball(F_('hav2',(.40,.24,.54)),4),par=a,s=.68); E5.append(a)
h=empty((1.6,0,3.15)); inst(ball(F_('hev2',(.24,.42,.26)),4),par=h,s=.66); shellbeads(90,.70,.10,F_('hev',(.42,.64,.36),bump=.25,nscale=9,coat=.35),h,s=(1,1,1.9)); E5.append(h)
B=hbv(1.08); B['e'].location=(-1.35,-.2,.72); E5.append(B['e'])
d=empty((1.62,0,.85)); coat(.90,d,.22,130); r=R3(4); u=np.linspace(0,2*np.pi,160); inst(tubed(np.column_stack([.50*np.cos(u),.05*np.sin(u*11),.17*np.sin(u)+.05*np.sin(u*13)]),.032,RNm(),7),par=d,r=(0,.5,0)); dg=F_('dag',(.70,.40,.66),bump=.3,coat=.35)
for i in range(16): t=i/16*2*np.pi; inst(blob(dg,4,.085,i+1),(.52*np.cos(t)*np.cos(.5)+.24*np.sin(t)*np.sin(.5),-.03+.08*np.sin(i*2.),.24*np.sin(t)*np.cos(.5)-.52*np.cos(t)*np.sin(.5)),par=d)
E5.append(d)
c=empty((.1,-.1,-1.85)); coat(1.28,c,.22,120,F_('e12',(.80,.34,.40),bump=.3,nscale=7,coat=.35),F_('lipd',(.86,.66,.60),bump=.2,nscale=7,coat=.3),.125); ic=core(.72,c,.18,120,dna=False,pol=False)
for o,_ in ic['B']: o.data.materials[0]=F_('hcc',(.86,.62,.36),bump=.25,nscale=9,coat=.35)
q=R3(8); u=np.linspace(0,1,260); w=np.column_stack([.42*np.sin(u*19+.4)*np.cos(u*7),-.05+.12*np.sin(u*23),.42*np.sin(u*13)*np.cos(u*5+1)]); inst(tubed(w,.028,RNm(),7),par=c); E5.append(c); P0=[tuple(o.location) for o in E5]
def frame(f):
    a=2*np.pi*f/120; rb.go(f)
    for i,o in enumerate(E5): cutv=i>=2; put(o,A_(P0[i])+.07*A_([math.sin(a+i*1.3),0,math.cos(a+i*2.1)]),(.10*math.sin(a+i),.10*math.cos(a+i*1.7)-.10*math.cos(i*1.7),(.26*math.sin(a+i*.8) if cutv else a)))
