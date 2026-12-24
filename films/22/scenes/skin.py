# block of skin: horny layer, epidermis, dermis with small vessels; a splinter carries bacteria in. 0..120: redness and swelling grow
def zt(x,y): return 2.6+.10*np.sin(2.2*x+.3*y)+.05*np.sin(5*x)+SW*1.0*np.exp(-((x-.6)/2.2)**2-(y/2.6)**2)
def col(x,z,d):
    jn=1.05+.26*np.sin(3.1*x)+.12*np.sin(7*x+1); c=np.tile(A_([.86,.56,.44]),(len(x),1)); n=nz(np.column_stack([x,z]),4,3); c=c*(1+.07*n[:,None])
    ep=d<jn; cx=np.sin(x*17+np.floor(d*8)*2.1)*np.sin(d*25); c=paint(c,ep,A_([.84,.42,.32])*1.); c=paint(c,ep*(cx>.72),(.42,.16,.24)); c=paint(c,ep*(np.abs(d-jn)<.10)*(np.sin(x*24)>-.2),(.38,.13,.22)); c=paint(c,(d<.20)*(1.),(.90,.74,.58)); c=paint(c,(d<.20)*(np.sin(d*110+3*np.sin(x))>.4)*.5,(.72,.50,.36))
    fat=sm((d-4.6-.25*np.sin(x*1.7))/.3); gx=np.sin(x*4+np.floor((d)*2.2)*1.6)*np.sin(d*6.9); c=paint(c,fat,(.94,.76,.36)); c=paint(c,fat*(np.abs(gx)<.10),(.80,.52,.24)); red=RD*np.exp(-((x-.6)/2.4)**2)*(1-ep*.4)*(d>.2)*(1-fat*.6); return paint(c,red*.55,(.86,.12,.10))
def top(x,y,z): c=np.tile(A_([.86,.60,.46]),(len(x),1))*(1+.05*nz(np.column_stack([x,y]),5,2)[:,None]); return paint(c,RD*.6*np.exp(-((x-.6)/2.3)**2-(y/2.4)**2),(.90,.20,.16))
SW=RD=0.; S=[None,None]; view=std((2.2,-14.5,6.6),(.1,0,-.7),fs=1.6)
CLEAN=os.environ.get('CLEAN')   # CLEAN=1: healing, splinter and bacteria are gone
wd=F_('wood',(.44,.25,.10),rough=.7,bump=.6,nscale=7,coat=0); t=np.linspace(0,1,40); None if CLEAN else inst(tubedr(np.column_stack([2.9-2.5*t,-1.36+0*t,4.6-4.7*t]),.20*(1-t)**.5+.015,wd,10)); r=R3(1); B=[(cocci(R=.075),A_([r.normal(.45,.45),-1.42,r.normal(-.35,.45)]),r.uniform(0,6,3)) for _ in range(0 if CLEAN else 20)]
vs=F_('vs',(.70,.07,.06),coat=.4); vb=F_('vb',(.22,.20,.48),coat=.4); PX=[]
for z0,m,w,s in ((-1.7,vs,1.,1),(-2.35,vb,1.2,2)): x=np.linspace(-6,6,90); PX.append((np.column_stack([x,-1.34+0*x,z0+.22*np.sin(x*1.1+s)]),m,.17*w))
for x0 in np.arange(-5,5.4,1.02): a=np.linspace(0,1,40); PX.append((np.column_stack([x0+.20*np.sin(a*2*np.pi*.5)*np.where(a<.5,1,1)+.42*(a-.5),-1.34+0*a,-1.6+3.0*np.sin(np.pi*a)**.55]),vs,.055))
VO=[(tube(P,1.,m,10),P,m,rr) for P,m,rr in ()]; VV=[]
def frame(f):
    global SW,RD
    SW=.62*ss(f,30,110); RD=ss(f,18,85)
    for o in S+VV:
        if o: bpy.data.objects.remove(o)
    S[:]=section((-5.6,5.6),zt,-4.4,col,topf=top,nx=520,nz_=420); VV.clear(); k=1+.75*RD
    for P,m,rr in PX: V=P.copy(); up=SW*1.0*np.exp(-((V[:,0]-.6)/2.2)**2)*np.clip((V[:,2]+4.4)/7,0,1); V[:,2]+=up; VV.append(inst(tubedr(V,rr*(1+(k-1)*np.exp(-((V[:,0]-.6)/2.6)**2)),m,12)))
    for e,p,rt in B: put(e,p+.02*np.sin(f*.1+rt),rt)
