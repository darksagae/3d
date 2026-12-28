# a forest mosquito with white bands, by day: she lands (0-46), the needles go in (56-76), she puts saliva with virus into the skin (78-219) and drinks
exec(open(HERE+'/lib.py').read()); os.environ.pop('NET',None)
_s=open(ROOT+'/films/69/scenes/mosq.py').read(); _s=_s[:_s.index("view=std(")]; exec(_s.replace("(.13,.09,.07)","(.022,.020,.022)").replace("(.20,.13,.10)","(.040,.034,.036)").replace("'mlg',(.09,.06,.05)","'mlg',(.020,.018,.020)").replace("(.40,.21,.14)","(.25,.115,.068)").replace("(.62,.60,.56),.26","(.62,.62,.60),.20"))
wh=F_('band',(.95,.95,.93),rough=.6,bump=.1,coat=.1)
for s_ in (-1,1):
    for k,(x0,x1,x2,h) in enumerate(((.35,1.05,1.75,.55),(.05,.05,.15,.75),(-.25,-1.05,-2.25,.95))):
        P=sp([[x0,s_*.25,-.25],[(x0+x1)/2,s_*.95,h*.75],[x1,s_*1.55,h*.55],[(x1+x2)/2,s_*1.95,-.35],[x2,s_*2.25,-1.12 if k<2 else .95],[x2+(.25 if k==0 else -.3),s_*2.45,-1.14 if k<2 else 1.35]],200) if False else None
        L=A_([[x0,s_*.25,-.25],[(x0+x1)/2,s_*.95,h*.75],[x1,s_*1.55,h*.55],[(x1+x2)/2,s_*1.95,-.35],[x2,s_*2.25,-1.12 if k<2 else .95],[x2+(.25 if k==0 else -.3),s_*2.45,-1.14 if k<2 else 1.35]])
        for a,b in zip(L[1:-1],L[2:]):
            for u in (.14,.52,.88): d=b-a; n=np.linalg.norm(d); tube([a+d*(u-.05/n),a+d*(u+.05/n)],.0345,wh,9,e)
for y in (-.13,.13): tube([[.55,y*1.0,.28],[.30,y*1.9,.40],[-.05,y*2.0,.42],[-.40,y*1.2,.36]],.030,wh,8,e)
tube([[.52,0,.36],[.0,0,.45],[-.42,0,.38]],.020,wh,8,e)
for u in np.linspace(.12,.86,7): tube([[-.45-2.0*u,y,.05+.62*u+math.sqrt(max(0,.05-y*y))*.95] for y in np.linspace(-.20,.20,9)],.022,wh,6,e)
# saliva and virus under the skin
VM=[flavi_me(.075,seed=k) for k in range(3)]; r=R3(5); SAL=[(inst(ball(see('salv',(.80,.88,.92),.30,rough=.05,coat=1.),2)),r.uniform(),r.normal(0,1,3),r.uniform(.03,.07)) for _ in range(60)]; VI=[(inst(VM[k%3]),r.uniform(),r.normal(0,1,3)) for k in range(90)]; DC=[(macrophage(.40,k+3,l=4,feet=(((.9,-.1,.5),.55,.05),((-.9,0,.3),.5,.05),((.3,0,-.9),.5,.05),((-.4,0,-.8),.45,.05))),A_(p)) for k,p in enumerate(((3.0,-1.35,-2.05),(.35,-1.35,-2.15)))]
lf_=[F_(f'lea{k}',c,rough=.5,bump=.2,nscale=4,mottled=.3,coat=.2) for k,c in enumerate(((.07,.20,.05),(.12,.28,.07),(.05,.13,.04)))]
for k in range(90): x=r.uniform(-7,7); inst(ball(lf_[k%3],2,(.8,.05,.34),b=.1,fr=2,seed=k%5),(x,r.uniform(7,14),r.uniform(-.8,8)),r.uniform(0,6,3),r.uniform(.6,1.5))
view=std((1.6,-11.6,2.8),(.15,0,-.8),fs=2.6,bg=(.045,.085,.040)); cyc.area('sun',(-6,3,11),(0,0,0),4,1500,(1.,.95,.78)); cyc.area('fl',(3,-12,4),(0,0,0),8,420,(.90,1.,.92))
TIP=A_([1.70,-1.12,-1.98])
def frame(f):
    u=ss(f,0,46); put(e,(-4.2*(1-u),.35,3.6*(1-u)),(0,-.10*(1-u),0)); fl=1-ss(f,44,52); st_.location.z=-.62+.95*(1-ss(f,56,76)); st_.location.x=1.25-.60*(1-ss(f,56,76)); g=ss(f,120,219); ABR.scale=(1,.25+.95*g,.25+.95*g); ABR.hide_render=g<.12; TU.set(lambda x:.46+0*x,f)
    for o,s_ in WI: o.rotation_euler=(s_*(.9*math.sin(f*2.3)*fl+.12),0,s_*(-.25-.75*fl))
    for o,q,v,s in SAL: b=(f-76-70*q)/60.; k=float(np.clip(b,0,1)); put(o,TIP+v*A_([.62,.05,.34])*k**.6,s=s*math.sin(math.pi*min(1,.15+k*.85))**.5,hide=not 0<b<1)
    for k_,(o,q,v) in enumerate(VI):
        b=(f-78-80*q)/70.; k=float(np.clip(b,0,1)); p=TIP+v*A_([.70,.06,.36])*k**.7+A_([0,-.05,0]); D=DC[k_%2][1]; w=ss(b,.9,1.7) if k_%3==0 else 0; p=lerp(p,D+A_([.30*v[0]*.7,-.18,.30*v[2]*.7]),w); put(o,p+.02*v*math.sin(f*.12+q*9),v*2+f*.02,min(1,k*6)+1e-3,hide=b<=0)
    for c,p in DC: w=ss(f,110,190); c.at(p+A_([(1.45-p[0])*.25,0,.0])*w,(0,.15*math.sin(f*.05+p[0]),0))
    z=ss(f,66,130); view((1.6-.2*z,-11.6+3.6*z,2.8-2.6*z),(.15+1.35*z,0,-.42-.55*z))
