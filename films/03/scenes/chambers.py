# four chambers cut open, one beat = 40 frames. MODE: pump (healthy loop 0-39), dilate (0-239), stiff (0-199), mend (0-239)
MD=os.environ.get('MODE','pump')
wall(NC,base); keepb=lambda V:(V-base)@NC<1.5; PL=[(base+NC*1.0,NC)]
mitral(); tricuspid(); [vessel([k],pap,[(base+NC*.3,NC)]) for k in PAP]; parts(COR,cor,keepb); parts(CV,corv,keepb); vessel(['FMA66643'],pve,[((0,0,44),(0,0,1)),((52,0,0),(1,0,0)),((-48,0,0),(-1,0,0)),((0,64,0),(0,1,0)),((0,0,-14),(0,0,-1))]+PL,1); cava(PL)
WO=[o for o in scn.objects if o.name.startswith('wall')][0]; WV=[m[1] for m in MOV if m[0]==WO][0]
_q=WV-LVB; _h=_q@lax; _r=_q-np.outer(_h,lax); _s=(_r/(np.linalg.norm(_r,axis=1)[:,None]+1e-6))@ts; SCAR=np.clip(1.5*(.5*noise(WV*[1,1,.45],.55,4)+.45*noise(WV,1.1,6)-.05),0,.85)*np.clip(.55+.6*noise(WV,.12,9),0,1)*sm((_h/LL-.12)/.2)*(1-.8*sm((_s-.1)/.5)); attr(WO,'scar',SCAR*0); _f=np.empty(len(WV),np.float32); WO.data.attributes['fat'].data.foreach_get('value',_f); _f*=np.linalg.norm(WV-(la+[-6,0,3]),axis=1)>27; WO.data.attributes['fat'].data.foreach_set('value',_f)
for m in (cf,mus): fatmix(m,'scar',(.74,.58,.46))
flow('ri',[(-34,8,30),(-32,6,16),(-27,2,2),(-14,-6,-11),(0,-14,-22),(14,-22,-32),(26,-27,-38)],[8,9,9,8,8,6,3],dark(),lambda ph:ADV[0],nl=64,size=1.3,step=26,fade=(.07,.98))
flow('li',[(-4,33,24),(6,33,19),(17,29,8),(21,20,-10),(28,6,-22),(36,-8,-30),(44,-20,-36)],[6,9,9,8,8,7,3],brt(),lambda ph:ADV[0],nl=64,size=1.3,step=26,fade=(.05,.98))
lights(NC); ct=np.array((.9,.1,-1.5)); kit.look(cam,tuple(ct+NC*18.5),tuple(ct),(0,.25,1)); ADV=[0.]
def state(f):   # dil, hyp, beat strength, scar
    if MD=='pump': return 0,0,1.,0
    if MD=='dilate': k=float(sm((f-24)/170)); return k,.55*(1-float(sm(f/90))),1-.66*k,float(sm((f-10)/110))
    if MD=='stiff': k=float(sm((f-10)/120)); return 0,k,1-.12*k,0
    k=float(sm((f-20)/160)); return 1-.72*k,0,.34+.50*k,1-.55*k
def adv(f):     # blood moves on by one full spacing in a healthy beat, by less when the heart is weak or stiff
    t=0.
    for b in range(int(f//40)+1): d,h,w,_=state(b*40); g=1. if MD=='pump' else float(np.clip((.42+.58*w)*(1-.45*h),.3,1)); t+=g*(fillp((f%40)/40) if b==int(f//40) else 1.)
    return t
def frame(f):
    d,h,w,s=state(f); MK.update(dil=d,hyp=h,w=w); ADV[0]=adv(f)%1 if MD=='pump' else adv(f)
    WO.data.attributes['scar'].data.foreach_set('value',np.asarray(SCAR*s,np.float32)); beat((f%40)/40)
