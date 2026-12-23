wall(NC,base); keepb=lambda V:(V-base)@NC<1.5; PL=[(base+NC*1.0,NC)]
mitral(); tricuspid(); [vessel([k],pap,[(base+NC*.3,NC)]) for k in PAP]; parts(COR,cor,keepb); parts(CV,corv,keepb); vessel(['FMA66643'],pve,[((0,0,44),(0,0,1)),((52,0,0),(1,0,0)),((-48,0,0),(-1,0,0)),((0,64,0),(0,1,0)),((0,0,-14),(0,0,-1))]+PL,1); cava(PL)
FL=globals().get('FLOW',0)
if FL:
    fb=lambda pts:np.array(pts,float)
    if FL&1: flow('ri',[(-34,8,30),(-32,6,16),(-27,2,2),(-14,-6,-11),(0,-14,-22),(14,-22,-32),(26,-27,-38)],[8,9,9,8,8,6,3],dark(),fillp,nl=64,size=1.3,step=26)
    if FL&2: flow('li',[(40,44,24),(30,38,14),(23,30,2),(21,20,-13),(28,6,-22),(36,-8,-30),(44,-20,-36)],[7,9,9,8,8,7,3],brt(),fillp,nl=64,size=1.3,step=26)
lights(NC); VC=getattr(cam,'x',None)
CAMS={0:((.6,.1,-.1),21.5),1:((-1.1,-.5,-1.1),15.5),2:((2.9,.6,-1.3),15.5)}; ct,dd=CAMS[globals().get('CAMK',0)]; kit.look(cam,tuple(np.array(ct)+NC*dd),ct,(0,.25,1))
def frame(f): beat((f%40)/40)
