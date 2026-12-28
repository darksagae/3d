# both lungs from the front. Yellow fluid gathers at the bottom of the left chest (right side of the picture), the lung floats up and becomes small. 0-125. A needle takes some out. 130-200
exec(open(HERE+'/lib2.py').read()); O=organ('lungs'); view=std((.25,-15.2,1.6),(0,0,-.55),fs=30); C0=A_([0,-105.,1262]); K=1/38.; wall((.40,.13,.12),6.); TL=lambda V:(V-C0)*K
lm=F_('lng',(.86,.52,.50),bump=.45,nscale=7,coat=.35,mottled=.22); LB={k:TL(O[k][0]) for k in O}; [obj(LB[k],O[k][1],lm) for k in ('rl','ru','rm')]; [obj(LB[k],O[k][1],F_('tr',(.90,.80,.74),bump=.4,nscale=8,coat=.3)) for k in ('tra',)]; LL=[(obj(LB[k],O[k][1],lm),LB[k]) for k in ('ll','lu')]
from mathutils import Matrix
dm=F_('dia',(.66,.24,.20),bump=.35,nscale=3,coat=.3); xg=np.linspace(-4.6,4.6,140); yg=np.linspace(-3.6,3.4,60); XG,YG=np.meshgrid(xg,yg,indexing='ij'); base=lambda x,y:-3.95+1.45*np.exp(-((np.abs(x)-1.75)/1.35)**2-((y+.1)/2.1)**2)-.35*np.exp(-(x/.6)**2); obj(np.stack([XG,YG,base(XG,YG)],-1).reshape(-1,3),grid(140,60),dm)
rb=F_('rib',(.93,.86,.74),bump=.25,coat=.25)   # ribs, only at the sides, so that the lungs stay free
for j in range(8):
    for sg in (-1,1): a=np.linspace(-.12,1.75,60); z=2.9-.93*j; Rx=3.15+.75*math.sin(min(1,(j+1.)/5)*np.pi/2); inst(tubedr(np.c_[sg*Rx*np.cos(a-.12),-.2+2.9*np.sin(a-.12),z+.55*np.sin(a)],.13,rb,10))
hm=F_('hrt',(.66,.16,.14),bump=.3,coat=.5); v,fF=ico(5); obj(v*A_([1.05,.95,1.25])*(1+.05*nz(v,2,3))[:,None]+A_([.45,-1.0,-1.35]),fF,hm)
fl=see('eff',(.95,.80,.30),.52,rough=.12,coat=.7); NA_,NH=90,40; FL=obj(np.zeros(((NA_)*(NH+14),3)),grid(NA_,NH+14),fl); nd=empty(); ml=F_('ndl',(.82,.85,.90),rough=.15,coat=1.); inst(tubedr(np.c_[np.linspace(0,1.15,20),0*np.linspace(0,1,20),0*np.linspace(0,1,20)],.045,ml,10),par=nd); gl=see('syr',(.88,.94,1.),.30,rough=.05,coat=1.); inst(tubedr(np.c_[np.linspace(1.1,2.9,20),0*np.linspace(0,1,20),0*np.linspace(0,1,20)],.32,gl,24),par=nd); ff=inst(tubedr(np.c_[np.linspace(0,1,20),0*np.linspace(0,1,20),0*np.linspace(0,1,20)],.27,F_('efs',(.95,.76,.22),coat=.7),24),(1.15,0,0),par=nd)
def frame(f):
    br=.5-.5*math.cos(2*np.pi*f/50.); s=ss(f,6,122); tk=.16*ss(f,164,192); s=s*(1-tk); lv=-3.75+3.9*s
    for o,V in LL: c=A_([1.35,.3,1.7]); P=(V-c)*A_([1-.20*s,1-.16*s,1-.38*s])*(1+.02*br*(1-.8*s))+c+A_([-.22*s,0,.75*s]); setv(o,P)
    a=np.linspace(0,2*np.pi,NA_); zz=np.linspace(-4.1,lv,NH); rows=[]
    for z in zz: Rx=1.62*np.clip(1-((z+.3)/4.6)**4,.2,1); men=.40*np.exp(-(lv-z)/.25); rows.append(np.c_[2.02+(Rx+.04)*np.cos(a),.05+2.35*np.sin(a),z+0*a+.42*np.exp(-(lv-z)/.35)*np.clip(np.cos(a),0,1)**2])
    top=rows[-1]; [rows.append(top*(1-q)+A_([2.02,.05,lv])*q) for q in np.linspace(0,1,14)]; V=np.array(rows).transpose(1,0,2).copy(); B=base(V[...,0],V[...,1])+.03; V[...,2]=np.maximum(V[...,2],B); setv(FL,V.reshape(-1,3)); hide(FL,s<.02)
    n=ss(f,128,152)-ss(f,193,212); put(nd,(1.70+3.8*(1-n),-1.75,-1.75),(0,0,-.25)); q=ss(f,162,192); ff.scale=(.03+1.5*q,1,1); hide(ff,q<.02); hide(nd,f<126)
