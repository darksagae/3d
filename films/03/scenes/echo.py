# ultrasound picture, four chambers seen from the apex (left heart on the right of the picture). 0-79 two healthy beats, 80-150 the heart stretches, 160-199 weak beat (loop)
exec(open(HERE+'/emlib.py').read()); from scipy.ndimage import gaussian_filter as GF_
o,X,Z=screen(480,760,-4.6,4.6,-7.6,7.0); k=.485; x=X/k; d=(4.0-Z)/k      # centimetres, depth below the probe
R=np.hypot(x,d); T_=np.arctan2(x,d); r_=np.random.default_rng(2); P=GF_(r_.normal(0,1,(420,260)),(.9,1.6)); P/=P.std(); P2=GF_(r_.normal(0,1,(420,260)),(4,6)); P2/=P2.std()
from scipy.ndimage import map_coordinates as MC_
sp=MC_(P,[np.clip(R/15.5,0,1)*418,np.clip(T_/1.4+.5,0,1)*258],order=1); sl=MC_(P2,[np.clip(R/15.5,0,1)*418,np.clip(T_/1.4+.5,0,1)*258],order=1)
sec=sm((.70-np.abs(T_))/.012)*sm((R-.9)/.08)*sm((15.4-R)/.10)
def seg(p,q,w): p,q=A_(p),A_(q); e=q-p; t=np.clip(((x-p[0])*e[0]+(d-p[1])*e[1])/(e@e),0,1); return np.exp(-(np.hypot(x-p[0]-t*e[0],d-p[1]-t*e[1])/w)**2)
def lv(cx,top,bot,Rw): u=np.clip((d-top)/(bot-top),0,1); w=Rw*np.sqrt(np.clip(1-(1-np.minimum(u/.62,1))**2,0,1))*(1-.16*sm((u-.62)/.38)); s=(np.abs(x-cx-.10*(d-top))-w); return np.where((d>top)&(d<bot),s,np.maximum(s,0)+np.maximum(top-d,d-bot)+.01)
def ell(cx,cy,a,b): return (np.sqrt(((x-cx)/a)**2+((d-cy)/b)**2)-1)*min(a,b)
view=std((0,-20,0),(0,0,-.35),lens=52,fs=60)
def frame(f):
    D_=ss(f,82,150); ph=(f%40)/40.; s=float(sm((ph-.02)/.32)*(1-sm((ph-.45)/.28))); s*=1-.74*D_; op=float(sm((ph-.50)/.10)*(1-.55*sm((ph-.66)/.1)*(1-sm((ph-.84)/.08)))*(1-sm((ph-.97)/.03))) if ph>.3 else 0.
    Rw=(2.25+1.15*D_)*(1-.44*s); th=(1.0-.30*D_)*(1+.42*s); cx=1.0+.55*D_; top=2.6-.45*D_; bot=9.6+.5*D_-1.15*s; L=lv(cx,top,bot,Rw); an=cx+.10*(bot-top)
    sep=an-Rw*.84-th; rvw=(2.0+.35*D_)*(1-.30*s); RV=np.maximum(ell(sep-rvw*.72,bot-2.7,rvw*1.10,3.1),x-(cx+.10*(d-top)-np.interp(d,[top,top+2.6,bot],[Rw*.2,Rw,Rw*.84])-th)); RV=np.maximum(RV,d-bot)
    LA=np.maximum(ell(an+.30,bot+1.75+.3*D_,1.9+.65*D_+.10*s,1.75+.6*D_+.22*s),bot-.06-d); RA=np.maximum(ell(sep-rvw*.62-.30,bot+1.7,1.75+.2*D_+.05*s,1.75+.2*s),bot-.06-d)
    cav=np.minimum(np.minimum(L,RV),np.minimum(LA,RA)); out=np.minimum(np.minimum(L-th,RV-.40),np.minimum(LA-.28,RA-.28)); I=.15+.08*sl+.0*x
    my=sm(-out/.12); I=I*(1-my)+my*(.40+.05*sl); I+=.42*np.exp(-((out-.10)/.13)**2)*(d>top-1.2)
    blood=sm(-cav/.10); I=I*(1-blood)+blood*(.035)
    aL,aR=an-Rw*.84,an+Rw*.80; tL,tR=sep-rvw*1.36,sep-.05
    for (a,b),ln in (((aL,aR),1.),((tL,tR),.9)):
        c=(a+b)/2; w=(b-a)/2; tip=1.0+1.15*op*w*.55
        I+=.62*seg((a,bot),(c-(.06+.62*op)*w,bot-.38-op*w*.75),.10)+.62*seg((b,bot),(c+(.06+.62*op)*w,bot-.38-op*w*.75),.10); I+=.35*np.exp(-(np.hypot(x-a,d-bot)/.22)**2)+.35*np.exp(-(np.hypot(x-b,d-bot)/.22)**2)
    I=np.clip(I*(1+.42*sp),0,1.2)*(1.05-.028*R)*sec+.0; I=np.clip(I,0,1)**1.15; setc(o,np.stack([I*.80+.012,I*.92+.012,I*1.04+.018],-1).reshape(-1,3))
