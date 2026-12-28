# a weak gate: acid climbs up and burns the pale lining, breaks appear. 0-100. A scar shrinks to a tight ring. 100-160. The ring is stretched open again and salmon-red lining grows upward in tongues (Barrett). 165-240
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-13.4,1.6),(0,0,-.40),fs=2.8); E=Eso((-9.5,7.2)); backwall(); z=E.z; Z=E.Z; U=E.U; ZL=-2.15+.20*np.sin(U*7)+.10*np.sin(U*17+1); fl=1.65+2.4*sm((-z-2.7)/2.8)**1.1
ac=ball(F_('acd',(.86,.92,.22),rough=.12,coat=.9,mottled=.03),2); q=R3(3); AC=[(inst(ac),q.uniform(-1.35,1.35),q.uniform(),q.uniform(-.8,4.6),q.uniform(.045,.10),int(q.integers(2))) for _ in range(230)]
ER=[(-.95,-.35,.17,1.25),(-.30,.15,.13,1.5),(.38,-.45,.18,1.1),(1.0,.35,.13,1.35)]
def frame(f):
    s=ss(f,14,96); hl=ss(f,150,185); rg=ss(f,98,150)*(1-.92*ss(f,164,186)); ba=ss(f,176,240); pul=.05*math.sin(2*np.pi*f/40.)
    R=1.58+0*z; R=np.where(z<-2.7,fl,R); gate=np.exp(-((z+2.75)/.75)**4); R=R-gate*(.42+pul)*(1-.4*s); R=R-rg*1.16*np.exp(-((z-.05)/.52)**2)+rg*.18*sm((z-1.)/1.5)
    st=sm((ZL-Z)/.09+.5); tn=np.maximum.reduce([np.exp(-(np.abs((U-c+.05*np.sin(Z*2.2))/w)**3.2))*h for c,w,h in ((-1.08,.27,2.5),(-.38,.20,1.5),(.30,.30,2.9),(1.05,.25,2.0))]); top=-2.1+(tn+.25)*ba*1.05+.10*E.N1+.10*np.sin(U*15); bar=sm((top-Z)/.09+.5)*(1-st)*(ba>0)
    fo=E.folds(.06,11)*(1-st)+.20*st*E.ET*np.abs(np.sin(U*7+.8*np.sin(Z*1.3))); er=0*U
    for c,z0,w,h in ER: er=np.maximum(er,np.exp(-(((U-c-.05*np.sin(Z*4))/w)**2+((Z-z0+.4)/h)**4)))
    er=np.clip(er*1.25-.20*E.N1*0,0,1)*s*(1-hl); q=R[None]-fo-.05*bar*np.abs(np.sin(U*28+E.N1*4)*np.sin(Z*14+E.N1*4))*E.ET+.13*er**2*E.ET
    red=sm((1.9-Z)/2.4)*(1-st)*s*(1-.8*hl); c=paint(E.base(),(red*(.70+.35*E.N1)).ravel(),(.76,.24,.18)); c=paint(c,(np.clip(er*1.7,0,1)*.92).ravel(),(.60,.06,.06)); c=paint(c,(sm((er-.93)/.06)*.55).ravel(),(.90,.80,.48)); sc_=np.exp(-((Z-.05)/.42)**2)*rg; c=paint(c,(sc_*.85).ravel(),(.94,.84,.76)); c=paint(c,bar.ravel()*.95,(.80,.36,.26)); c=paint(c,st.ravel(),STOM); E.go(q,c,out=1.58+.52+.0*z+np.maximum(R-1.58,0)-.18*rg*np.exp(-((z-.05)/.6)**2))
    for o,x,u,h,sz,k in AC:   # splashes that climb and run back
        t=f/46.+u; n=int(np.floor(t)); kk=t%1; on=n>=1-(u>.6)*0 and f<168; a=4*kk*(1-kk); zz=-6.3+(h+6.3)*a*(.72+.28*((n*7+int(u*10))%3)/2); Rr=float(np.interp(zz,z,R))-.16; a_=x*(1-.25*(a)); put(o,(Rr*math.sin(a_),Rr*math.cos(a_)-.15,zz),s=sz*min(1,8*kk,8*(1-kk))*(1-ss(f,140,166))+1e-3,hide=not on)
