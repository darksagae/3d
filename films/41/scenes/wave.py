# a ring of squeeze pushes a mouthful down the tube; the lower gate opens before it arrives; stomach below. 0..160 (0 and 160 match)
exec(open(HERE+'/lib.py').read()); view=std((.3,-14.2,1.5),(0,0,-.40),fs=2.8); E=Eso((-9.5,7.6)); backwall(); ZG=-2.7; z=E.z; Z=E.Z; fl=.55+2.6*sm((ZG-.45-z)/2.6)**1.15
S_=[lump(20+i,.40,F_('fo%d'%(i%2),((.90,.72,.42),(.80,.56,.30))[i%2],rough=.55,bump=.5,nscale=8,coat=.35),.14,4) for i in range(5)]; FO=[inst(m) for m in S_]; D=A_([[-.12,-.06,-.42],[.20,-.10,-.12],[-.20,.0,.14],[.14,.02,.46],[0,.10,0]])
def frame(f):
    k=min(max((f-6)/112.,0),1); zb=6.9-9.9*k; k2=max(0,(f-118)/30.); zb=zb-1.1*k2-1.9*k2*k2; act=ss(f,2,14)*(1-ss(f,116,136)); op=ss(f,64,92)*(1-ss(f,132,154))
    zc=zb+1.35; body=.50+.0*z; R=body+.46*np.exp(-((z-zb+.05)/.80)**4)*act-.30*np.exp(-((z-zc)/.60)**2)*act; gate=np.exp(-((z-ZG)/.62)**4); R=np.where(z<ZG,np.maximum(R*0+fl,.55),R); R=R*(1-gate)+gate*(.17+.62*op); k_=np.ones(13)/13; R[8:-8]=np.convolve(np.pad(R,6,mode='edge'),k_,'valid')[8:-8]
    st=sm((ZG-.05+.14*np.sin(E.U*8)-Z)/.10+.5); fo=E.folds(.16,11)*np.clip(1.1-R,.12,.8)*(1-st)+.20*st*E.ET*np.abs(np.sin(E.U*7+.8*np.sin(Z*1.3)))*np.clip(R-.5,0,1); q=np.maximum(R[None]-fo,.05)
    c=paint(E.base(),st.ravel(),STOM); c=paint(c,(np.exp(-((Z-zc)/.5)**2)*.30*act).ravel(),(.96,.70,.62)); E.go(q,c,out=R+.50+.10*np.exp(-((z-zc)/.6)**2)*act+.10*gate)
    for i,(o,d) in enumerate(zip(FO,D)): p=A_([0,-.15,zb])+d*(1+.8*k2); put(o,p,(.3*i+.004*f,.8*i+.006*f,i),s=1-.15*(i==4),hide=zb<-8.4 or f<2 or zb>7.6)
