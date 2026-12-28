# the same thigh bone, sawn open (0-160): in a small child red marrow fills the whole bone; with the years it draws back to the hip end and yellow fat takes the shaft
exec(open(HERE+'/scenes/femur.py').read()); _n1=9*nz(P2,.12,8); _z=Zg.ravel(); _B=B_.ravel()[:,None]; _g=(1+.04*nz(P2,.4,3))[:,None]; _l=(1+.10*lob)[:,None]
def frame(f):
    e.rotation_euler=(0,0,.05+.24*math.sin(2*np.pi*f/160)); k=ss(f,22,146); z0=505+k*195; rd=sm((_z-z0+_n1*(1+1.6*(1-k)))/(34+26*(1-k))); m=mix((.90,.66,.24),(.56,.055,.05),rd)*_l; setc(fo,np.clip((m*(1-_B)+A_([.94,.86,.70])[None]*_B)*_g,0,1))
