# glom.py again, but here the EXIT opens (ACE inhibitor or sartan): 0..119 loop, 125..175 the exit artery widens, the ball gets a little less pressure, less fluid
s_=open(HERE+'/scenes/glom.py').read()
for a,b in (("ra=.42-.25*s;","ra=.42;"),("g=1-.38*s","g=1-.10*s; pe=1+.72*s*sm((A_(range(60))-6)/14.); setv(OE,ring(PE,.31*pe))"),("(prof[i] if k==0 else 1)","(prof[i] if k==0 else pe[i])"),("n=1-.86*ss(f,140,195)","n=1-.30*ss(f,140,195)"),("-.62*(max(0","-.0*(max(0"),("and u<.62","and u<0")):
    assert a in s_,a; s_=s_.replace(a,b)
exec(s_)
view=std((-1.5,-9.6,1.7),(-1.25,0,.40),fs=20)
