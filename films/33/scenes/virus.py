# HIV cut open, slowly turning. loop 0..119
exec(open(HERE+'/lib.py').read()); V=hivirus(2.15,nsp=22); rb=Drift(8,(-9,9),(6,10),(-7,7),2.2,.15,3); view=std((.4,-13.5,1.2),(0,0,0))
def frame(f): a=2*np.pi*f/120; put(V['e'],(0,0,.08*math.sin(a)),(.10*math.sin(a),0,.30*math.sin(a))); rb.go(f)
