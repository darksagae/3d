"""Real-sounding narrator: Kokoro-82M (Apache 2.0, may be used commercially) + a calm background made here. No recording of a real person is used."""
import sys,os,re,json,numpy as np,onnxruntime as ort; from scipy.signal import resample_poly,fftconvolve,butter,sosfilt
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); K='/home/claude/tts/kokoro/'; SR=44100
_s=ort.InferenceSession(K+'m.onnx',providers=['CPUExecutionProvider']); _v=json.load(open(K+'tok.json'))['model']['vocab']; _in=[i.name for i in _s.get_inputs()]
from piper import PiperVoice; _p=PiperVoice.load('/home/claude/tts/v.onnx')
_src=open(ROOT+'/tools/voice.py').read(); _ns={'__file__':ROOT+'/tools/voice.py'}; exec('\n'.join(l for l in _src.split('\n') if l.startswith(('IPA','SP'))),_ns); IPA,SP=_ns['IPA'],_ns['SP']
def phon(t):
    for a,b in SP.items(): t=re.sub(r'\b'+a+r'\b',b,t)
    t=re.sub(r"[A-Za-z]+",lambda m:f"[[ {IPA[m[0].lower()]} ]]" if m[0].lower() in IPA else m[0],t); return ' '.join(''.join(x).strip() for x in _p.phonemize(t))
MAP=[('ʲ',''),('ᵻ','ɪ'),('ɚ','əɹ'),('ɝ','ɜɹ'),('r','ɹ'),('oʊ','O'),('aɪ','I'),('aʊ','W'),('eɪ','A'),('ɔɪ','Y'),('dʒ','ʤ'),('tʃ','ʧ'),('ɜː','ɜ'),('ː',''),('ʔ','t'),('ɐ','ə'),('ɾ','T'),('n̩','ᵊn'),('l̩','ᵊl'),('e','A'),('o','ɔ')]
def mis(x):
    for a,b in MAP: x=x.replace(a,b)
    return x
def say(text,voice,speed=.86):
    st=np.fromfile(K+voice+'.bin',np.float32).reshape(-1,1,256); out=[]
    for ss in re.split(r'(?<=[.!?])\s+',text):
        ph=mis(phon(ss)); ph=re.sub(r'\s+([,.;:?!])',r'\1',ph); ids=[_v[c] for c in ph if c in _v][:508]; a=_s.run(None,{_in[0]:np.array([[0,*ids,0]],np.int64),_in[1]:st[min(len(ids),509)],_in[2]:np.array([speed],np.float32)})[0].ravel()
        nz=np.where(abs(a)>.008)[0]; a=a[max(0,nz[0]-240):nz[-1]+1800]; out+=[resample_poly(a,147,80).astype(np.float32),np.zeros(int(.62*SR),np.float32)]
    a=np.concatenate(out[:-1]); sos=butter(2,[70,14000],'band',fs=SR,output='sos'); a=sosfilt(sos,a); a*=.115/np.sqrt(np.mean(a[abs(a)>.02]**2)); return np.tanh(a*1.05).astype(np.float32)
def calm(T,seed=1):
    """slow warm pad: long chords that melt into each other, soft air, wide reverb"""
    n=int(T*SR); t=np.arange(n)/SR; r=np.random.default_rng(seed); L=np.zeros(n); R=np.zeros(n); CH=[(73.42,110.,146.83,220.,277.18),(61.74,92.5,146.83,185.,293.66),(98.,146.83,196.,246.94,293.66),(55.,110.,164.81,220.,277.18)]; D=13.
    for i in range(int(T/D)+2):
        c=CH[i%4]; e=np.exp(-((t-(i*D+D/2-3))/(D*.52))**4)*1.
        for j,f in enumerate(c):
            for d in (-.9,.0,.8): ph=r.uniform(0,6.28); g=e*(.30 if j==0 else .20/(1+.35*j))*(1+.25*np.sin(2*np.pi*r.uniform(.05,.12)*t+ph)); w=np.sin(2*np.pi*(f+d*.35)*t+ph)+.22*np.sin(4*np.pi*(f+d*.35)*t+ph)+.05*np.sin(6*np.pi*f*t); L+=g*w*(.5+.3*d); R+=g*w*(.5-.3*d)
    m=int(3.6*SR); ir=[r.normal(0,1,m)*np.exp(-np.arange(m)/SR/1.1)*np.clip(np.arange(m)/SR/.05,0,1) for _ in (0,1)]; lp=butter(2,1500,'low',fs=SR,output='sos'); o=[]
    for x,h in ((L,ir[0]),(R,ir[1])): h=sosfilt(lp,h); h/=np.sqrt((h**2).sum()); air=sosfilt(butter(2,[250,900],'band',fs=SR,output='sos'),r.normal(0,1,n))*.10*(1+.5*np.sin(2*np.pi*.07*t)); y=.45*x+.9*fftconvolve(x,h)[:n]+air; o.append(sosfilt(lp,y))
    o=np.stack(o,1); o/=np.sqrt((o**2).mean()); f=np.clip(np.minimum(t/3.5,(T-t)/3.),0,1)[:,None]; return (o*f).astype(np.float32)
