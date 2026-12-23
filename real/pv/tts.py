import sys,re,os,json,numpy as np
sys.path.insert(0,'/home/claude/real/pv'); from say import L
from piper import PiperVoice, SynthesisConfig
V={'F':('/home/claude/tts/v.onnx',1.07),'M':('/home/claude/tts/male/ryan_med.onnx',1.10)}; M={k:PiperVoice.load(v[0]) for k,v in V.items()}; SR=44100
SAY={'haem':'heem','haemoglobin':'heemoglobin','anaemia':'aneemia','hydroxyurea':'hydroxy-you-reea','Hydroxyurea':'Hydroxy-you-reea','valine':'vayleen','Valine':'Vayleen','vaso-occlusive':'vayzo occlusive','pneumococcus':'new-mo-cockus'}
D=[]
for i,(s,v,t) in enumerate(L):
    for a,b in SAY.items(): t=re.sub(r'\b'+a+r'\b',b,t)
    out=[]
    for ss in re.split(r'(?<=[.!?:])\s+',t):
        c=SynthesisConfig(length_scale=V[v][1],noise_scale=.7,noise_w_scale=.9); a=np.concatenate([x.audio_float_array for x in M[v].synthesize(ss,c)]); sr=M[v].config.sample_rate; a=np.interp(np.arange(int(len(a)*SR/sr))*sr/SR,np.arange(len(a)),a).astype(np.float32); nz=np.where(abs(a)>.01)[0]; out+=[a[max(0,nz[0]-300):nz[-1]+1500],np.zeros(int(.32*SR),np.float32)]
    a=np.concatenate(out[:-1]); a*=.12/np.sqrt(np.mean(a[abs(a)>.02]**2)); np.save(f'/home/claude/real/pv/{i:02d}.npy',a); D.append(len(a)/SR); print(i,s,round(D[-1],1))
json.dump(D,open('/home/claude/real/pv/d.json','w')); print(sum(D))
