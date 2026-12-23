"""python3 voice.py : records the narration to films/02/voice/NN.npy, narration.mp3 and d.json. Hard words are given as exact sounds."""
import sys,re,os,json,subprocess,wave,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); from script import L
from piper import PiperVoice, SynthesisConfig
os.makedirs(H+'/voice',exist_ok=True); V={'F':('/home/claude/tts/v.onnx',1.07),'M':('/home/claude/tts/male/ryan_med.onnx',1.10)}; M={k:PiperVoice.load(v[0]) for k,v in V.items()}; SR=44100
IPA={'tears':'tˈɛɹz','tear':'tˈɛɹ','fibrous':'fˈaɪbɹəs','macrophages':'mˈækɹəfˌeɪdʒᵻz','macrophage':'mˈækɹəfˌeɪdʒ','troponin':'tɹˈoʊpənɪn','tropomyosin':'tɹˌoʊpəmˈaɪəsɪn','clopidogrel':'kloʊpˈɪdəɡɹˌɛl','alteplase':'ˈæltɪplˌeɪz','tenecteplase':'tɛnˈɛktɪplˌeɪz','streptokinase':'stɹˌɛptoʊkˈaɪneɪz','amlodipine':'æmlˈoʊdɪpˌiːn','verapamil':'vɚɹˈæpəmˌɪl','diltiazem':'dɪltˈaɪəzˌɛm','ivabradine':'aɪvˈæbɹədˌiːn','ranolazine':'ɹænˈoʊləzˌiːn','trimetazidine':'tɹˌaɪmətˈæzɪdˌiːn','ezetimibe':'ɛzˈɛtɪmˌaɪb','gemfibrozil':'dʒɛmfˈaɪbɹəzˌɪl','chylomicron':'kˌaɪloʊmˈaɪkɹɑːn','lipoproteins':'lˌaɪpoʊpɹˈoʊtiːnz','apolipoprotein':'ˌæpəlˌaɪpoʊpɹˈoʊtiːn','triglycerides':'tɹaɪɡlˈɪsɚɹˌaɪdz','popliteal':'pˌɑːplɪtˈiːəl','homozygous':'hˌoʊmoʊzˈaɪɡəs','fibrin':'fˈaɪbɹɪn','fibrates':'fˈaɪbɹeɪts','adventitia':'ˌædvəntˈɪʃə','ranolazine':'ɹænˈoʊləzˌiːn','reductase':'ɹɪdˈʌkteɪz','atherosclerotic':'ˌæθɚɹoʊsklɚɹˈɑːɾɪk','hypercholesterolaemia':'hˌaɪpɚkəlˌɛstɚɹəlˈiːmiə','ezetimibe':'ɛzˈɛtɪmˌaɪb'}
SP={'ADP':'A D P','ST':'S T','ECG':'E C G','CoA':'co A','CK MB':'C K, M B','PCSK9':'P C S K nine'}
D=[]; allx=[]
for i,(s,v,t) in enumerate(L):
    for a,b in SP.items(): t=re.sub(r'\b'+a+r'\b',b,t)
    t=re.sub(r"[A-Za-z]+",lambda m:f"[[ {IPA[m[0].lower()]} ]]" if m[0].lower() in IPA else m[0],t); out=[]
    for ss in re.split(r'(?<=[.!?:])\s+',t):
        c=SynthesisConfig(length_scale=V[v][1],noise_scale=.7,noise_w_scale=.9); a=np.concatenate([x.audio_float_array for x in M[v].synthesize(ss,c)]); sr=M[v].config.sample_rate; a=np.interp(np.arange(int(len(a)*SR/sr))*sr/SR,np.arange(len(a)),a).astype(np.float32); nz=np.where(abs(a)>.01)[0]; out+=[a[max(0,nz[0]-300):nz[-1]+1500],np.zeros(int(.34*SR),np.float32)]
    a=np.concatenate(out[:-1]); a*=.12/np.sqrt(np.mean(a[abs(a)>.02]**2)); np.save(f'{H}/voice/{i:02d}.npy',a); D.append(len(a)/SR); allx+=[a,np.zeros(int(.65*SR),np.float32)]
json.dump(D,open(H+'/d.json','w')); x=np.concatenate(allx).clip(-.98,.98); w=wave.open(H+'/voice/n.wav','wb'); w.setnchannels(1); w.setsampwidth(2); w.setframerate(SR); w.writeframes((x*32767).astype(np.int16).tobytes()); w.close()
subprocess.run(['ffmpeg','-y','-loglevel','error','-i',H+'/voice/n.wav','-b:a','96k',H+'/voice/narration.mp3']); os.remove(H+'/voice/n.wav'); print('minutes',round(len(x)/SR/60,1))
import collections; q=collections.Counter()
for (s,_,_),d in zip(L,D): q[s]+=d
print({k:round(v) for k,v in q.items()})
