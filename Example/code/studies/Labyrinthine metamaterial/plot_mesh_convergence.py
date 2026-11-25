import csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(r'D:\Logiciels\labyrinth_gbms_work\refinement')
STUDY=Path(r'C:\Users\installadm\Desktop\Julia\Dev\HomoLib\Example\code\studies\Labyrinthine metamaterial')
OUT=ROOT/'comparison'
OUT.mkdir(exist_ok=True)

def read(path):
    return np.genfromtxt(path,delimiter=',',names=True)

levels=[]
candidates=[(174498,STUDY/'results'/'guided_174498'),
            (311368,ROOT/'guided_311368'),(469737,ROOT/'guided_469737')]
plateinfo=ROOT/'mesh_h2_plate2p8'/'nodes.txt'
if plateinfo.exists():
    candidates.append((int(plateinfo.read_text().strip()),ROOT/'guided_plate_refined'))
for n,p in candidates:
    file=p/'transfer_dense.csv'
    if file.exists():
        levels.append((n,read(file)))
if len(levels)<2:
    raise RuntimeError('Need at least two solved mesh levels')

fig,(ax,err)=plt.subplots(2,1,figsize=(11.5,7.5),sharex=True,
                         gridspec_kw={'height_ratios':[2,1]},layout='constrained')
for n,d in levels:
    ax.plot(d['frequency_Hz'],d['TF_dB'],label=f'{n:,} nœuds'.replace(',',' '),lw=1.5)
ax.set(ylabel='Transmission (dB)',title='Convergence du maillage solide — faces guidées, sans air\nGéométrie, matériau, excitation et conditions aux limites identiques')
ax.legend()
summary=[]
for (na,a),(nb,b) in zip(levels,levels[1:]):
    assert np.array_equal(a['frequency_Hz'],b['frequency_Hz'])
    dif=b['TF_dB']-a['TF_dB']
    err.plot(a['frequency_Hz'],dif,label=f'{na} → {nb}',lw=1)
    for lo,hi in [(20,2000),(20,800),(800,1400),(1400,2000)]:
        pick=(a['frequency_Hz']>=lo)&(a['frequency_Hz']<=hi)
        sub=np.abs(dif[pick]);freq=a['frequency_Hz'][pick]
        summary.append(dict(coarse_nodes=na,fine_nodes=nb,band_start_Hz=lo,
                            band_end_Hz=hi,max_abs_change_dB=float(sub.max()),
                            frequency_of_max_Hz=float(freq[sub.argmax()]),
                            rms_change_dB=float(np.sqrt(np.mean(sub**2)))))
err.axhline(0,color='black',lw=.5)
err.axhline(.5,color='gray',lw=.6,ls='--');err.axhline(-.5,color='gray',lw=.6,ls='--')
err.set(xlabel='Fréquence (Hz)',ylabel='Écart entre niveaux (dB)',xlim=(20,2000))
err.legend()
for axis in (ax,err):axis.grid(alpha=.25)
fig.savefig(OUT/'solid_mesh_convergence.png',dpi=180)
fig.savefig(OUT/'solid_mesh_convergence.pdf')
with (OUT/'solid_convergence_metrics.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=summary[0].keys());writer.writeheader();writer.writerows(summary)
extrema=[]
for n,d in levels:
    y=d['TF_dB'];freq=d['frequency_Hz']
    for kind,idx in [('maximum',np.where((y[1:-1]>y[:-2])&(y[1:-1]>=y[2:]))[0]+1),
                     ('minimum',np.where((y[1:-1]<y[:-2])&(y[1:-1]<=y[2:]))[0]+1)]:
        for i in idx:extrema.append(dict(nodes=n,type=kind,frequency_Hz=freq[i],TF_dB=y[i]))
with (OUT/'solid_extrema.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=extrema[0].keys());writer.writeheader();writer.writerows(extrema)
print(json.dumps(summary,indent=2))
print(OUT/'solid_mesh_convergence.png')
