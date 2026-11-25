"""Transmission du quart : cas sans air et cas couplés disponibles."""
from pathlib import Path
import csv,os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(r'D:\Logiciels\labyrinth_gbms_work\refinement')
out=root/'comparison';out.mkdir(exist_ok=True)
fig,ax=plt.subplots(figsize=(11,6),layout='constrained')
nodes=int(os.environ.get('LAB_SOLID_NODES','469737'))
solid=Path(os.environ.get('LAB_RESPONSE_OUT',str(root/'guided_469737')))
fsi=root/f'fsi_{nodes}_originalair'
tables=[]
for label,path in [('Sans air',solid),
                   ('Cavité fermée',fsi/'air_closed'),
                   ('Air ouvert',fsi/'air_open')]:
    if not (path/'basis_converged.txt').exists(): continue
    data=np.genfromtxt(path/'transfer.csv',delimiter=',',names=True)
    tables.append((label,data))
    ax.plot(data['frequency_Hz'],data['TF_dB'],label=label)
ax.set(xlabel='Fréquence (Hz)',ylabel='Transmission (dB)',xlim=(20,2000),
       title=f'Quart guidé — solide à {nodes:,} nœuds\nConvergence complète du maillage non établie'.replace(',',' '))
ax.grid(alpha=.25);ax.legend()
fig.savefig(out/f'transmission_solid_air_{nodes}.png',dpi=180)
fig.savefig(out/f'transmission_solid_air_{nodes}.pdf')
with (out/f'transmission_solid_air_{nodes}.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['frequency_Hz']+[label+'_dB' for label,_ in tables])
    for i,hz in enumerate(tables[0][1]['frequency_Hz']):
        writer.writerow([hz]+[data['TF_dB'][i] for _,data in tables])
print(out/f'transmission_solid_air_{nodes}.png')
