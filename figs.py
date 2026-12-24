import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
OUT='figures/'
# --- Fig disturbance
M=np.load('ref_z3_60.npy')
tab={1:[76.5,70.5,49.8,47.7],2:[76.5,76.5,56.0,55.5],3:[82.0,76.5,62.5,62.5],4:[84.0,80.0,72.0,69.3],5:[87.0,87.0,79.3,77.8]}
fig,ax=plt.subplots(1,2,figsize=(9.5,3.6),gridspec_kw={'width_ratios':[1.35,1]})
cm=ListedColormap(['#eeeeee','#dbe8f7','#aac8ee','#6fa3e0','#2a78d4'])
ax[0].imshow(M,origin='lower',extent=[-6,6,-4,4],cmap=cm,vmin=-.5,vmax=4.5,interpolation='nearest')
ax[0].set_title('(a) z = 3 m: last level passed'); ax[0].set_xlabel('x, m'); ax[0].set_ylabel('y, m')
import matplotlib.patches as mp
ax[0].legend(handles=[mp.Patch(facecolor=cm(i),edgecolor='k',lw=.3,label=l) for i,l in enumerate(['none','A nominal','B + payload','C + wind','D + tilt'])],loc='center left',bbox_to_anchor=(1.01,.5),frameon=False,fontsize=9)
z=list(tab); cols=['#2a78d4','#18a87b','#f0a020','#e8603c']; mk='osd^'
for k,(lab) in enumerate(['A nominal','B + payload','C + wind','D + tilt']):
    ax[1].plot(z,[tab[i][k] for i in z],marker=mk[k],color=cols[k],lw=2,label=lab)
ax[1].set_xlabel('platform height z, m'); ax[1].set_ylabel('usable footprint, %'); ax[1].set_title('(b) usable fraction of 12 × 8 m'); ax[1].grid(alpha=.3); ax[1].legend(fontsize=9,frameon=False); ax[1].set_ylim(40,90); ax[1].set_xticks(z)
fig.tight_layout(); fig.savefig(OUT+'fig_disturbance.png',dpi=250); plt.close(fig)

# --- Fig joint
oat=json.load(open('res_oat.json'))
labs=['payload\nonly','wind\nonly','mast tilt\nonly','sag only\n(50 t)','sag only\n(35 t)','intersection\n(sag at 50 t)','intersection\n(sag at 35 t)','payload\n+ sag','payload\n+ wind + sag','all\ntogether']
v50=[100,100,100,100,78.6,100,78.6,78.6,71.4,71.4]; v100=[100,100,100,92.9,57.1,92.9,57.1,57.1,50.0,50.0]
fig,ax=plt.subplots(figsize=(10,3.9)); x=np.arange(len(labs)); w=.38
b1=ax.bar(x-w/2,v50,w,color='#2f6b9a',label='50 m masts, 3 % sag'); b2=ax.bar(x+w/2,v100,w,color='#c0392b',label='100 m masts, 3 % sag')
for b,v in list(zip(b1,v50))+list(zip(b2,v100)): ax.text(b.get_x()+b.get_width()/2,v+1,f'{v:.0f}',ha='center',fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(labs,fontsize=8); ax.set_ylabel('usable pit floor, %'); ax.set_ylim(0,112); ax.legend(loc='lower left',fontsize=9); ax.grid(axis='y',alpha=.3)
ax.set_title('Usable pit floor for single effects, their intersection and the joint test (5 m grid)')
fig.tight_layout(); fig.savefig(OUT+'fig_joint.png',dpi=250); plt.close(fig)
