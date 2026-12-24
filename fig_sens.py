import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
W=json.load(open('res_wind.json')); E=json.load(open('res_eps.json')); Cp=json.load(open('res_cap.json'))
fig,ax=plt.subplots(1,3,figsize=(11,3.4)); c={'50':'#2f6b9a','100':'#c0392b'}
for H in ('50','100'):
    v=[0,10,15,20,25,30,35]; ax[0].plot(v,[W[H][f'v{k}'] for k in v],'o-',color=c[H],label=f'{H} m masts')
    e=sorted(float(k) for k in E[H]); ax[1].plot(e,[E[H][str(k) if str(k) in E[H] else k] for k in e],'o-',color=c[H],label=f'{H} m masts')
    z=[5,25,50,75,100,105]; lo=[Cp[H][f'robust_z{k}'][0] for k in z]; hi=[Cp[H][f'robust_z{k}'][1] for k in z]
    ax[2].fill_betweenx(z,lo,hi,color=c[H],alpha=.25); ax[2].plot(lo,z,'-',color=c[H]); ax[2].plot(hi,z,'-',color=c[H],label=f'{H} m masts')
ax[0].axvline(25,ls=':',c='k'); ax[0].set_xlabel('design wind speed, m/s'); ax[0].set_ylabel('usable pit floor, %'); ax[0].set_title('(a) wind speed (3 % sag)')
ax[1].axvline(3,ls=':',c='k'); ax[1].set_xlabel('sag limit ε, %'); ax[1].set_ylabel('usable pit floor, %'); ax[1].set_title('(b) sag limit (25 m/s)')
ax[2].axvspan(35,65,color='0.85',zorder=0); ax[2].axhline(100,ls=':',c='k'); ax[2].text(66,101,'rim',fontsize=8)
ax[2].set_xlabel('suspended mass, t'); ax[2].set_ylabel('platform height above floor, m'); ax[2].set_title('(c) feasible mass at pit centre')
for a in ax: a.grid(alpha=.3); a.legend(fontsize=8,frameon=False)
fig.tight_layout(); fig.savefig('figures/fig_sensitivity.png',dpi=250)
