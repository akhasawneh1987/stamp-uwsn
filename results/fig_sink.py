import os
HERE = os.path.dirname(os.path.abspath(__file__))
import json,collections,statistics as st,math
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
C=["#2a78d6","#eb6834","#1baf7a","#eda100"]; MK=["o","s","^","D"]; INK,INK2,GRID="#0b0b0b","#52514e","#e4e3df"
plt.rcParams.update({"font.family":"serif","font.size":9,"axes.labelsize":9,"legend.fontsize":7.5,"xtick.labelsize":8,"ytick.labelsize":8,
 "axes.edgecolor":INK2,"axes.labelcolor":INK,"xtick.color":INK2,"ytick.color":INK2,"axes.grid":True,"grid.color":GRID,"grid.linewidth":0.6,
 "axes.spines.top":False,"axes.spines.right":False,"lines.linewidth":1.6,"lines.markersize":5,"legend.frameon":False,"savefig.bbox":"tight","savefig.pad_inches":0.02})
D=collections.defaultdict(list)
for l in open(os.path.join(HERE,'sink.jsonl')):
    d=json.loads(l); D[(d['v'],d['T'],d['Ts'])].append(d['pdr'])
P={(p['v'],p['T'],p['Ts']):p['pdr'] for p in json.load(open(os.path.join(HERE,'pred_sink.json')))}
rs=math.sqrt(200/3000**2)
ser=[(1.0,10),(1.0,30),(3.0,10),(3.0,30)]
fig,axs=plt.subplots(1,2,figsize=(7.0,2.8))
for i,(v,T) in enumerate(ser):
    Ts=[t for t in (2.5,5,10,20,40) if (v,T,t) in D]
    m=[st.mean(D[(v,T,t)]) for t in Ts]; h=[stats.t.ppf(0.975,len(D[(v,T,t)])-1)*st.stdev(D[(v,T,t)])/math.sqrt(len(D[(v,T,t)])) for t in Ts]
    lab=f"v = {v:g} m/s, T = {T} s"
    axs[0].errorbar(Ts,m,yerr=h,fmt=MK[i],color=C[i],capsize=2,label=lab+" (Aqua-Sim)")
    axs[0].plot(Ts,[P[(v,T,t)] for t in Ts],color=C[i],ls="--",lw=1.2)
    x=[v*(t-Ts[0]) for t in Ts]; axs[1].plot(x,[mm/m[0] for mm in m],MK[i],color=C[i],label=lab)
xx=np.linspace(0,120,50); axs[1].plot(xx,np.exp(-rs*xx),color=INK,lw=1.4,label=r"closed form $\exp[-v(T_s-T_{s,\min})\sqrt{\rho_s}]$")
axs[0].set_xscale("log",base=2); axs[0].set_xticks([2.5,5,10,20,40]); axs[0].set_xticklabels(["2.5","5","10","20","40"])
axs[0].set_xlabel("Sink hello period $T_s$ (s)"); axs[0].set_ylabel("PDR"); axs[0].set_title("(a) PDR against the sink period",fontsize=9)
axs[1].set_xlabel(r"Extra sink drift $v\,(T_s-T_{s,\min})$ (m)"); axs[1].set_ylabel("PDR relative to the shortest $T_s$")
axs[1].set_title("(b) Collapse on the drift per sink period",fontsize=9)
h0,l0=axs[0].get_legend_handles_labels(); axs[0].legend(h0,l0,loc="lower left",fontsize=6.8)
axs[1].legend(loc="lower left",fontsize=6.8)
axs[0].text(0.98,0.97,"dashed: STAMP",transform=axs[0].transAxes,ha="right",va="top",fontsize=7,color=INK2)
fig.tight_layout(); os.makedirs(os.path.join(HERE,"figs"),exist_ok=True); fig.savefig(os.path.join(HERE,"figs","Figure_6.pdf")) 
