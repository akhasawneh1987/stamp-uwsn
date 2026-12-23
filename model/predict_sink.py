import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import json, model4, collide
N, SIDE, DMAX, R, DMIN = 2250, 3000.0, 1500.0, 250.0, 0.5
lam=N/(SIDE*SIDE*DMAX); rs=200/SIDE**2
sys.path.insert(0,os.path.join(HERE,'..','aquasim')); from run_sink import CASES
out=[]
for v,T,Ts in list(dict.fromkeys(CASES+[(0.0,30,20)])):
    f=lambda q: model4.evaluate_frozen(lam,R,DMIN,v,T,DMAX,rs,rule="nearest",Ts=Ts,qh=q)
    p,x=f(0.95); q=collide.q_success(lam,R,T,0.5,N,x); p,x=f(q)
    out.append(dict(v=v,T=T,Ts=Ts,pdr=p,tx=x,q=q)); print(out[-1],flush=True)
    json.dump(out,open(os.path.join(HERE,'..','results','pred_sink.json'),'w'),indent=1)
