import subprocess, json
from concurrent.futures import ThreadPoolExecutor
BIN="/home/claude/ns-3.38/build/scratch/ns3.38-pbrx-sim-optimized"
base=["--mode=1","--near=1","--channel=range","--side=3000","--depthMax=1500","--sinks=200","--nodes=2250",
      "--lambda=0.5","--sigmaD=0","--routeFlag=0","--zjit=0","--srcMargin=500","--e0=1000000","--fullPhase=1",
      "--jitter=0.1","--mobility=random","--fixedSpeed=1","--reflectVel=1"]
cases=[("nearest",v,T) for (v,T) in [(0.0,30),(0.3,30),(1.0,30),(1.0,60),(3.0,10)]] + \
      [("greedy",v,T) for (v,T) in [(0.0,30),(0.3,30),(0.3,120),(1.0,10),(1.0,30),(1.0,60),(3.0,10),(3.0,30)]]
jobs=[(r,v,T,s) for (r,v,T) in cases for s in (11,12,13)]
def run(j):
    r,v,T,s=j; ts=max(100,3*T+50)
    out=subprocess.run([BIN]+base+[f"--rankDepth={int(r=='greedy')}",f"--speed={v}",f"--hello={T}",f"--seed={s}",f"--tstart={ts}",f"--tmax={ts+1400}"],capture_output=True,text=True).stdout
    d=json.loads(out.strip().splitlines()[-1]); d.update(rule=r,v=v,T=T,seed=s); return d
with ThreadPoolExecutor(2) as ex, open("v5.jsonl","a") as f:
    for d in ex.map(run,jobs):
        f.write(json.dumps(d)+"\n"); f.flush(); print(d["rule"],d["v"],d["T"],d["seed"],d["pdr"],flush=True)
