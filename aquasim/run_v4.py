import subprocess, json
from concurrent.futures import ThreadPoolExecutor
BIN="/home/claude/ns-3.38/build/scratch/ns3.38-pbrx-sim-optimized"
base=["--mode=1","--near=1","--channel=range","--side=3000","--depthMax=1500","--sinks=200","--nodes=2250",
      "--lambda=0.5","--sigmaD=0","--routeFlag=0","--zjit=0","--srcMargin=500","--e0=1000000","--fullPhase=1"]
cases=[("meander",v,T) for (v,T) in [(0.3,240),(1.0,30),(1.0,120),(1.0,240),(3.0,30),(3.0,120),(3.0,240)]] + \
      [("random",v,T) for (v,T) in [(0.0,30),(0.3,30),(0.3,120),(1.0,10),(1.0,30),(1.0,60),(1.0,120),(3.0,10),(3.0,30),(3.0,60)]]
jobs=[(mob,v,T,s) for (mob,v,T) in cases for s in (11,12,13)]
def run(j):
    mob,v,T,s=j
    ts=max(100,3*T+50); extra=["--fixedSpeed=1","--reflectVel=1"] if mob=="random" else []
    out=subprocess.run([BIN]+base+extra+[f"--mobility={mob}",f"--speed={v}",f"--hello={T}",f"--seed={s}",f"--tstart={ts}",f"--tmax={ts+1400}"],capture_output=True,text=True).stdout
    d=json.loads(out.strip().splitlines()[-1]); d.update(mob=mob,v=v,T=T,seed=s); return d
with ThreadPoolExecutor(2) as ex, open("v4.jsonl","a") as f:
    for d in ex.map(run,jobs):
        f.write(json.dumps(d)+"\n"); f.flush(); print(d["mob"],d["v"],d["T"],d["seed"],d["pdr"],flush=True)
