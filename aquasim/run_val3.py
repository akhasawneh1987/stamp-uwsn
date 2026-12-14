import subprocess, json, itertools, sys
from concurrent.futures import ThreadPoolExecutor
BIN="/home/claude/ns-3.38/build/scratch/ns3.38-pbrx-sim-optimized"
base=["--mode=1","--near=1","--channel=range","--mobility=random","--fixedSpeed=1","--side=3000","--depthMax=1500",
      "--nodes=2250","--lambda=0.5","--tmax=1500","--sigmaD=0","--routeFlag=0","--zjit=0","--srcMargin=500","--e0=1000000","--reflectVel=1"]
cases=[(200,0.0,10),(200,0.0,30),(200,0.0,120)]+[(200,v,T) for v in [0.3,1.0,3.0] for T in [10,30,60,120]]
jobs=[(s,v,T,seed) for (s,v,T) in cases for seed in [11,12,13]]
def run(j):
    s,v,T,seed=j
    out=subprocess.run([BIN]+base+[f"--sinks={s}",f"--speed={v}",f"--hello={T}",f"--seed={seed}"],capture_output=True,text=True).stdout
    d=json.loads(out.strip().splitlines()[-1]); d.update(sinks=s,v=v,T=T,seed=seed); return d
with ThreadPoolExecutor(2) as ex, open("val3.jsonl","a") as f:
    for d in ex.map(run,jobs):
        f.write(json.dumps(d)+"\n"); f.flush()
        print(d["sinks"],d["v"],d["T"],d["seed"],d["pdr"],flush=True)
