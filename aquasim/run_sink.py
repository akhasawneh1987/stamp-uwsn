import subprocess, json, sys, os
from concurrent.futures import ThreadPoolExecutor
NS3=os.environ.get("NS3_DIR","ns-3.38")
BIN=os.path.join(NS3,"build/scratch/ns3.38-pbrx-sim-optimized")
ENV=dict(os.environ, LD_LIBRARY_PATH=os.path.join(NS3,"build/lib"))
base=["--mode=1","--near=1","--channel=range","--side=3000","--depthMax=1500","--sinks=200","--nodes=2250","--lambda=0.5",
      "--sigmaD=0","--routeFlag=0","--zjit=0","--srcMargin=500","--e0=1000000","--fullPhase=1","--jitter=0.1",
      "--mobility=random","--fixedSpeed=1","--reflectVel=1"]
TS=400
def run(j):
    v,T,Tsk,seed=j
    out=subprocess.run([BIN]+base+[f"--speed={v}",f"--hello={T}",f"--sinkHello={Tsk}",f"--seed={seed}",f"--tstart={TS}",f"--tmax={TS+1400}"],capture_output=True,text=True,env=ENV).stdout
    L=[json.loads(l) for l in out.strip().splitlines() if l.startswith("{")]
    d=L[0]; d.update(L[1]); d.update(v=v,T=T,Ts=Tsk,seed=seed); return d
CASES=[(v,T,Tsk) for v in (1.0,3.0) for T in (10,30) for Tsk in (5,10,20,40)]+[(0.3,30,Tsk) for Tsk in (5,20,40)]+[(1.0,10,2.5),(3.0,10,2.5)]
if __name__=="__main__":
    outf="sink.jsonl"; done=set()
    if os.path.exists(outf):
        for l in open(outf): d=json.loads(l); done.add((d["v"],d["T"],d["Ts"],d["seed"]))
    jobs=[(v,T,Tsk,s) for s in (11,12,13,14,15) for (v,T,Tsk) in CASES if (v,T,Tsk,s) not in done]
    with ThreadPoolExecutor(2) as ex, open(outf,"a") as f:
        for d in ex.map(run,jobs):
            f.write(json.dumps(d)+"\n"); f.flush()
            print(d["v"],d["T"],d["Ts"],d["seed"],d["pdr"],d["win_J_per_deliv"],flush=True)
