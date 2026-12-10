import re,sys,glob,datetime as dt,statistics as st
def ts(s): return dt.datetime.strptime(s,"%Y-%m-%dT%H:%M:%SZ")
rows=[]
for f in sys.argv[1:]:
    L=open(f,errors='ignore').read().splitlines()
    wall=0;start=None
    for l in L:
        m=re.match(r"=== CHANG \d+ (\S+)",l)
        if m: start=ts(m.group(1))
        m=re.match(r"=== EXIT=\S+ (\S+)",l)
        if m and start: wall+=(ts(m.group(1))-start).total_seconds(); start=None
    steps={}
    for l in L:
        m=re.match(r"\s*step\s+(\d+)\s+u =\s*(\S+)\s+F =\s*(\S+).*stagg = (\d+)",l)
        if m: steps[int(m.group(1))]=(float(m.group(3)),int(m.group(4)))
    if not steps: continue
    pk=max(steps,key=lambda k:abs(steps[k][0]))
    it=sum(steps[k][1] for k in steps if k<=pk)
    n=len(steps)
    print(f"{f.split('/')[-1][2:-4]:32s} buoc_dinh={pk:4d} F={abs(steps[pk][0]):8.2f} stagg_toi_dinh={it:6d} tb/buoc={it/pk:6.2f} tuong/buoc(s)={wall/max(n,1):6.1f}")
