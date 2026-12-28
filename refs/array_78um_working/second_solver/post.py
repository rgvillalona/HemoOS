# Post-processing of the random-set results into the tables the script prints (no solving here).
import csv, math, collections, sys
TF=[100,200,250,300,350,400,500,600]
SHARE=[3.0789627447245613,19.864691216688065,30.426865870257085,40.66076577984451,49.94393896083408,58.046779429667474,70.59516080572068,79.39864857372008]
EDGES=[0,10,20,30,40,50,60,80,100]
def load(fn):
    rows=list(csv.DictReader(open(fn)))
    for r in rows:
        for k in r:
            if k in ('how','pattern'): continue
            try: r[k]=float(r[k])
            except: pass
    return rows
def sd(v):
    if len(v)<2: return float('nan')
    m=sum(v)/len(v); return (sum((x-m)**2 for x in v)/(len(v)-1))**.5
def avg(v): return sum(v)/len(v) if v else float('nan')
def binof(s):
    x=100*s/19
    for b in range(8):
        if (x>=EDGES[b] if b==0 else x>EDGES[b]) and x<=EDGES[b+1]: return b
def binom(n,k,p): return math.comb(n,k)*p**k*(1-p)**(n-k)
for name,actual_sets,actual_cases in (('default',[114,105,135,145,173,176,286,99],[420,970,1696,2225,2427,2047,906]),('measured',[15,14,14,18,12,15,26,13],[47,79,166,207,224,224,109])):
    rows=load(f'mc_{name}_sets.csv'); cases=load(f'mc_{name}_cases.csv'); cond=load(f'cond_{name}_sets.csv')
    nd=int(max(r['draw'] for r in rows))
    print('='*100); print(name.upper(),'random sets:',nd,'draws')
    print(' TF   blocked19% mean (min-max)   nec mean  sd     (min-max)      draws>0   hyp mean sd (n)')
    for L in TF:
        rr=[r for r in rows if r['tf']==L]
        nec=[r['necrotic_pct'] for r in rr]; b=[100*r['blocked19']/19 for r in rr]
        hyp=[r['hypoxic_pct'] for r in rr if not math.isnan(r['hypoxic_pct'])]
        print(f" {L:4d}  {avg(b):5.1f} ({min(b):.1f}-{max(b):.1f})   {avg(nec):7.3f} {sd(nec):6.3f} ({min(nec):.2f}-{max(nec):.2f})   {sum(1 for x in nec if x>0):3d} of {len(nec)}   {avg(hyp):6.2f} {sd(hyp):5.2f} ({len(hyp)})")
    # by batches of 16 draws
    print(' batches of 16 draws: necrosis mean / draws with any, per TF 350,400,500,600')
    for b0 in range(0,nd,16):
        out=[]
        for L in (350,400,500,600):
            nec=[r['necrotic_pct'] for r in rows if r['tf']==L and b0<r['draw']<=b0+16]
            out.append(f"{avg(nec):6.2f}/{sum(1 for x in nec if x>0):2d}")
        print('   draws',b0+1,'-',b0+16,':','  '.join(out))
    # post-stratified by inner blocked count, with conditional sets added
    print(' post-stratified by the number of the inner 19 blocked (random sets + conditional sets at that TF):')
    for L in (350,400,500,600):
        p=SHARE[TF.index(L)]/100
        data=collections.defaultdict(list)
        for r in rows:
            if r['tf']==L: data[int(r['blocked19'])].append(r['necrotic_pct'])
        for r in cond:
            if r['tf']==L: data[int(r['inner_blocked'])].append(r['necrotic_pct'])
        tot=0; totp=0; miss=0
        line=[]
        for s in range(20):
            w=binom(19,s,p)
            if data[s]:
                tot+=w*avg(data[s]); totp+=w*sum(1 for x in data[s] if x>0)/len(data[s])
                line.append(f"{s}:{len(data[s])}/{avg(data[s]):.2f}/{sum(1 for x in data[s] if x>0)}")
            else: miss+=w
        print(f"   TF {L}: mean {tot:.3f}%, P(any) {totp:.4f} (weight of strata without data {miss:.4f})")
        print('      s:n/mean/n>0  '+'  '.join(line))
    # share table
    print(' necrosis against the share of the inner 19 blocked (every set of the random sample):')
    print('   bin         sets  mean   (min-max)   sets>0 | actual sets')
    bins=collections.defaultdict(list)
    seen=set()
    for r in rows:
        key=r['pattern']
        if key in seen: continue
        seen.add(key); bins[binof(r['blocked19'])].append(r)
    print('   distinct sets:',len(seen),'of',len(rows))
    for b in range(8):
        v=[r['necrotic_pct'] for r in bins[b]]
        print(f"   {EDGES[b]:3d} to {EDGES[b+1]:3d}  {len(v):4d}  {avg(v):6.3f} ({min(v):.2f}-{max(v):.2f})  {sum(1 for x in v if x>0):3d} | {actual_sets[b]}")
    v=[r['necrotic_pct'] for b in bins for r in bins[b] if r['blocked19'] in (9,10)]
    print(f"   9 or 10 of 19 blocked: {len(v)} sets, {avg(v):.3f} ({min(v):.2f}-{max(v):.2f}), sets>0 {sum(1 for x in v if x>0)}")
    bys=collections.defaultdict(list)
    for b in bins:
        for r in bins[b]: bys[int(r['blocked19'])].append(r)
    print('   by number blocked: s: sets, sets>0, max nec, lowest Pmin among solved')
    for s in sorted(bys):
        v=bys[s]; pm=[r['pmin_scored'] for r in v if r['how']=='solved']
        print(f"     {s:2d}: {len(v):3d} {sum(1 for r in v if r['necrotic_pct']>0):3d}  max {max(r['necrotic_pct'] for r in v):6.2f}  minPmin {min(pm) if pm else float('nan'):.3f}  solved {len(pm)}")
    # neighbour table (distinct sets)
    print(' blocked vessel territory by number of blocked neighbours (random sample, distinct sets):')
    seen=set(); pat={(int(r['draw']),int(r['tf'])):r['pattern'] for r in rows}
    byk=collections.defaultdict(list); bykbin=collections.defaultdict(lambda: collections.defaultdict(list))
    s19={(int(r['draw']),int(r['tf'])):int(r['blocked19']) for r in rows}
    keep=set()
    for key,p in pat.items():
        if p in seen: continue
        seen.add(p); keep.add(key)
    for c in cases:
        key=(int(c['draw']),int(c['tf']))
        if key not in keep: continue
        k=int(c['blocked_neighbours']); byk[k].append(c['territory_necrotic_pct']); bykbin[binof(s19[key])][k].append(c['territory_necrotic_pct'])
    tot=sum(len(byk[k]) for k in byk)
    for k in range(7):
        v=byk[k]
        print(f"   {k}: cases {len(v):5d} ({100*len(v)/tot:4.1f}%; actual {actual_cases[k]} = {100*actual_cases[k]/sum(actual_cases):4.1f}%)  mean {avg(v):7.3f} ({min(v):.1f}-{max(v):.1f})  cases>0 {sum(1 for x in v if x>0)} ({100*sum(1 for x in v if x>0)/len(v):.1f}%)")
    # re-weighted to the actual number of sets in each bin
    print(' the same, re-weighted to the actual number of sets in each share bin:')
    for k in range(7):
        n=0;ssum=0;npos=0
        for b in range(8):
            if not bins[b]: continue
            f=actual_sets[b]/len(bins[b])
            v=bykbin[b][k]; n+=f*len(v); ssum+=f*sum(v); npos+=f*sum(1 for x in v if x>0)
        print(f"   {k}: cases {n:7.1f} (actual {actual_cases[k]})  mean {ssum/n if n else float('nan'):7.3f}  cases>0 {npos:6.1f}")
    print(' share table re-weighted total: mean necrosis over all sets =', sum(actual_sets[b]*avg([r['necrotic_pct'] for r in bins[b]]) for b in range(8))/sum(actual_sets))
    print(' conditional sets:')
    grp=collections.defaultdict(list)
    for r in cond: grp[(int(r['tf']),int(r['inner_blocked']))].append(r)
    for key in sorted(grp):
        v=[r['necrotic_pct'] for r in grp[key]]; h=[r['hypoxic_pct'] for r in grp[key]]
        print(f"   TF {key[0]} with {key[1]} of 19 blocked: n {len(v)} nec mean {avg(v):.2f} sd {sd(v):.2f} ({min(v):.2f}-{max(v):.2f}) >0: {sum(1 for x in v if x>0)}  hyp mean {avg(h):.1f}  blocked61 {avg([r['blocked61'] for r in grp[key]]):.1f}")
