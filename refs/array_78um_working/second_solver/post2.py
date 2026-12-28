# Further post-processing (no solving): bounds, margins and resampled bands.
import csv, math, collections, random
random.seed(7)
TF=[100,200,250,300,350,400,500,600]
EDGES=[0,10,20,30,40,50,60,80,100]
def load(fn):
    rows=list(csv.DictReader(open(fn)))
    for r in rows:
        for k in r:
            if k in ('how','pattern','set','label'): continue
            try: r[k]=float(r[k])
            except: pass
    return rows
def avg(v): return sum(v)/len(v) if v else float('nan')
def sd(v):
    if len(v)<2: return float('nan')
    m=avg(v); return (sum((x-m)**2 for x in v)/(len(v)-1))**.5
def binof(s):
    x=100*s/19
    for b in range(8):
        if (x>=EDGES[b] if b==0 else x>EDGES[b]) and x<=EDGES[b+1]: return b
def q(v,p):
    v=sorted(v); i=p*(len(v)-1); lo=int(math.floor(i)); hi=min(lo+1,len(v)-1); return v[lo]+(v[hi]-v[lo])*(i-lo)

D=load('mc_default_sets.csv'); M=load('mc_measured_sets.csv')
print("== DEFAULT: margins by TF (160 draws)")
for L in TF:
    rr=[r for r in D if r['tf']==L]
    dm=[r['dmax_um'] for r in rr]
    pm=[r['pmin_scored'] for r in rr if r['how']=='solved']
    print(f"  TF {L}: dmax um mean {avg(dm):6.1f} max {max(dm):6.1f}; draws with dmax>135: {sum(1 for x in dm if x>135):3d}, >190: {sum(1 for x in dm if x>190):3d}; solved {len(pm):3d}, lowest Pmin among solved {min(pm) if pm else float('nan'):.3f}; how: {dict(collections.Counter(r['how'] for r in rr))}")
# hypoxia over all 160 draws: known for solved and mono7 (exactly 0); unknown for mono07/dist
print("== DEFAULT: hypoxic share, bounds over all 160 draws")
bydraw=collections.defaultdict(dict)
for r in D: bydraw[int(r['draw'])][int(r['tf'])]=r
for L in TF:
    lo=[];hi=[];first48=[]
    unk=0
    for d in sorted(bydraw):
        r=bydraw[d][L]
        h=r['hypoxic_pct']
        if r['how'] in ('solved',) : lo.append(h); hi.append(h)
        elif r['how']=='mono7': lo.append(0.0); hi.append(0.0)
        else:
            unk+=1
            # upper bound: hypoxia+necrosis of the nearest solved superset in the same draw (larger TF)
            ub=None
            for L2 in TF[TF.index(L)+1:]:
                r2=bydraw[d][L2]
                if r2['how']=='solved': ub=r2['hypoxic_pct']+r2['necrotic_pct']; break
            lo.append(0.0); hi.append(ub if ub is not None else float('nan'))
        if d<=48: first48.append(h)
    hi2=[x for x in hi if not math.isnan(x)]
    print(f"  TF {L}: unknown {unk:3d}; mean between {avg(lo):6.3f} and {avg(hi2):6.3f} (n with bound {len(hi2)}); first 48 draws: {avg(first48):6.3f} sd {sd(first48):6.3f} max {max(first48):5.1f}; draws with any hypoxia among first 48: {sum(1 for x in first48 if x>0)}")
print("== DEFAULT: 48 full draws, hypoxia and necrosis against inner count at TF 500 and 600")
for L in (500,600):
    by=collections.defaultdict(list)
    for d in range(1,49):
        r=bydraw[d][L]; by[int(r['blocked19'])].append(r['hypoxic_pct'])
    print("  TF",L,"  ".join(f"{s}:{len(by[s])}/{avg(by[s]):.1f}" for s in sorted(by)))
# default: necrosis sets per draw at TF 600 - distribution
n600=sorted([bydraw[d][600]['necrotic_pct'] for d in bydraw],reverse=True)
print("== DEFAULT TF 600 necrosis, sorted top 26:",[round(x,2) for x in n600[:26]])
# bootstrap of the 160-draw mean and count at TF 600 and 500
for L in (500,600):
    v=[bydraw[d][L]['necrotic_pct'] for d in bydraw]
    ms=[];cs=[];mx=[]
    for _ in range(20000):
        s=[random.choice(v) for _ in range(160)]
        ms.append(avg(s)); cs.append(sum(1 for x in s if x>0)); mx.append(max(s))
    print(f"  bootstrap TF {L}: mean {avg(ms):.3f} [5% {q(ms,.05):.3f}, 25% {q(ms,.25):.3f}, 50% {q(ms,.5):.3f}, 75% {q(ms,.75):.3f}, 95% {q(ms,.95):.3f}]; count [5% {q(cs,.05):.0f}, 50% {q(cs,.5):.0f}, 95% {q(cs,.95):.0f}]; max [5% {q(mx,.05):.1f}, 50% {q(mx,.5):.1f}, 95% {q(mx,.95):.1f}]")
print("== MEASURED: margins by TF (32 draws)")
bydm=collections.defaultdict(dict)
for r in M: bydm[int(r['draw'])][int(r['tf'])]=r
for L in TF:
    rr=[r for r in M if r['tf']==L]
    pm=[r['pmin_scored'] for r in rr if r['how']=='solved']
    print(f"  TF {L}: solved {len(pm):2d}, lowest Pmin among solved {min(pm) if pm else float('nan'):.3f}; sets with Pmin<1.0: {sum(1 for x in pm if x<1.0)}; <0.7: {sum(1 for x in pm if x<0.7)}; how {dict(collections.Counter(r['how'] for r in rr))}; draws with any hypoxia {sum(1 for r in rr if r['hypoxic_pct']>0)}")
print("== MEASURED: sets with at most 9 of 19 blocked: Pmin distribution of the solved ones")
pm=sorted([(r['pmin_scored'],int(r['blocked19']),int(r['blocked61']),int(r['tf'])) for r in M if r['blocked19']<=9 and r['how']=='solved'])
print("  n",len(pm)," lowest 10:",pm[:10])
print("== MEASURED: 16-draw resamples of my 32 draws (necrosis mean, count), by TF")
for L in TF:
    v=[bydm[d][L]['necrotic_pct'] for d in bydm]; h=[bydm[d][L]['hypoxic_pct'] for d in bydm]
    ms=[];cs=[];hs=[]
    for _ in range(20000):
        idx=[random.randrange(32) for _ in range(16)]
        s=[v[i] for i in idx]
        ms.append(avg(s)); cs.append(sum(1 for x in s if x>0)); hs.append(avg([h[i] for i in idx]))
    print(f"  TF {L}: nec mean {avg(ms):6.2f} [5% {q(ms,.05):6.2f}, 50% {q(ms,.5):6.2f}, 95% {q(ms,.95):6.2f}]; count [5% {q(cs,.05):.0f}, 50% {q(cs,.5):.0f}, 95% {q(cs,.95):.0f}]; hyp mean {avg(hs):6.2f} [5% {q(hs,.05):6.2f}, 95% {q(hs,.95):6.2f}]")
# neighbour tables: per-set structure and resampled bands
for name,S,actual_sets,actual_cases in (('default',D,[114,105,135,145,173,176,286,99],[420,970,1696,2225,2427,2047,906]),('measured',M,[15,14,14,18,12,15,26,13],[47,79,166,207,224,224,109])):
    C=load(f'mc_{name}_cases.csv')
    seen={}; 
    for r in S:
        if r['pattern'] not in seen: seen[r['pattern']]=(int(r['draw']),int(r['tf']))
    keep=set(seen.values())
    setinfo={(int(r['draw']),int(r['tf'])):r for r in S}
    percase=collections.defaultdict(lambda: collections.defaultdict(list))
    for c in C:
        key=(int(c['draw']),int(c['tf']))
        if key in keep: percase[key][int(c['blocked_neighbours'])].append(c['territory_necrotic_pct'])
    bins=collections.defaultdict(list)
    for key in keep: bins[binof(int(setinfo[key]['blocked19']))].append(key)
    print(f"== {name.upper()}: neighbour table, resampled to the actual number of sets in each share bin (2000 resamples)")
    res=collections.defaultdict(lambda: collections.defaultdict(list))
    for _ in range(2000):
        tot=collections.defaultdict(list)
        for b in range(8):
            for _k in range(actual_sets[b]):
                key=random.choice(bins[b])
                for k,v in percase[key].items(): tot[k].extend(v)
        for k in range(7):
            v=tot[k]
            if not v: continue
            res[k]['n'].append(len(v)); res[k]['mean'].append(avg(v)); res[k]['max'].append(max(v)); res[k]['min'].append(min(v)); res[k]['pos'].append(sum(1 for x in v if x>0)); res[k]['frac'].append(sum(1 for x in v if x>0)/len(v))
    for k in range(7):
        r=res[k]
        print(f"   k={k}: cases {q(r['n'],.05):.0f}-{q(r['n'],.95):.0f} (actual {actual_cases[k]}); mean {avg(r['mean']):.3f} [5% {q(r['mean'],.05):.3f}, 95% {q(r['mean'],.95):.3f}]; max [5% {q(r['max'],.05):.1f}, 50% {q(r['max'],.5):.1f}, 95% {q(r['max'],.95):.1f}]; min 50% {q(r['min'],.5):.1f}; share of cases with necrosis {avg(r['frac']):.4f} [5% {q(r['frac'],.05):.4f}, 95% {q(r['frac'],.95):.4f}] -> of actual cases: {avg(r['frac'])*actual_cases[k]:.1f} [{q(r['frac'],.05)*actual_cases[k]:.1f}, {q(r['frac'],.95)*actual_cases[k]:.1f}]")
    # share table resampled
    print(f"== {name.upper()}: share table, resampled to the actual number of sets")
    for b in range(8):
        v=[setinfo[key]['necrotic_pct'] for key in bins[b]]
        ms=[];mx=[];ps=[]
        for _ in range(4000):
            s=[random.choice(v) for _ in range(actual_sets[b])]
            ms.append(avg(s)); mx.append(max(s)); ps.append(sum(1 for x in s if x>0))
        print(f"   {EDGES[b]:3d}-{EDGES[b+1]:3d}: my sets {len(v):3d}, actual {actual_sets[b]:3d}; mean {avg(ms):6.3f} [5% {q(ms,.05):6.3f}, 95% {q(ms,.95):6.3f}]; max [5% {q(mx,.05):5.1f}, 50% {q(mx,.5):5.1f}, 95% {q(mx,.95):5.1f}]; sets with necrosis [5% {q(ps,.05):.0f}, 50% {q(ps,.5):.0f}, 95% {q(ps,.95):.0f}]; lowest count with necrosis in my sets: {min([int(setinfo[k]['blocked19']) for k in bins[b] if setinfo[k]['necrotic_pct']>0], default=None)}")
    # k=6 detail: per set, max territory vs scored necrosis
    if name=='default':
        tops=sorted([(setinfo[key]['necrotic_pct'],max(percase[key].get(6,[0])),len(percase[key].get(6,[])),sum(1 for x in percase[key].get(6,[]) if x>0)) for key in keep if setinfo[key]['necrotic_pct']>0],reverse=True)
        print("   default necrotic sets: (scored necrosis %, max territory % among k=6, k=6 cases, k=6 cases with necrosis):")
        print("   ",[(round(a,2),round(b,1),c,d) for a,b,c,d in tops])
