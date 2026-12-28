# RUN 2 rows from the saved 140 um default-set output of the SAME 16 draws, through the pairing
# (necrosis at 140 um default -> necrosis at 78 um measured) measured on my own 28 sets. No solving here.
import csv, math, random
random.seed(11)
P=[]
for fn in ('pairs140.csv','pairs78.csv'):
    for r in csv.DictReader(open(fn)):
        P.append((float(r['necrotic_140_default']),float(r['necrotic_78_measured']),int(float(r['inner_blocked']))))
P.sort()
print("pairs (140 um default %, 78 um measured %, inner blocked):")
print("  "+"  ".join(f"({a:.1f},{b:.1f},{s})" for a,b,s in P))
lo=[(a,b) for a,b,s in P if a<45]; hi=[(a,b) for a,b,s in P if a>55]
def fit(pts):
    n=len(pts); mx=sum(a for a,b in pts)/n; my=sum(b for a,b in pts)/n
    sl=sum((a-mx)*(b-my) for a,b in pts)/sum((a-mx)**2 for a,b in pts); ic=my-sl*mx
    res=[b-(sl*a+ic) for a,b in pts]; return sl,ic,(sum(x*x for x in res)/(n-2))**.5
sl1,ic1,s1=fit([(a,b) for a,b in lo if a>20]); sl2,ic2,s2=fit(hi)
print(f"lower family (20-45): 78m = {sl1:.3f} n {ic1:+.2f}, residual sd {s1:.2f}; upper family (>55, all 19 blocked): 78m = {sl2:.3f} n {ic2:+.2f}, residual sd {s2:.2f}")
def g(n, fam=None):
    """one random value of the 78 um measured necrosis for a draw whose 140 um default necrosis is n"""
    if n<8: return 0.0
    if n<11: return random.choice([0.0,0.0,0.3,0.8])
    if n<20:
        base=max(0.0,sl1*n+ic1)
        return max(0.0, random.choice([0.15,0.15,0.6,1.0,1.6])*base) if random.random()<0.9 else 0.0     # onset: mostly below the line, sometimes above
    a=max(0.0,sl1*n+ic1+random.gauss(0,s1)); b=sl2*n+ic2+random.gauss(0,s2)
    if fam=='hi': return max(0.0,b)
    if n<=43: return a
    if n>=59: w=random.random() if fam is None else 0.0
    else: w=random.random()*(n-43)/16
    return max(0.0,a+(b-a)*w) if fam is None else a
def others(k,total,cap,floor=0.0):
    while True:
        sh=random.choice([0.7,1.0,1.5,2.5,4.0])
        v=[random.gammavariate(sh,1.0) for _ in range(k)]; s=sum(v); v=[x*total/s for x in v]
        if max(v)<=cap and min(v)>=floor: return v
def q(v,p):
    v=sorted(v); i=p*(len(v)-1); lo_=int(i); hi_=min(lo_+1,len(v)-1); return v[lo_]+(v[hi_]-v[lo_])*(i-lo_)
def report(name,sims):
    m=[sum(s)/16 for s in sims]; c=[sum(1 for x in s if x>0) for s in sims]; mx=[max(s) for s in sims]
    print(f"{name}: mean {sum(m)/len(m):6.2f} [5% {q(m,.05):6.2f}, 25% {q(m,.25):6.2f}, 50% {q(m,.5):6.2f}, 75% {q(m,.75):6.2f}, 95% {q(m,.95):6.2f}]; draws with necrosis {sum(c)/len(c):5.2f} [5% {q(c,.05):.0f}, 50% {q(c,.5):.0f}, 95% {q(c,.95):.0f}]; max over draws [5% {q(mx,.05):5.1f}, 50% {q(mx,.5):5.1f}, 95% {q(mx,.95):5.1f}]")
N=20000
# TF 300: 140 um default: 0.5 (0.0-5.8), 3 of 16; draw 1 = 1.398
sims=[]
for _ in range(N):
    t=random.uniform(7.2,8.8); third=max(0.01,t-5.8-1.398)
    sims.append([g(5.8),g(1.398),g(min(third,5.8))]+[0.0]*13)
report("TF 300",sims)
# TF 350: 3.7 (0.0-22.0), 6 of 16; draw 1 = 11.850; the heaviest (22.0) has 16 of 19 blocked
sims=[]
for _ in range(N):
    t=random.uniform(3.65,3.75)*16-22.0-11.850
    sims.append([g(22.0),g(11.850)]+[g(x) for x in others(4,t,22.0)]+[0.0]*10)
report("TF 350",sims)
# TF 400: 7.3 (0.0-44.9), 11 of 16; draw 1 = 44.902; the TF 350 heaviest is at least 22.0 here
sims=[]
for _ in range(N):
    t=random.uniform(7.25,7.35)*16-44.902
    H=random.uniform(22.0,min(44.9,22.0+0.6*(t-22.0-25.35)))
    sims.append([g(44.902),g(H)]+[g(x) for x in others(9,t-H,44.9)]+[0.0]*5)
report("TF 400",sims)
# TF 500: 17.1 (0.0-51.4), 14 of 16; draw 1 = 46.123; heaviest 51.4 (18 of 19 blocked)
sims=[]
for _ in range(N):
    t=random.uniform(17.05,17.15)*16-46.123-51.4
    sims.append([g(46.123),g(51.4)]+[g(x) for x in others(12,t,51.4)]+[0.0]*2)
report("TF 500",sims)
# TF 600: 32.7 (1.9-86.1), 16 of 16; draw 1 = 63.677 (17 of 19 blocked); heaviest 86.1 (19 of 19); lightest 1.9
sims=[]
for _ in range(N):
    t=random.uniform(32.65,32.75)*16-63.677-86.1-1.9
    sims.append([g(63.677),g(86.1,'hi'),g(1.9)]+[g(x) for x in others(13,t,86.1,1.9)])
report("TF 600",sims)
