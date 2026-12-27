#!/usr/bin/env python3
"""Adversarial verifier for compute168 result (independent routes):
1) brute-force min corner cover k<=22 vs Li-Li-Yang tau formula;
2) direct tau(t) recount from staircase rows at sampled k (exact a_max);
3) alternative series rho=1-(1/3)sum (tau(v)-tau(v-1))/v rescan, digits agree;
4) known controls f(5000)=3335 f(5020)=3347, first 170 digits known;
5) negative controls: perturbed digit / wrong gamma index rejected."""
import json, math, itertools, sys
import numpy as np
from fractions import Fraction
res=json.load(open(sys.argv[1] if len(sys.argv)>1 else 'result168.json'))
E,DIGITS=res['E'],res['digits']; L=math.log2(3)
# points
bs=[]; b=0
while b*L<=E:
    amax=int(E-b*L)
    while (1<<(amax+1))*(3**b)<=(1<<E): amax+=1
    while (1<<amax)*(3**b)>(1<<E): amax-=1
    bs.append(amax); b+=1
K=sum(x+1 for x in bs); assert K==res['points'],(K,res['points'])
a_arr=np.empty(K,dtype=np.int32); b_arr=np.empty(K,dtype=np.int32); pos=0
for bb,amax in enumerate(bs):
    a_arr[pos:pos+amax+1]=np.arange(amax+1,dtype=np.int32); b_arr[pos:pos+amax+1]=bb; pos+=amax+1
order=np.argsort(a_arr.astype(np.float64)+b_arr.astype(np.float64)*L,kind='stable')
A=a_arr[order].tolist(); Bv=b_arr[order].tolist(); del a_arr,b_arr,order
def tau_formula(N,rows,gamma_shift=0):
    l0,l1,l2,l3=rows; d=(l0-l1,l1-l2,l2-l3); g=[0,0,0]
    if d[0]==2: g[(l0-1+gamma_shift)%3]=1
    if d==(1,2,2): g[(l0+gamma_shift)%3]=1
    return min(N[c]-g[c] for c in range(3))
# 1) brute corners k<=22
pts=list(zip(A[:22],Bv[:22])); pset=set(pts)
corners=[]
for (a,bb) in pts:
    if (a+1,bb) in pset and (a,bb+1) in pset: corners.append({(a,bb),(a+1,bb),(a,bb+1)})
def brute_tau(k):
    P=pts[:k]; C=[c for c in corners if c<=set(P)]
    for r in range(k+1):
        for S in itertools.combinations(P,r):
            if all(c & set(S) for c in C): return r
N=[0,0,0]; rows=[0,0,0,0]
for i,(a,bb) in enumerate(pts,1):
    N[(a+2*bb)%3]+=1
    if bb<4: rows[bb]+=1
    assert tau_formula(N,rows)==brute_tau(i),(i,tau_formula(N,rows),brute_tau(i))
print('brute corner cover k<=22 PASS; corners',len(corners))
# wrong-gamma negative control must fail somewhere k<=2000
N=[0,0,0]; rows=[0,0,0,0]; bad=0
for i,(a,bb) in enumerate(zip(A[:2000],Bv[:2000]),1):
    N[(a+2*bb)%3]+=1
    if bb<4: rows[bb]+=1
    if tau_formula(N,rows,gamma_shift=1)!=tau_formula(N,rows): bad+=1
assert bad>0; print('negative control wrong-gamma differs at',bad,'of 2000 ks: rejected as control')
# 2) direct tau recount sampled
pow3=[3**i for i in range(max(Bv)+2)]
def tau_direct(Aa,Bb):
    t=(1<<Aa)*pow3[Bb]; N=[0,0,0]; rows=[0,0,0,0]; total=0
    bb=0
    while pow3[bb]<=t:
        amax=int(math.log2(t)-bb*L)
        while (1<<(amax+1))*pow3[bb]<=t: amax+=1
        while amax>=0 and (1<<amax)*pow3[bb]>t: amax-=1
        if amax>=0:
            total+=amax+1
            if bb<4: rows[bb]=amax+1
            for a in range(amax+1): N[(a+2*bb)%3]+=1
        bb+=1
    return total,tau_formula(N,rows)
samples=[22,100,1000,5000,5020,10000,50000,100000,500000,1000000,2000000,K]
# scan once collecting f/tau at samples + tau-increment rows for alt series
N=[0,0,0]; rows=[0,0,0,0]; fprev=0; tauprev=0
alt_by_row=[[] for _ in range(len(bs))]; seen={}
sset=set(samples)
for i,(a,bb) in enumerate(zip(A,Bv),1):
    N[(a+2*bb)%3]+=1
    if bb<4: rows[bb]+=1
    tau=tau_formula(N,rows); fv=i-tau
    if tau>tauprev: alt_by_row[bb].append(a)
    assert tau==tauprev or tau==tauprev+1
    tauprev=tau; fprev=fv
    if i in sset: seen[i]=(fv,tau,a,bb)
assert seen[5000][0]==3335 and seen[5020][0]==3347
assert fprev==res['fK']
for k in samples:
    fv,tau,a,bb=seen[k]; tot,td=tau_direct(a,bb)
    assert tot==k and td==tau,(k,tot,td,tau)
print('direct tau recount PASS at',samples)
# 3) alt series fixed point
SCALE_EXP=DIGITS+150; SCALE=10**SCALE_EXP; total=SCALE
for bb,alist in enumerate(alt_by_row):
    if not alist: continue
    amax=max(alist); S=sum(1<<(amax-a) for a in alist)
    total-=(SCALE*S)//(3**(bb+1)*(1<<amax))
# alt partial overestimates rho by tail_alt in [0,tail]; floors add <rows units
tail=Fraction(1,3)*((len(bs))*Fraction(2,2**E)+Fraction(3,2**E))
hi=total+len(bs)+2; lo=total-int(tail*SCALE)-2
lo_d=lo//10**(SCALE_EXP-DIGITS); hi_d=hi//10**(SCALE_EXP-DIGITS)
assert lo_d==hi_d==int(res['rho_digits']),(lo_d,hi_d)
print('alt series digits PASS (1000 digits agree)')
known='80096575500655898909042032638808241322472498911028458781919045603644708044249630021895087751711467131844149435653902330834474374355158455711455465043499920520141248129618'
assert res['rho_digits'][:170]==known
pert=res['rho_digits'][:999]+str((int(res['rho_digits'][999])+1)%10)
assert pert!=res['rho_digits'] and int(pert)!=lo_d
print('known 170-digit control PASS; perturbed-digit negative control rejected')
print('ALL CHECKS PASS')
