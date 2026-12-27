#!/usr/bin/env python3
"""Erdos #168 density rho digits, conditional on Li-Li-Yang arXiv:2612.11149
tau(t)=min_c(N_c(t)-gamma_c(t)) and Graham-Spencer-Witsenhausen series
rho=(1/3) sum_{k in K} 1/d_k, d_k 3-smooth increasing, K={k:f(k)>f(k-1)},
f(k)=k-tau(d_k). Fresh implementation 2026-12-27.
Usage: compute168.py E DIGITS OUTFILE
Points 2^a 3^b <= 2^E sorted by float key a+b*log2(3); adjacent gaps checked,
small-gap adjacencies verified by exact integer comparison.
"""
import sys, math, json, time
import numpy as np
E=int(sys.argv[1]); DIGITS=int(sys.argv[2]); OUT=sys.argv[3]
t0=time.time(); L=math.log2(3)
bs=[]; 
b=0
while b*L<=E:
    amax=int(E-b*L)
    # exact adjust amax: 2^amax*3^b<=2^E<2^(amax+1)*3^b
    while (1<<(amax+1))*(3**b)<=(1<<E): amax+=1
    while (1<<amax)*(3**b)>(1<<E): amax-=1
    bs.append(amax); b+=1
B=len(bs)-1
counts=[amax+1 for amax in bs]; K=sum(counts)
print('E',E,'B',B,'points',K,'gen sec',round(time.time()-t0,2),flush=True)
a_arr=np.empty(K,dtype=np.int32); b_arr=np.empty(K,dtype=np.int32); pos=0
for bb,amax in enumerate(bs):
    a_arr[pos:pos+amax+1]=np.arange(amax+1,dtype=np.int32); b_arr[pos:pos+amax+1]=bb; pos+=amax+1
key=a_arr.astype(np.float64)+b_arr.astype(np.float64)*L
order=np.argsort(key,kind='stable')
key=key[order]; a_list=a_arr[order].tolist(); b_list=b_arr[order].tolist()
del a_arr,b_arr,order
gaps=np.diff(key); small=int((gaps<1e-9).sum()); mingap=float(gaps.min())
print('sorted sec',round(time.time()-t0,2),'mingap',mingap,'smallgaps<1e-9',small,flush=True)
# exact check adjacencies with gap<1e-7 (float key error <<1e-12)
idx=np.nonzero(gaps<1e-7)[0].tolist()
for i in idx:
    a1,b1,a2,b2=a_list[i],b_list[i],a_list[i+1],b_list[i+1]
    assert (1<<a1)*(3**b1)<(1<<a2)*(3**b2),(i,a1,b1,a2,b2)
print('exact small-gap adjacencies checked',len(idx),flush=True)
del key,gaps
# scan
N=[0,0,0]; rows=[0,0,0,0]; fprev=0; inc_by_row=[[] for _ in range(B+1)]
f_at={}; checkpoints={5000,5020,10000,50000,100000,K}
tau_at={}
for i,(a,bb) in enumerate(zip(a_list,b_list),1):
    N[(a+2*bb)%3]+=1
    if bb<4: rows[bb]+=1
    l0,l1,l2,l3=rows
    d0,d1,d2=l0-l1,l1-l2,l2-l3
    gamma=[0,0,0]
    if d0==2: gamma[(l0-1)%3]=1
    if d0==1 and d1==2 and d2==2: gamma[l0%3]=1
    tau=min(N[0]-gamma[0],N[1]-gamma[1],N[2]-gamma[2])
    fv=i-tau
    assert fv==fprev or fv==fprev+1,(i,fv,fprev)
    if fv>fprev: inc_by_row[bb].append(a)
    fprev=fv
    if i in checkpoints: f_at[i]=fv; tau_at[i]=tau
print('scan sec',round(time.time()-t0,2),'f(K)',fprev,'increments',sum(len(x) for x in inc_by_row),flush=True)
print('f_at',f_at,'tau_at',tau_at,flush=True)
# fixed point sum by rows: rho=(1/3)sum_b 3^-b * sum_{a in inc}2^-a
SCALE_EXP=DIGITS+150; SCALE=10**SCALE_EXP
total=0
for bb,alist in enumerate(inc_by_row):
    if not alist: continue
    amax=max(alist)
    S=sum(1<<(amax-a) for a in alist)
    total+= (SCALE*S)//(3**(bb+1)*(1<<amax))  # floor, error <1 unit/row
# tail bound: rho-partial <= (1/3)[(B+1)*2^(1-E) + 3*2^-E]  (see README derivation)
from fractions import Fraction
tail=Fraction(1,3)*((B+1)*Fraction(2,2**E)+Fraction(3,2**E))
lo=total  # floors only decrease
hi=total+(B+1)+int(tail*SCALE)+2
lo_d=lo//10**(SCALE_EXP-DIGITS); hi_d=hi//10**(SCALE_EXP-DIGITS)
print('interval width units at scale',hi-lo,'tail*scale',float(tail*SCALE),flush=True)
assert lo_d==hi_d, 'digits not determined'
digits=str(lo_d).rjust(DIGITS,'0')
assert len(digits)==DIGITS
res={'E':E,'B':B,'points':K,'fK':fprev,'f_at':f_at,'tau_at':tau_at,
     'digits':DIGITS,'rho_digits':digits,'mingap':mingap,'smallgaps':small,
     'exact_adj_checked':len(idx),'interval_width_scale_units':hi-lo,
     'scale_exp':SCALE_EXP,'sec':round(time.time()-t0,2)}
json.dump(res,open(OUT,'w'),indent=1)
print('rho=0.'+digits[:80]+'...')
print('WROTE',OUT,'sec',res['sec'])
