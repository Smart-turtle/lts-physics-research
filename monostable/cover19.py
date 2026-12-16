"""Adaptive elimination of balanced pairs of arms."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cut19 import *
def whole(m,verbose=False):
    H=angular(P,8,True)
    if m==6:
        cutoff(H,6,75,1000,72,1000)
        cutoff(H,8,-205,1000,-208,1000)
        cutoff(H,5,224,1000,221,1000)
        cutoff(H,7,-65,1000,-68,1000)
        left,right,short,long=73,214,221,-68
        require(left*1000<=72*1024 and right*1000>=208*1024,'window 5+7')
    elif m==7:
        cutoff(H,7,-65,1000,-68,1000)
        cutoff(H,6,75,1000,72,1000)
        left,right,short,long=-70,70,72,72
        require(right*1000>=68*1024,'window 6+6')
    else:raise ValueError(m)
    require((right*512+1024)*1000<short*(1024*512-right),'short b')
    require((-left*512+1024)*1000<long*(1024*512+left),'long b')
    start_time=perf_counter()
    require(8*1024*P > 17*214*P+17*154*1024,'prefix domain')
    if m==6:
        extra=[(angular(P,6,True,2*P-154),H),(H,angular(P,8,True,2*P+154))]
    else:
        extra=[(angular(P,7,True,2*P),H)]
    raw=setup5(H,H,m)
    refined=[setup5(a,b,m) for a,b in extra]
    nums=[0,14,24,32,38,43,47,50,53,56,58,60,62,64,66,68,70]
    bands=[(L*i//1000,L*j//1000) for i,j in zip(nums,nums[1:])]
    bands.append((L*nums[-1]//1000,20*L))
    cells=[(i*E,min(4,right-i)*E,[(i,j,0 if m==7 else -1) for i,j in bands]) for i in range(left,right,4)]
    area=0;hist=Counter();tot=Counter();checks=Counter()
    while cells:
        g,t,parts=cells.pop()
        pairs={}
        pending=[];todo=list(parts)
        M=max(abs(g),abs(g+t))
        while todo:
            lo,hi,idx=todo.pop()
            a,d=(H,H) if idx<0 else extra[idx]
            upper=up(min(upper_H(a[m],B,g+t),upper_H(d[14-m],B,-g))*(B*B+M*M),B*B)
            require(upper<20*L,'initial bound')
            if lo>upper:
                ok=True
            else:
                if idx not in pairs:
                    pairs[idx]=(raw if idx<0 else refined[idx])(g,t)
                pair=pairs[idx]
                stop=max(E//2,3*t//4) if idx>=0 else max(E,3*t//4)
                checks[idx]+=1
                ok=both(pair,lo,min(hi,upper),stop,6)
            if ok:
                area+=t*(hi-lo)*(len(extra) if idx<0 else 1)
                hist[t]+=1
            elif t>2*E:
                pending.append((lo,hi,idx))
            elif idx<0 and (lo>=L//20 or t<=E):
                todo.extend((lo,hi,i) for i in range(len(extra)))
            elif hi-lo>15*L//10000:
                mid=(hi+lo)//2
                todo.extend(((lo,mid,idx),(mid,hi,idx)))
            elif t>E:
                pending.append((lo,hi,idx))
            elif t>E//2 and hi-lo<=7*L//10000:
                pending.append((lo,hi,idx))
            elif hi-lo>4*L//10000:
                mid=(hi+lo)//2
                todo.extend(((lo,mid,idx),(mid,hi,idx)))
            elif not both(pair,lo,min(hi,upper),E//8,10):
                if t>E//8:pending.append((lo,hi,idx))
                elif hi-lo>L//10000:
                    mid=(hi+lo)//2
                    todo.extend(((lo,mid,idx),(mid,hi,idx)))
                else:raise ArithmeticError(('open',m,g,t,lo,hi,idx))
            else:
                area+=t*(hi-lo)*(len(extra) if idx<0 else 1)
                hist[t]+=1
        if pending:
            require(t%2==0,'cot step')
            cells.extend(((g,t//2,pending),(g+t//2,t//2,pending)))
        for pair in pairs.values():
            for a in pair:tot.update(a.cnt)
        if verbose:print('cell',g,t,len(parts),len(pending),tot['opp'],tot['same'],checks,round(perf_counter()-start_time,2),flush=True)
    require(area==(right-left)*E*sum(j-i for i,j in bands)*len(extra),'domain')
    print('%d+%d complete'%(m-1,13-m),'histogram',sorted(hist.items()),'tests',tot,'seconds',round(perf_counter()-start_time,2),flush=True)
    return hist

if __name__=='__main__':
    whole(6)
    whole(7)
