# Crack 128: primorial-gcd strip, Fermat/MR cheap stages, batch TD, p-1, CRT-packed Pollard-Brent.
import sys,math,time
T0=time.perf_counter()
gcd=math.gcd;isqrt=math.isqrt
P1000=19590340644999083431262508198206381046123972390589368223882605328968666316379870661851951648789482321596229559115436019149189529725215266728292282990852649023362731392404017939142010958261393634959471483757196721672243410067118516227661133135192488848989914892157188308679896875137439519338903968094905549750386407106033836586660683539201011635917900039904495065203299749542985993134669814805318474080581207891125910
SP=(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
E120=955888052326228459513511038256280353796626534577600
E600=852552424081557565184577626247749556234652180881929865734862126426950996537753180299139890983570718805268762995059679239749771514958136771134640143433321971049624604156595412965777756496065314723993568324597196421471768128860877478739231381860690643218752000
BASES=(325,9375,28178,450775,9780504,1795265022)
def is_prime(n):
    d=n-1;s=(d&-d).bit_length()-1;d>>=s
    for a in (2,)+BASES:
        a%=n
        if a<2: continue
        x=pow(a,d,n)
        if x==1 or x==n-1: continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def fermat(n,steps):
    a=isqrt(n)
    if a*a==n: return a
    a+=1;b2=a*a-n
    for _ in range(steps):
        b=isqrt(b2)
        if b*b==b2 and a>b: return a-b
        b2+=2*a+1;a+=1
    return 0
def batch_td(ns):
    s=bytearray(b"\1")*50001;s[0:2]=b"\0\0"
    for i in range(2,224):
        if s[i]: s[i*i::i]=b"\0"*len(s[i*i::i])
    vals=[i for i in range(2,50001) if s[i]]
    while len(vals)>1:
        vals=[vals[i]*vals[i+1] if i+1<len(vals) else vals[i] for i in range(0,len(vals),2)]
    P100K=vals[0]
    levels=[ns]
    while len(levels[-1])>1:
        cur=levels[-1]
        levels.append([cur[i]*cur[i+1] if i+1<len(cur) else cur[i] for i in range(0,len(cur),2)])
    rems=[P100K%levels[-1][0]]
    for lvl in range(len(levels)-1,0,-1):
        cur=levels[lvl-1];nxt=[];ap=nxt.append
        for i,node in enumerate(cur): ap(rems[i>>1]%node)
        rems=nxt
    return [gcd(n,r) for n,r in zip(ns,rems)]
def crt_pair(x1,n1,x2,n2):
    # x = x1 (mod n1), x = x2 (mod n2), n1,n2 coprime-ish; if not coprime, fall back to x1
    try:
        inv=pow(n1,-1,n2)
    except ValueError:
        return x1,n1*n2
    return x1+n1*(((x2-x1)*inv)%n2),n1*n2
def rho(comp,state,r_start,r_max,c):
    # comp: list of (idx,n); state: dict id(n-item index in comp?) use dict idx->x but idx may repeat for two cofactors of same original.
    # Use list state parallel to comp: x values or None.
    items=[[idx,n,state[i] if state and state[i] is not None else 2] for i,(idx,n) in enumerate(comp)]
    splits=[]  # (idx,n,d)
    r=r_start
    while r<=r_max and items:
        if time.perf_counter()-T0>0.62: break
        # group items
        groups=[items[i:i+4] for i in range(0,len(items),4)]
        remaining=[]
        for grp in groups:
            # CRT combine x
            X=grp[0][2]%grp[0][1];M=grp[0][1]
            for idx,n,x in grp[1:]:
                X,M=crt_pair(X,M,x%n,n)
            Y=X
            alive=list(grp)
            k=0
            while k<r and alive:
                ys=X;q=1;step=128 if r-k>128 else r-k
                for _ in range(step):
                    X=(X*X+c)%M;q=q*(Y-X)%M
                k+=step
                g=gcd(q,M)
                if g>1:
                    found=[]
                    need_back=False
                    for it in alive:
                        d=gcd(g,it[1])
                        if 1<d<it[1]: found.append((it,d))
                        elif d==it[1]: need_back=True
                    if need_back:
                        # redo this batch step by step
                        Xb=ys;found_map={}
                        for _ in range(step):
                            Xb=(Xb*Xb+c)%M;gg=gcd(Y-Xb,M)
                            if gg>1:
                                for it in alive:
                                    if it not in found_map:
                                        d=gcd(gg,it[1])
                                        if 1<d<it[1]: found_map[it]=d
                        found=[(it,d) for it,d in found_map.items()]
                    if found:
                        fset=set(id(it) for it,_ in found)
                        for it,d in found: splits.append((it[0],it[1],d))
                        alive=[it for it in alive if id(it) not in fset]
                        if alive:
                            M=1
                            for it in alive: M*=it[1]
                            X%=M;Y%=M
            for it in alive:
                it[2]=X%it[1]
                remaining.append(it)
        items=remaining
        r<<=1
    unres=[(it[0],it[1]) for it in items]
    ustate=[it[2] for it in items]
    return splits,unres,ustate,r
def main():
    data=sys.stdin.buffer.read()
    if not data:
        try:
            import os
            for nm in sorted(os.listdir("/input")):
                if nm.endswith(".in"):
                    with open("/input/"+nm,"rb") as f: data=f.read()
                    break
        except Exception: pass
    nums=list(map(int,data.split()))
    if not nums: return
    n_in=nums[0];xs=nums[1:1+n_in]
    if len(xs)<n_in: xs=nums[1:]
    res=[[] for _ in xs]
    new=[]
    for idx,x in enumerate(xs):
        n=x
        if n<2: continue
        g=gcd(n,P1000)
        if g>1:
            gg=g
            for p in SP:
                if gg==1: break
                if gg%p==0:
                    gg//=p
                    while n%p==0:
                        res[idx].append(p);n//=p
                if n==1: break
        if n>1: new.append((idx,n))
    comp=[];comp_state=[]
    def classify(items):
        # returns list of composite (idx,n) added; primes/splits handled, splits reclassified
        queue=list(items);out=[]
        while queue:
            idx,n=queue.pop()
            if n==1: continue
            a=isqrt(n)
            if a*a==n:
                queue.append((idx,a));queue.append((idx,a));continue
            r=int(round(n**(1/3)));done=False
            for rr in (r-1,r,r+1):
                if rr>1 and rr*rr*rr==n:
                    queue.extend([(idx,rr)]*3);done=True;break
            if done: continue
            d=fermat(n,6)
            if d and 1<d<n:
                queue.append((idx,d));queue.append((idx,n//d));continue
            if is_prime(n): res[idx].append(n)
            else: out.append((idx,n))
        return out
    comp=classify(new);comp_state=[None]*len(comp)
    def add_splits(splits):
        # splits: list of (idx,n,d)
        items=[]
        for idx,n,d in splits:
            items.append((idx,d));items.append((idx,n//d))
        return classify(items)
    # Stage 1: deeper Fermat
    if comp:
        splits=[];rem=[];rem_state=[]
        for (idx,n),st in zip(comp,comp_state):
            d=fermat(n,64)
            if d and 1<d<n: splits.append((idx,n,d))
            else: rem.append((idx,n));rem_state.append(st)
        comp=rem+add_splits(splits);comp_state=rem_state+[None]*(len(comp)-len(rem))
    # Stage 2: batch trial division to 100k
    if len(comp)>=4:
        gs=batch_td([n for _,n in comp])
        splits=[];rem=[];rem_state=[]
        for (idx,n),g,st in zip(comp,gs,comp_state):
            if 1<g<n: splits.append((idx,n,g))
            elif g==n:
                m=n
                s=bytearray(b"\1")*50001;s[0:2]=b"\0\0"
                for i in range(2,224):
                    if s[i]: s[i*i::i]=b"\0"*len(s[i*i::i])
                for p in range(2,50001):
                    if s[p]:
                        while m%p==0:
                            res[idx].append(p);m//=p
                        if m==1: break
                if m>1: rem.append((idx,m));rem_state.append(None)
            else: rem.append((idx,n));rem_state.append(st)
        comp=rem+add_splits(splits);comp_state=rem_state+[None]*(len(comp)-len(rem))
    # Stage 3: Pollard p-1, B=120
    if comp:
        splits=[];rem=[];rem_state=[]
        for (idx,n),st in zip(comp,comp_state):
            g=gcd(pow(2,E120,n)-1,n)
            if 1<g<n: splits.append((idx,n,g))
            else: rem.append((idx,n));rem_state.append(st)
        comp=rem+add_splits(splits);comp_state=rem_state+[None]*(len(comp)-len(rem))
    # Stage 4: packed rho to r=2048; if rho is resolving most, keep going,
    # otherwise try p-1 / deep Fermat before more rho.
    r_next=1;rho_working=False
    if comp:
        before=len(comp)
        splits,comp,comp_state,r_next=rho(comp,comp_state,1,2048,1)
        rho_working=len(splits)*2>=before
        extra=add_splits(splits);comp=comp+extra;comp_state=comp_state+[None]*len(extra)
    # Stage 5: p-1 B=600
    if comp and not rho_working and time.perf_counter()-T0<0.45:
        splits=[];rem=[];rem_state=[]
        for (idx,n),st in zip(comp,comp_state):
            g=gcd(pow(2,E600,n)-1,n)
            if 1<g<n: splits.append((idx,n,g))
            else: rem.append((idx,n));rem_state.append(st)
        comp=rem+add_splits(splits);comp_state=rem_state+[None]*(len(comp)-len(rem))
    # Stage 6: Fermat deep
    if comp and not rho_working and time.perf_counter()-T0<0.45:
        splits=[];rem=[];rem_state=[]
        for (idx,n),st in zip(comp,comp_state):
            d=fermat(n,1024)
            if d and 1<d<n: splits.append((idx,n,d))
            else: rem.append((idx,n));rem_state.append(st)
        comp=rem+add_splits(splits);comp_state=rem_state+[None]*(len(comp)-len(rem))
    # Stage 7: rho continue, new polynomial if r exhausted large
    while comp and time.perf_counter()-T0<0.62:
        splits,comp,comp_state,r_next=rho(comp,comp_state,r_next,1<<20,3)
        extra=add_splits(splits);comp=comp+extra;comp_state=comp_state+[None]*len(extra)
        if not splits: break
    for idx,n in comp: res[idx].append(n)
    out="\n".join(" ".join(map(str,sorted(r))) for r in res)
    sys.stdout.write(out+"\n" if out else "")
if __name__=="__main__":
    main()
