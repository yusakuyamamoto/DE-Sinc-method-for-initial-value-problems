#!/usr/bin/env python3
"""80-decimal-digit references for the ACTUAL exported Fortran system.
Also regenerate the mathematical DE-Sinc weights in high precision.
No NumPy/SciPy dependency. Optional gmpy2 accelerates mpmath.
"""
from __future__ import annotations
import argparse,csv,hashlib,json,math,sys,time
from pathlib import Path
import mpmath as mp

TIMES={0:'1',1:'0.5',2:'0.125',3:'0.2'}

def fmt(x,d=80): return mp.nstr(x,d,strip_zeros=False)
def norm(x): return max((abs(z) for z in x),default=mp.mpf(0))
def exact_double(s):
    x=float(s)
    if not math.isfinite(x): raise ValueError('Nonfinite binary64 input')
    return mp.mpf(x)  # Exact conversion of the BINARY64 value at >=80 digits.

def load_problem(path):
    tokens=Path(path).read_text().split()
    if tokens.pop(0)!='DE_SINC_PROBLEM_V1':raise ValueError('Invalid problem magic')
    p,m,n=map(int,tokens[:3]);tokens=tokens[3:];q=2*n+1
    if p not in TIMES or not 2<=n<=128 or (p in [0,1] and m!=1) or (p==3 and m!=3) or (p==2 and (m<3 or m%2==0)):
        raise ValueError('Invalid case/dimensions')
    if len(tokens)!=2+m+q+q*q:raise ValueError('Truncated or extra problem data')
    # All coefficients are reconstructed exactly from their round-trip text.
    vals=[exact_double(s) for s in tokens]
    ti,tf=vals[:2]
    if float(ti)!=0.0 or float(tf)!=float(TIMES[p]):raise ValueError('Unexpected integration interval')
    xi=mp.matrix(vals[2:2+m]);t=vals[2+m:2+m+q]
    v=vals[2+m+q:];W=mp.matrix([[v[j*q+i] for j in range(q)] for i in range(q)])
    return p,m,n,xi,t,W

def ideal_grid(n,T):
    h=mp.log(n)/n;pi=mp.pi;q=2*n+1
    s=[j*h for j in range(-n,n+1)]
    t=[T/2*(1+mp.tanh(pi/2*mp.sinh(x))) for x in s]
    d=[T*pi/4*mp.cosh(x)/mp.cosh(pi/2*mp.sinh(x))**2 for x in s]
    # Direct high-precision Si; never upcast the original decimal table.
    S={k:mp.mpf(1)/2+mp.si(pi*k)/pi for k in range(-2*n,2*n+1)}
    W=mp.matrix([[h*S[i-j]*d[j] for j in range(q)] for i in range(q)])
    return t,W

def rhs(X,p):
    q,m=X.rows,X.cols
    if p==0:return mp.ones(q,1)
    if p==1:return X.copy()
    if p==3:
        return mp.matrix([[X[i,0]*X[i,1],X[i,1]*(X[i,2]-X[i,0]),-X[i,2]*X[i,1]] for i in range(q)])
    F=mp.matrix(q,m)
    for i in range(q):
        for k in range(m): F[i,k]=-2*X[i,k]+(X[i,k-1] if k else 0)+(X[i,k+1] if k+1<m else 0)
    return F

def discrete_reference(W,xi,p,tol=None):
    """Independent reference: rank-one Neumann series (linear) / Picard (LV)."""
    if tol is None:tol=mp.mpf('1e-70')
    q,m=W.rows,xi.rows;B=mp.matrix([[xi[k] for k in range(m)] for _ in range(q)])
    if p==0:
        X=B+W*mp.ones(q,1);rr=norm(X-B-W*rhs(X,p));return X,0,rr,'direct constant RHS'
    if p in [1,2]:
        # Kronecker structure: X=sum_k (W^k 1) (A^k xi)^T.
        # Avoid q^2*m high-precision products on every iteration.
        X=B.copy();u=mp.ones(q,1);v=xi.copy()
        for it in range(1,1001):
            u=W*u
            if p==2:
                v=mp.matrix([-2*v[k]+(v[k-1] if k else 0)+(v[k+1] if k+1<m else 0) for k in range(m)])
            for i in range(q):
                for k in range(m):X[i,k]+=u[i]*v[k]
            if norm(u)*norm(v)<tol/100:break
        else:raise ArithmeticError('Reference Neumann series failed')
        method='rank-one Neumann series, full residual check'
    else:
        X=B.copy()
        for it in range(1001):
            R=X-B-W*rhs(X,p)
            if norm(R)<=tol:break
            X-=R
        else:raise ArithmeticError('Reference Picard iteration failed')
        method='Picard iteration, full residual check'
    res=norm(X-B-W*rhs(X,p))
    if res>tol:raise ArithmeticError(f'Reference residual {res} exceeds {tol}; increase dps')
    return X,it,res,method

def write_reference(path,p,m,n,xi,W,X,res,dps):
    # Store the frozen coefficient data for exact consistency checks in Fortran.
    with Path(path).open('w') as f:
        f.write(f'DE_SINC_REFERENCE_V1\n{p} {m} {n}\n{dps} {fmt(res)}\n')
        for k in range(m):f.write(fmt(xi[k])+'\n')
        for j in range(W.cols):
            for i in range(W.rows):f.write(fmt(W[i,j])+'\n')
        for i in range(X.rows):
            for k in range(m):f.write(fmt(X[i,k])+'\n')

def write_solution(path,t,X):
    n=(X.rows-1)//2
    with Path(path).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['i','k','t_80','x_80'])
        for i in range(X.rows):
            for k in range(X.cols):w.writerow([i-n,k+1,fmt(t[i]),fmt(X[i,k])])

def create(problem,verify=True):
    problem=Path(problem)
    if not problem.name.endswith('_problem.dat'):raise ValueError('Problem name must end in _problem.dat')
    prefix=str(problem)[:-len('_problem.dat')]
    mp.mp.dps=80
    start=time.perf_counter();p,m,n,xi,t,W=load_problem(problem)
    print(f'80-digit frozen-coefficient reference: ipat={p}, m={m}, N={n}',flush=True)
    X,it,res,method=discrete_reference(W,xi,p)
    write_reference(prefix+'_reference80.dat',p,m,n,xi,W,X,res,80)
    write_solution(prefix+'_reference80_frozen.csv',t,X)
    ti,Wi=ideal_grid(n,mp.mpf(TIMES[p]))
    Xi,iti,resi,methodi=discrete_reference(Wi,xi,p)
    write_solution(prefix+'_reference80_ideal.csv',ti,Xi)
    w64= max(mp.fsum(abs(W[i,j]) for j in range(W.cols)) for i in range(W.rows))
    w80= max(mp.fsum(abs(Wi[i,j]) for j in range(Wi.cols)) for i in range(Wi.rows))
    result=dict(ipat=p,m=m,N=n,working_decimal_digits=80,reference_residual_target='1e-70',
                problem_sha256=hashlib.sha256(problem.read_bytes()).hexdigest(),method=method,
                iterations=it,residual_frozen=fmt(res),iterations_ideal=iti,residual_ideal=fmt(resi),
                ideal_vs_frozen_solution_maxdiff=fmt(norm(X-Xi)),weight_ideal_vs_frozen_maxdiff=fmt(norm(W-Wi)),
                w_frozen_exact_sum=fmt(w64),w_ideal=fmt(w80),w_ideal_over_T_minus_one=fmt(w80/mp.mpf(TIMES[p])-1))
    if verify:
        # A separate higher-precision calculation of the SAME coefficients.
        with mp.workdps(100):
            p1,m1,n1,xi1,t1,W1=load_problem(problem)
            X100,_,r100,_=discrete_reference(W1,xi1,p1,mp.mpf('1e-90'))
            diff=norm(X100-X)
            if diff>mp.mpf('1e-65'):raise ArithmeticError('80/100 digit reference mismatch')
            result.update(verification_digits=100,verification_residual=fmt(r100,95),
                          difference_80_vs_100=fmt(diff,95))
    result['elapsed_reference_seconds']=time.perf_counter()-start
    result['note']='80-digit working arithmetic is not a claim of 80 certified correct digits. Not interval arithmetic.'
    Path(prefix+'_reference80.json').write_text(json.dumps(result,indent=2))
    print(f"  residual={mp.nstr(res,6)}, ideal/frozen difference={mp.nstr(norm(X-Xi),6)}",flush=True)
    return result

def assess(problem):
    """Compute error in 80-digit arithmetic against stored 80-digit reference.
    This avoids the rounding floor in the Fortran error_to_rounded_reference column.
    """
    mp.mp.dps=80;problem=Path(problem);prefix=str(problem)[:-len('_problem.dat')]
    p,m,n,xi,t,W=load_problem(problem)
    audit=json.loads(Path(prefix+'_reference80.json').read_text())
    if audit['problem_sha256']!=hashlib.sha256(problem.read_bytes()).hexdigest():raise ValueError('Stale reference/problem mismatch')
    refs={}
    for name in ['frozen','ideal']:
        with open(prefix+f'_reference80_{name}.csv') as f:refs[name]={(int(r['i']),int(r['k'])):mp.mpf(r['x_80']) for r in csv.DictReader(f)}
    out=[]
    for s in [0,1,2]:
        path=Path(prefix+f'_s{s}_solution.csv')
        if not path.exists():continue
        with path.open() as f:values={(int(r['i']),int(r['k'])):exact_double(r['x']) for r in csv.DictReader(f)}
        if values.keys()!=refs['frozen'].keys():raise ValueError('Solution size mismatch')
        errors={name:max(abs(v-refs[name][key]) for key,v in values.items()) for name in refs}
        out.append(dict(ipat=p,m=m,N=n,isolver=s,error_to_frozen_80=fmt(errors['frozen']),error_to_ideal_80=fmt(errors['ideal'])))
    if not out:raise FileNotFoundError('Run Fortran solve mode before assess')
    with open(prefix+'_errors80.csv','w',newline='') as f:w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
    return out

def weights(ns,out):
    mp.mp.dps=80;rows=[]
    # Scaling W by T is exact mathematically; use a unit-interval grid once per N.
    for n in ns:
        _,W=ideal_grid(n,mp.mpf(1))
        sums=[mp.fsum(abs(W[i,j]) for j in range(W.cols)) for i in range(W.rows)]
        k=max(range(len(sums)),key=sums.__getitem__);w=sums[k]
        for p,T in TIMES.items():rows.append(dict(ipat=p,N=n,T=T,w_inf_80=fmt(w*mp.mpf(T)),max_row_index=k-n,w_over_T_minus_one=fmt(w-1)))
    out=Path(out)
    with out.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    maxima=[]
    for p in TIMES:
        r=max((r for r in rows if r['ipat']==p),key=lambda r:mp.mpf(r['w_inf_80']))
        maxima.append(dict(ipat=p,N_at_max=r['N'],max_w_inf_80=r['w_inf_80'],tested_N=' '.join(map(str,ns))))
    with out.with_name(out.stem+'_max.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=maxima[0]);w.writeheader();w.writerows(maxima)
    return maxima

def main():
    ap=argparse.ArgumentParser(description=__doc__);sub=ap.add_subparsers(dest='cmd',required=True)
    p=sub.add_parser('create');p.add_argument('problem',type=Path);p.add_argument('--no-verify',action='store_true')
    p=sub.add_parser('assess');p.add_argument('problem',type=Path)
    p=sub.add_parser('weights');p.add_argument('--ns',nargs='+',type=int,default=[8,16,32,64,128]);p.add_argument('--all-n',action='store_true');p.add_argument('--out',type=Path,default=Path('weights80.csv'))
    args=ap.parse_args()
    if args.cmd=='create':create(args.problem,not args.no_verify)
    elif args.cmd=='assess':print(json.dumps(assess(args.problem),indent=2))
    else:
        ns=list(range(2,129)) if args.all_n else args.ns
        if any(n<2 or n>128 for n in ns):ap.error('N must be in 2..128')
        print(json.dumps(weights(ns,args.out),indent=2))
if __name__=='__main__':main()
