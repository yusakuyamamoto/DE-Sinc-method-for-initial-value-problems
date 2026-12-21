#!/usr/bin/env python3
"""Regression against original GS/Jacobi; Newton/Jacobian checks; all-case runs."""
import argparse,csv,json,os,re,shlex,subprocess,tempfile
from pathlib import Path
from run_experiments import namelist
ROOT=Path(__file__).resolve().parent
HARNESS=r'''
program regression
use de_sinc_module
implicit none
integer,parameter::n=8
integer::ip,m,s,it,i,j,k,l,d,info
real(dp),allocatable::x(:,:),old(:,:),xi(:),xe(:,:),f(:,:),w(:,:),phi(:),r(:,:)
real(dp),allocatable::jc(:,:),rr(:,:),df(:,:),direct(:,:)
integer,allocatable::piv(:)
real(dp)::ti,tf,cl,e,rn,eps,v(3),xx(3),fp(3),fm(3),der(3,3)
external dgesv
 do ip=0,3
   m=1
   if(ip==2)m=11
   if(ip==3)m=3
   allocate(x(m,-n:n),old(m,-n:n),xi(m),xe(m,-n:n),f(m,-n:n),w(-n:n,-n:n),phi(-n:n),r(m,-n:n))
   call set_icond(m,ip,ti,tf,xi,cl)
   call build_weights(n,ti,tf,phi,w)
   call comp_exact_solution(m,n,xe,phi,ip)
   do s=0,1
     call legacy_de_sinc_colloc(m,n,5,old,xi,xe,f,phi,w,ip,s)
     do i=-n,n
       x(:,i)=xi; call func(m,x(:,i),f(:,i),ip)
     enddo
     do it=1,5
       if(s==0)then
         do i=-n,n
           call func(m,x(:,i),f(:,i),ip)
         enddo
       endif
       call fp_sweep(m,n,ip,s,x,xi,w,f)
     enddo
     e=maxval(abs(x-old))
     write(*,*) 'REGRESSION ipat,solver,maxdiff:',ip,s,e
     if(e>2.0e-14_dp)error stop 'Original GS/Jacobi regression failed'
   enddo
   ! Compare each NEWTON step with an independently assembled dense Jacobian.
   do i=-n,n
     x(:,i)=xi+0.01_dp*sin(real(i,dp))
   enddo
   call residual(m,n,ip,x,xi,w,f,r,rn)
   d=m*(2*n+1);allocate(jc(d,d),rr(d,1),df(m,m),piv(d),direct(m,-n:n))
   jc=0
   do j=-n,n
     call func_jac(m,x(:,j),df,ip)
     do i=-n,n
       jc((i+n)*m+1:(i+n+1)*m,(j+n)*m+1:(j+n+1)*m)=-w(i,j)*df
     enddo
   enddo
   do k=1,d
     jc(k,k)=jc(k,k)+1
   enddo
   rr(:,1)=-reshape(r,[d])
   call dgesv(d,1,jc,d,piv,rr,d,info)
   if(info/=0)error stop 'Test dense solve failed'
   direct=x+reshape(rr(:,1),[m,2*n+1])
   call newton_step(m,n,ip,x,w,r,info)
   e=maxval(abs(x-direct))
   write(*,*) 'NEWTON direction ipat,maxdiff:',ip,e
   if(info/=0.or.e>2.0e-13_dp)error stop 'Newton direction regression failed'
   deallocate(x,old,xi,xe,f,w,phi,r,jc,rr,df,piv,direct)
 enddo
 xx=[2.01_dp,0.48_dp,1.49_dp];v=[0.2_dp,-0.5_dp,0.4_dp];eps=1.0e-5_dp
 call func_jac(3,xx,der,3)
 call func(3,xx+eps*v,fp,3);call func(3,xx-eps*v,fm,3)
 e=maxval(abs((fp-fm)/(2*eps)-matmul(der,v)))
 write(*,*) 'JACOBIAN directional check:',e
 if(e>1.0e-9_dp)error stop 'Jacobian finite-difference check failed'
 print *, 'ALL MODULE REGRESSIONS PASSED'
end program
'''

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--exe',default='./de_sinc');ap.add_argument('--fc',default=os.environ.get('FC','gfortran'));ap.add_argument('--libs',default=os.environ.get('LDLIBS','-llapack -lblas'));ap.add_argument('--out',type=Path,default=Path('test_results'))
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True);exe=str(Path(args.exe).resolve())
    src=(ROOT/'DE_Sinc_Jacobi.f').read_text().split('\nprogram main\n')[0]
    legacy=(ROOT/'original/DE_Sinc_Jacobi_original.f').read_text();legacy=legacy[legacy.lower().index('subroutine set_icond('):]
    for name in ['set_icond','func','comp_exact_solution','DE_Sinc_colloc','checkerr','comp_gsnorm','setsi']:
        legacy=re.sub(r'\b'+name+r'\b','legacy_'+name,legacy,flags=re.I)
    with tempfile.TemporaryDirectory() as temp:
        tmp=Path(temp);(tmp/'module.f90').write_text(src);(tmp/'legacy.f90').write_text(legacy);(tmp/'test.f90').write_text(HARNESS)
        cmd=shlex.split(args.fc)+['-O2','-g','-fcheck=all','-ffree-line-length-none','module.f90','legacy.f90','test.f90']+shlex.split(args.libs)+['-o','test']
        subprocess.run(cmd,cwd=tmp,check=True)
        result=subprocess.run([str(tmp/'test')],cwd=tmp,check=True,capture_output=True,text=True)
        (args.out/'module_regression.log').write_text(result.stdout+result.stderr)
        rows=[]
        for ipat,m in [(0,1),(1,1),(2,11),(2,101),(3,3)]:
            for n in [8,16,32,64,128]:
                prefix=tmp/f'p{ipat}_m{m}_n{n}';config=tmp/'run.nml'
                namelist(config,ipat=ipat,m=m,n=n,isolver=-1,mode='solve',prefix=str(prefix),scan_w=False,repeats=1,batch=1)
                result=subprocess.run([exe,str(config)],cwd=tmp,check=True,capture_output=True,text=True)
                with open(str(prefix)+'_summary.csv') as f:rr=list(csv.DictReader(f))
                assert all(r['success']=='T' and float(r['residual'])<=1e-12 for r in rr)
                if ipat in [0,1,2]:assert all(int(r['iterations'])==1 for r in rr if r['isolver']=='2')
                rows.extend(rr)
        with (args.out/'all_case_checks.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
        # Parameter rejection: do not silently truncate a Si table or accept even m.
        for changes in [dict(n=129),dict(ipat=2,m=10),dict(isolver=3)]:
            config=tmp/'bad.nml';namelist(config,prefix=str(tmp/'bad'),scan_w=False,**changes)
            result=subprocess.run([exe,str(config)],cwd=tmp,capture_output=True,text=True)
            assert result.returncode!=0,'Bad input was not rejected'
    report=dict(original_iterations='8 comparisons (4 ipats x 2 solvers), 5 sweeps each',Newton_directions=4,nonlinear_Jacobian_check=True,all_case_solvers=75,invalid_input_checks=3,status='PASS')
    (args.out/'test_summary.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':main()
