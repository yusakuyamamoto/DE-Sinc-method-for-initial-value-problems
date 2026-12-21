#!/usr/bin/env python3
"""Run the Fortran program, create an 80-digit reference, and compare all solvers."""
import argparse,csv,json,os,platform,subprocess,sys
from pathlib import Path
# Set single-thread mode BEFORE launching the Fortran executable.
for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[name]='1'
from reference80 import create,assess

def namelist(path,**kw):
    lines=['&config_de']
    for k,v in kw.items():
        if isinstance(v,bool):v='.true.' if v else '.false.'
        elif isinstance(v,str):v="'"+v.replace("'","''")+"'"
        lines.append(f' {k}={v},')
    path.write_text('\n'.join(lines+['/'])+'\n')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--exe',default='./de_sinc');ap.add_argument('--ns',type=int,nargs='+',default=[64]);ap.add_argument('--ipats',type=int,nargs='+',default=[0,1,2,3])
    ap.add_argument('--isolver',type=int,choices=[-1,0,1,2],default=-1);ap.add_argument('--heat-m',type=int,default=101);ap.add_argument('--out',type=Path,default=Path('results'))
    ap.add_argument('--no-reference',action='store_true');ap.add_argument('--no-verify',action='store_true');ap.add_argument('--repeats',type=int,default=7);ap.add_argument('--batch',type=int,default=5)
    args=ap.parse_args();exe=str(Path(args.exe).resolve());out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    config=out/'weights.nml';namelist(config,mode='weights',prefix=str(out/'all'),nscan_min=2,nscan_max=128,nscan_step=1)
    subprocess.run([exe,str(config)],check=True)
    allrows=[];errors=[]
    for ipat in args.ipats:
        if ipat not in range(4):ap.error('ipat must be 0..3')
        m={0:1,1:1,2:args.heat_m,3:3}[ipat]
        for n in args.ns:
            prefix=out/f'ipat{ipat}_m{m}_N{n}';config=prefix.with_suffix('.nml')
            base=dict(ipat=ipat,m=m,n=n,isolver=args.isolver,prefix=str(prefix),scan_w=False,repeats=args.repeats,batch=args.batch)
            namelist(config,**base,mode='export')
            subprocess.run([exe,str(config)],check=True)
            problem=Path(str(prefix)+'_problem.dat')
            if not args.no_reference:create(problem,not args.no_verify)
            namelist(config,**base,mode='solve',require_reference=not args.no_reference)
            subprocess.run([exe,str(config)],check=True)
            if not args.no_reference:errors.extend(assess(problem))
            with open(str(prefix)+'_summary.csv') as f:allrows.extend(csv.DictReader(f))
    with (out/'summary_all.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=allrows[0]);w.writeheader();w.writerows(allrows)
    if errors:
        with (out/'errors80_all.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=errors[0]);w.writeheader();w.writerows(errors)
    (out/'platform.json').write_text(json.dumps(dict(platform=platform.platform(),python=sys.version,thread_settings={k:os.environ[k] for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']}),indent=2))
if __name__=='__main__':main()
