"""Check reflected trajectories using the ODE solver's dense output."""
from __future__ import annotations
import argparse, csv, importlib.util, math, sys
from pathlib import Path
from typing import Any
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
RUNNER=ROOT/"research/run_issue11_source_free_nonlinear_case_2026-12-16.py"
REFLECTION_TOLERANCE=2.0e-6
COMPARISON_POINTS=301
GROUP_COUNT=12

def load_runner():
    spec=importlib.util.spec_from_file_location("issue11_case_runner",RUNNER)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load case runner: {RUNNER}")
    module=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=module
    spec.loader.exec_module(module)
    return module

def partner_id(case_id:int)->int:
    gi,local=divmod(case_id-1,60)
    xi,local=divmod(local,15)
    zi,di=divmod(local,5)
    return ((gi*4+xi)*3+(2-zi))*5+(4-di)+1

def representatives():
    pairs=[(i,partner_id(i)) for i in range(1,181) if i<=partner_id(i)]
    if len(pairs)!=96:
        raise ArithmeticError(f"Expected 96 reflection orbits; got {len(pairs)}.")
    return pairs

def save_row(path:Path,row:dict[str,Any]):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(row),lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)

def audit_pair(index,pair,runner,solver,system,max_step_N,max_step_tau,outdir):
    left_id,right_id=pair
    g,x,z,d=runner.primary_parameters(solver,left_id)
    rg,rx,rz,rd=runner.primary_parameters(solver,right_id)
    if g!=rg or x!=rx or not math.isclose(z,-rz,rel_tol=0,abs_tol=1e-14) or not math.isclose(d,-rd,rel_tol=0,abs_tol=1e-14):
        raise ArithmeticError(f"Invalid reflection mapping {left_id}->{right_id}.")
    _,_,left=system.integrate(x,z,d,g,left_id,max_step=max_step_N,cosmic_max_step=max_step_tau)
    if left_id==right_id:
        right=left
    else:
        _,_,right=system.integrate(rx,rz,rd,rg,right_id,max_step=max_step_N,cosmic_max_step=max_step_tau)
    a,b=left["result"],right["result"]
    tau=min(float(a.t[-1]),float(b.t[-1]))
    if not math.isfinite(tau) or tau<=0:
        raise ArithmeticError(f"No common forward interval for {left_id}/{right_id}.")
    times=np.linspace(0.0,tau,COMPARISON_POINTS)
    A=np.asarray(a.sol(times),dtype=float)
    B=np.asarray(b.sol(times),dtype=float)
    if A.shape!=(7,COMPARISON_POINTS) or B.shape!=(7,COMPARISON_POINTS) or not np.isfinite(A).all() or not np.isfinite(B).all():
        raise ArithmeticError(f"Malformed dense output for {left_id}/{right_id}.")
    residuals={
      "u":float(np.max(np.abs(A[0]-B[0]))),
      "theta_sum":float(np.max(np.abs(A[1]+B[1]-2*math.pi))),
      "q":float(np.max(np.abs(A[2]-B[2]))),
      "p_sum":float(np.max(np.abs(A[3]+B[3]))),
      "h":float(np.max(np.abs(A[4]-B[4]))),
      "N":float(np.max(np.abs(A[5]-B[5]))),
    }
    maximum=max(residuals.values())
    row={"pair_index":index,"case_id_left":left_id,"case_id_right":right_id,
         "g4_prime":g,"X_initial":x,"Z_initial_left":z,
         "phase_offset_initial_left":d,"common_tau_end":tau,
         "comparison_points":COMPARISON_POINTS,
         **{f"reflection_{k}_residual":v for k,v in residuals.items()},
         "reflection_max_residual":maximum,"reflection_tolerance":REFLECTION_TOLERANCE}
    save_row(outdir/f"reflection_pair_{index}.csv",row)
    print(f"reflection {index}: {left_id}/{right_id}; max={maximum:.3e}",flush=True)
    if not math.isfinite(maximum) or maximum>REFLECTION_TOLERANCE:
        raise ArithmeticError(f"Dense reflection failed {left_id}/{right_id}: {residuals}; limit={REFLECTION_TOLERANCE:.3e}")
    return row

def run_group(group,max_step_N,max_step_tau,outdir):
    if not 0<=group<GROUP_COUNT: raise ValueError(f"group-index must be in [0,{GROUP_COUNT-1}].")
    for value,name in ((max_step_N,"max-step"),(max_step_tau,"cosmic-max-step")):
        if not math.isfinite(value) or value<=0: raise ValueError(f"{name} must be finite and positive.")
    runner=load_runner()
    solver=runner.load_solver()
    system,_,_=runner.load_system(solver)
    selected=[(i,p) for i,p in enumerate(representatives()) if (p[0]-1)//15==group]
    if len(selected)!=8: raise ArithmeticError(f"Group {group} has {len(selected)} orbits, expected 8.")
    rows=[audit_pair(i,p,runner,solver,system,max_step_N,max_step_tau,outdir) for i,p in selected]
    print(f"reflection group {group}: {len(rows)} orbits, max={max(r['reflection_max_residual'] for r in rows):.3e}",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--group-index",type=int,required=True)
    p.add_argument("--max-step",type=float,default=5e-3)
    p.add_argument("--cosmic-max-step",type=float,default=1e3)
    p.add_argument("--output-dir",type=Path,default=ROOT/"research/data")
    a=p.parse_args()
    run_group(a.group_index,a.max_step,a.cosmic_max_step,a.output_dir)

if __name__=="__main__": main()
