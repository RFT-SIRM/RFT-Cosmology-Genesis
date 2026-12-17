"""Audit reflection symmetry at matched e-fold coordinates and invariant events."""
from __future__ import annotations
import argparse, csv, importlib.util, math, sys
from pathlib import Path
from typing import Any
import numpy as np
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parents[1]
RUNNER=ROOT/"research/run_issue11_source_free_nonlinear_case_2026-12-16.py"
REFLECTION_TOLERANCE=2.0e-6
COMPARISON_POINTS=301
GROUP_COUNT=12
REFLECTION_RTOL=5.0e-11
DEFAULT_MAX_STEP_N=2.5e-3
DEFAULT_MAX_STEP_TAU=100.0
N_MATCH_TOLERANCE=2.0e-12

def load_runner():
    spec=importlib.util.spec_from_file_location("issue11_case_runner",RUNNER)
    if spec is None or spec.loader is None: raise RuntimeError(f"Cannot load case runner: {RUNNER}")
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
    if len(pairs)!=96: raise ArithmeticError(f"Expected 96 reflection orbits; got {len(pairs)}.")
    return pairs

def save_row(path:Path,row:dict[str,Any]):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(row),lineterminator="\n")
        w.writeheader()
        w.writerow(row)

def reflected_residuals(A,B):
    # Match the physical state variables used by the original PR #23 audit.
    # The accumulated torque is an auxiliary integral and is not a state-space
    # reflection criterion; its absolute scale can be large without a physical
    # mismatch in (u, theta, q, p, h, N).
    return {
      "u":float(np.max(np.abs(A[0]-B[0]))),
      "theta_sum":float(np.max(np.abs(A[1]+B[1]-2.0*math.pi))),
      "q":float(np.max(np.abs(A[2]-B[2]))),
      "p_sum":float(np.max(np.abs(A[3]+B[3]))),
      "h":float(np.max(np.abs(A[4]-B[4]))),
      "N":float(np.max(np.abs(A[5]-B[5]))),
    }

def h0_event(bundle):
    cr=bundle["cosmic_result"]
    if cr is None or len(cr.t_events[1])==0: return None
    return float(cr.t_events[1][0]),np.asarray(cr.y_events[1][0],dtype=float)

def state_on_expanding_branch(bundle,system,N):
    ef=bundle["efold_result"]; cr=bundle["cosmic_result"]
    switch_N=float(ef.t[-1])
    if N<=switch_N+N_MATCH_TOLERANCE:
        u,theta,q,p,torque=map(float,ef.sol(min(N,switch_N)))
        x=math.exp(u)
        v=system.potential(x,theta)["V"]/(3.0*system.M4**2*float(bundle["H_ref"])**2)
        h2=q*q+p*p+v
        if h2<=0 or not math.isfinite(h2): raise ArithmeticError(f"Non-positive H^2 at N={N}.")
        return np.array([u,theta,q,p,math.sqrt(h2),N,torque],dtype=float)
    event=h0_event(bundle)
    if cr is None: raise ArithmeticError("Requested expanding N lies beyond an unavailable cosmic chart.")
    end_t=event[0] if event is not None else float(cr.t[-1])
    n_start=float(cr.sol(0.0)[5]); n_end=float(cr.sol(end_t)[5])
    if not n_start-N_MATCH_TOLERANCE<=N<=n_end+N_MATCH_TOLERANCE:
        raise ArithmeticError(f"Expanding N={N} is outside cosmic chart [{n_start},{n_end}].")
    if abs(N-n_start)<=N_MATCH_TOLERANCE: t=0.0
    elif abs(N-n_end)<=N_MATCH_TOLERANCE: t=end_t
    else: t=brentq(lambda t: float(cr.sol(float(t))[5])-N,0.0,end_t,xtol=1e-12)
    return np.asarray(cr.sol(t),dtype=float)

def state_on_contracting_branch(bundle,N):
    cr=bundle["cosmic_result"]; event=h0_event(bundle)
    if cr is None or event is None: raise ArithmeticError("Contracting branch is unavailable.")
    t0,n0=event[0],float(event[1][5])
    t1=float(cr.t[-1]); n1=float(cr.sol(t1)[5])
    if not n1-N_MATCH_TOLERANCE<=N<=n0+N_MATCH_TOLERANCE:
        raise ArithmeticError(f"Contracting N={N} is outside [{n1},{n0}].")
    if abs(N-n0)<=N_MATCH_TOLERANCE: t=t0
    elif abs(N-n1)<=N_MATCH_TOLERANCE: t=t1
    else: t=brentq(lambda t: float(cr.sol(float(t))[5])-N,t0,t1,xtol=1e-12)
    return np.asarray(cr.sol(t),dtype=float)

def audit_pair(index,pair,runner,solver,system,max_step_N,max_step_tau,outdir):
    left_id,right_id=pair
    g,x,z,d=runner.primary_parameters(solver,left_id)
    rg,rx,rz,rd=runner.primary_parameters(solver,right_id)
    if g!=rg or x!=rx or not math.isclose(z,-rz,rel_tol=0,abs_tol=1e-14) or not math.isclose(d,-rd,rel_tol=0,abs_tol=1e-14):
        raise ArithmeticError(f"Invalid reflection mapping {left_id}->{right_id}.")
    _,_,left=system.integrate(x,z,d,g,left_id,max_step=max_step_N,cosmic_max_step=max_step_tau)
    if left_id==right_id: right=left
    else: _,_,right=system.integrate(rx,rz,rd,rg,right_id,max_step=max_step_N,cosmic_max_step=max_step_tau)

    left_h0,right_h0=h0_event(left),h0_event(right)
    if (left_h0 is None)!=(right_h0 is None):
        raise ArithmeticError(f"Reflection changed H=0 event existence for {left_id}/{right_id}.")
    left_Nend=(left_h0[1][5] if left_h0 is not None else (
        left["cosmic_result"].y[5,-1] if left["cosmic_result"] is not None else left["efold_result"].t[-1]
    ))
    right_Nend=(right_h0[1][5] if right_h0 is not None else (
        right["cosmic_result"].y[5,-1] if right["cosmic_result"] is not None else right["efold_result"].t[-1]
    ))
    Nexp_end=min(float(left_Nend),float(right_Nend))
    Nexp=np.linspace(0.0,Nexp_end,COMPARISON_POINTS)
    A=np.column_stack([state_on_expanding_branch(left,system,float(n)) for n in Nexp])
    B=np.column_stack([state_on_expanding_branch(right,system,float(n)) for n in Nexp])
    residuals={f"expanding_{k}":v for k,v in reflected_residuals(A,B).items()}
    phase_delta=np.abs(A[1]+B[1]-2.0*math.pi)
    phase_i=int(np.argmax(phase_delta))

    h0_time_rel=float("nan"); hminus_time_rel=float("nan")
    if left_h0 is not None:
        h0_res=reflected_residuals(left_h0[1].reshape(7,1),right_h0[1].reshape(7,1))
        residuals.update({f"H0_{k}":v for k,v in h0_res.items()})
        h0_time_rel=abs(left_h0[0]-right_h0[0])/max(1.0,abs(left_h0[0]),abs(right_h0[0]))
        residuals["H0_time_relative"]=h0_time_rel

        left_end_N=float(left["cosmic_result"].y[5,-1])
        right_end_N=float(right["cosmic_result"].y[5,-1])
        Ncontract_end=max(left_end_N,right_end_N)
        Ncontract_start=min(float(left_h0[1][5]),float(right_h0[1][5]))
        if Ncontract_end<Ncontract_start:
            Nc=np.linspace(Ncontract_end,Ncontract_start,COMPARISON_POINTS)
            C=np.column_stack([state_on_contracting_branch(left,float(n)) for n in Nc])
            D=np.column_stack([state_on_contracting_branch(right,float(n)) for n in Nc])
            residuals.update({f"contracting_{k}":v for k,v in reflected_residuals(C,D).items()})
            phase_delta_c=np.abs(C[1]+D[1]-2.0*math.pi)
            phase_ci=int(np.argmax(phase_delta_c))
        else:
            phase_delta_c=np.array([0.0]); phase_ci=0; Nc=np.array([float("nan")])

        lc,rc=left["cosmic_result"],right["cosmic_result"]
        le,re=len(lc.t_events[6])>0,len(rc.t_events[6])>0
        if le!=re: raise ArithmeticError(f"Reflection changed H=-0.1 event existence for {left_id}/{right_id}.")
        if le:
            ls=np.asarray(lc.y_events[6][0],dtype=float)
            rs=np.asarray(rc.y_events[6][0],dtype=float)
            hminus=reflected_residuals(ls.reshape(7,1),rs.reshape(7,1))
            residuals.update({f"Hminus01_{k}":v for k,v in hminus.items()})
            hminus_time_rel=abs(float(lc.t_events[6][0])-float(rc.t_events[6][0]))/max(1.0,abs(float(lc.t_events[6][0])),abs(float(rc.t_events[6][0])))
            residuals["Hminus01_time_relative"]=hminus_time_rel
        else:
            phase_delta_c=np.array([0.0]); phase_ci=0; Nc=np.array([float("nan")])
    else:
        phase_delta_c=np.array([0.0]); phase_ci=0; Nc=np.array([float("nan")])

    max_res=max(residuals.values())
    worst=max(residuals,key=residuals.get)
    row={"pair_index":index,"case_id_left":left_id,"case_id_right":right_id,
         "g4_prime":g,"X_initial":x,"Z_initial_left":z,"phase_offset_initial_left":d,
         "expanding_N_end":Nexp_end,"comparison_points":COMPARISON_POINTS,
         "expanding_phase_max_residual":float(phase_delta[phase_i]),
         "expanding_phase_max_N":float(Nexp[phase_i]),
         "contracting_phase_max_residual":float(np.max(phase_delta_c)),
         "contracting_phase_max_N":float(Nc[phase_ci]),
         "H0_time_relative_difference":h0_time_rel,
         "Hminus01_time_relative_difference":hminus_time_rel,
         **{f"reflection_{k}_residual":v for k,v in residuals.items()},
         "reflection_max_residual":max_res,"reflection_worst_component":worst,
         "reflection_tolerance":REFLECTION_TOLERANCE}
    save_row(outdir/f"reflection_pair_{index}.csv",row)
    print(f"reflection {index}: {left_id}/{right_id}; max={max_res:.3e} ({worst}); "
          f"theta_Nmax={phase_delta[phase_i]:.3e}@N={Nexp[phase_i]:.6g}; "
          f"theta_contract_max={np.max(phase_delta_c):.3e}",flush=True)
    if not math.isfinite(max_res) or max_res>REFLECTION_TOLERANCE:
        raise ArithmeticError(f"Matched-N reflection failed {left_id}/{right_id}: "
          f"max={max_res:.3e}, component={worst}, "
          f"theta_Nmax={phase_delta[phase_i]:.3e}@N={Nexp[phase_i]:.9g}, "
          f"theta_contract_max={np.max(phase_delta_c):.3e}@N={Nc[phase_ci]:.9g}, "
          f"residuals={residuals}; limit={REFLECTION_TOLERANCE:.3e}")
    return row

def run_group(group,max_step_N,max_step_tau,outdir):
    if not 0<=group<GROUP_COUNT: raise ValueError(f"group-index must be in [0,{GROUP_COUNT-1}].")
    for value,name in ((max_step_N,"max-step"),(max_step_tau,"cosmic-max-step")):
        if not math.isfinite(value) or value<=0: raise ValueError(f"{name} must be finite and positive.")
    runner=load_runner()
    solver=runner.load_solver()
    solver.RTOL=REFLECTION_RTOL
    system,_,_=runner.load_system(solver)
    selected=[(i,p) for i,p in enumerate(representatives()) if (p[0]-1)//15==group]
    if len(selected)!=8: raise ArithmeticError(f"Group {group} has {len(selected)} orbits, expected 8.")
    rows=[audit_pair(i,p,runner,solver,system,max_step_N,max_step_tau,outdir) for i,p in selected]
    print(f"reflection group {group}: {len(rows)} orbits; max={max(r['reflection_max_residual'] for r in rows):.3e}",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--group-index",type=int,required=True)
    p.add_argument("--max-step",type=float,default=DEFAULT_MAX_STEP_N)
    p.add_argument("--cosmic-max-step",type=float,default=DEFAULT_MAX_STEP_TAU)
    p.add_argument("--output-dir",type=Path,default=ROOT/"research/data")
    a=p.parse_args()
    run_group(a.group_index,a.max_step,a.cosmic_max_step,a.output_dir)

if __name__=="__main__": main()
