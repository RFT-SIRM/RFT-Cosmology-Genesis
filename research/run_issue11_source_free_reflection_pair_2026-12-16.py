"""Audit reflection symmetry on the monotone signed-Hubble coordinate h."""
from __future__ import annotations
import argparse, csv, importlib.util, math, sys
from pathlib import Path
from typing import Any
import numpy as np
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parents[1]
RUNNER=ROOT/"research/run_issue11_source_free_nonlinear_case_2026-12-16.py"
REFLECTION_TOLERANCE=2.0e-6
COMPARISON_POINTS=401
GROUP_COUNT=12
REFLECTION_RTOL=5.0e-11
DEFAULT_MAX_STEP_N=2.5e-3
DEFAULT_MAX_STEP_TAU=100.0
H_MATCH_TOLERANCE=2.0e-12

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

def h_from_efold(bundle,system,N):
    state=np.asarray(bundle["efold_result"].sol(float(N)),dtype=float)
    u,theta,q,p,_torque=map(float,state)
    x=math.exp(u)
    v=system.potential(x,theta)["V"]/(3.0*system.M4**2*float(bundle["H_ref"])**2)
    h2=q*q+p*p+v
    if h2<=0 or not math.isfinite(h2): raise ArithmeticError(f"Invalid expanding H^2 at N={N}.")
    return math.sqrt(h2)

def initial_h(bundle,system):
    ef=bundle["efold_result"]
    return h_from_efold(bundle,system,float(ef.t[0]))

def final_h(bundle,system):
    cr=bundle["cosmic_result"]
    if cr is not None: return float(cr.y[4,-1])
    ef=bundle["efold_result"]
    return h_from_efold(bundle,system,float(ef.t[-1]))

def state_at_h(bundle,system,target_h):
    """Return (u,theta,q,p,h,N,torque) and absolute dimensionless cosmic time."""
    ef=bundle["efold_result"]
    N0=float(ef.t[0]); N1=float(ef.t[-1])
    h0=h_from_efold(bundle,system,N0)
    hs=h_from_efold(bundle,system,N1)
    tol=H_MATCH_TOLERANCE*max(1.0,abs(target_h),abs(h0),abs(hs))
    if target_h>h0+tol:
        raise ArithmeticError(f"Target h={target_h} exceeds initial h={h0}.")
    if target_h>=hs-tol:
        if abs(target_h-h0)<=tol:
            N=N0
        elif abs(target_h-hs)<=tol:
            N=N1
        else:
            N=brentq(lambda n:h_from_efold(bundle,system,float(n))-target_h,N0,N1,xtol=5e-14)
        u,theta,q,p,torque=map(float,ef.sol(float(N)))
        h=h_from_efold(bundle,system,float(N))
        tau=float(bundle["time_quadrature"].sol(float(N))[0])
        return np.array([u,theta,q,p,h,N,torque],dtype=float),tau
    cr=bundle["cosmic_result"]
    if cr is None:
        raise ArithmeticError(f"Target h={target_h} lies beyond the e-fold stage but no cosmic chart exists.")
    t0=0.0; t1=float(cr.t[-1])
    hc0=float(cr.sol(t0)[4]); hc1=float(cr.sol(t1)[4])
    if not hc1-tol<=target_h<=hc0+tol:
        raise ArithmeticError(f"Target h={target_h} outside cosmic chart [{hc1},{hc0}].")
    if abs(target_h-hc0)<=tol: t=t0
    elif abs(target_h-hc1)<=tol: t=t1
    else: t=brentq(lambda t:float(cr.sol(float(t))[4])-target_h,t0,t1,xtol=5e-13)
    state=np.asarray(cr.sol(float(t)),dtype=float)
    return state,float(bundle["tau_switch"])+float(t)

def reflected_residuals(A,B,tau_a,tau_b):
    # Compare only physical state variables; torque_integral is auxiliary.
    residuals={
      "u":float(np.max(np.abs(A[0]-B[0]))),
      "theta_sum":float(np.max(np.abs(A[1]+B[1]-2.0*math.pi))),
      "q":float(np.max(np.abs(A[2]-B[2]))),
      "p_sum":float(np.max(np.abs(A[3]+B[3]))),
      "h":float(np.max(np.abs(A[4]-B[4]))),
      "N":float(np.max(np.abs(A[5]-B[5]))),
    }
    tau_a=np.asarray(tau_a,dtype=float); tau_b=np.asarray(tau_b,dtype=float)
    residuals["cosmic_time_relative"]=float(np.max(
      np.abs(tau_a-tau_b)/np.maximum(1.0,np.maximum(np.abs(tau_a),np.abs(tau_b)))
    ))
    return residuals

def h0_event(bundle):
    cr=bundle["cosmic_result"]
    if cr is None or len(cr.t_events[1])==0: return None
    return float(cr.t_events[1][0]),np.asarray(cr.y_events[1][0],dtype=float)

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
    h_start=min(initial_h(left,system),initial_h(right,system))
    h_end=max(final_h(left,system),final_h(right,system))
    if not h_start>h_end: raise ArithmeticError(f"No decreasing common h interval for {left_id}/{right_id}.")
    hs=np.linspace(h_start,h_end,COMPARISON_POINTS)
    A_list=[]; B_list=[]; tau_a=[]; tau_b=[]
    for h in hs:
        a,ta=state_at_h(left,system,float(h))
        b,tb=state_at_h(right,system,float(h))
        A_list.append(a); B_list.append(b); tau_a.append(ta); tau_b.append(tb)
    A=np.column_stack(A_list); B=np.column_stack(B_list)
    residuals=reflected_residuals(A,B,tau_a,tau_b)
    phase_delta=np.abs(A[1]+B[1]-2.0*math.pi)
    phase_i=int(np.argmax(phase_delta))

    h0_time_rel=float("nan"); hminus_time_rel=float("nan")
    if left_h0 is not None:
        h0_res=reflected_residuals(left_h0[1].reshape(7,1),right_h0[1].reshape(7,1),
          np.array([left_h0[0]]),np.array([right_h0[0]]))
        residuals.update({f"H0_{k}":v for k,v in h0_res.items()})
        h0_time_rel=h0_res["cosmic_time_relative"]
        lc,rc=left["cosmic_result"],right["cosmic_result"]
        le,re=len(lc.t_events[6])>0,len(rc.t_events[6])>0
        if le!=re: raise ArithmeticError(f"Reflection changed H=-0.1 event existence for {left_id}/{right_id}.")
        if le:
            ls=np.asarray(lc.y_events[6][0],dtype=float)
            rs=np.asarray(rc.y_events[6][0],dtype=float)
            hminus=reflected_residuals(ls.reshape(7,1),rs.reshape(7,1),
              np.array([float(lc.t_events[6][0])]),np.array([float(rc.t_events[6][0])]))
            residuals.update({f"Hminus01_{k}":v for k,v in hminus.items()})
            hminus_time_rel=hminus["cosmic_time_relative"]

    max_res=max(residuals.values()); worst=max(residuals,key=residuals.get)
    row={"pair_index":index,"case_id_left":left_id,"case_id_right":right_id,
      "g4_prime":g,"X_initial":x,"Z_initial_left":z,"phase_offset_initial_left":d,
      "h_start":h_start,"h_end":h_end,"comparison_points":COMPARISON_POINTS,
      "phase_max_residual":float(phase_delta[phase_i]),"phase_max_h":float(hs[phase_i]),
      "H0_time_relative_difference":h0_time_rel,"Hminus01_time_relative_difference":hminus_time_rel,
      **{f"reflection_{k}_residual":v for k,v in residuals.items()},
      "reflection_max_residual":max_res,"reflection_worst_component":worst,
      "reflection_tolerance":REFLECTION_TOLERANCE}
    save_row(outdir/f"reflection_pair_{index}.csv",row)
    print(f"reflection {index}: {left_id}/{right_id}; max={max_res:.3e} ({worst}); "
      f"phase_max={phase_delta[phase_i]:.3e}@h={hs[phase_i]:.6g}; "
      f"H0_dt={h0_time_rel:.3e}; Hminus_dt={hminus_time_rel:.3e}",flush=True)
    if not math.isfinite(max_res) or max_res>REFLECTION_TOLERANCE:
        raise ArithmeticError(f"Matched-h reflection failed {left_id}/{right_id}: "
          f"max={max_res:.3e}, component={worst}, phase={phase_delta[phase_i]:.3e}@h={hs[phase_i]:.9g}, "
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
