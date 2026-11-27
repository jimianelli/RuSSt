//! Conditional catchability estimation with fixed selected abundance.
use std::slice;
use crate::observation_term;
/// # Safety
/// Inputs/outputs have n rows, parameters/gradient have k entries. R validates
/// lengths and group IDs; no panic unwinds across the C boundary.
#[no_mangle]
pub unsafe extern "C" fn russt_index_scale(n:*const i32,k:*const i32,q:*const f64,group:*const i32,
    base:*const f64,obs:*const f64,sd:*const f64,weight:*const f64,mode:*const i32,
    pred:*mut f64,terms:*mut f64,gradient:*mut f64,status:*mut i32) {
    *status=1;
    if *n<1 || *k<1 || ![0,2].contains(&*mode) {return;}
    let result=std::panic::catch_unwind(|| {
        let q=slice::from_raw_parts(q,*k as usize);
        if q.iter().any(|x|!x.is_finite()) {return Err("invalid log q");}
        let mut g=vec![0.0;q.len()];let mut total=0.0;
        for row in 0..*n as usize {
            let id=*group.add(row);
            if id<0 || id as usize>=q.len() {return Err("invalid group");}
            let id=id as usize; let b=*base.add(row); let w=*weight.add(row);let s=*sd.add(row);let o=*obs.add(row);
            if !b.is_finite() || b<=0.0 || !w.is_finite() || w<0.0 {return Err("invalid index inputs");}
            let p=b*q[id].exp();
            let value=observation_term(o,p,s,*mode)?*w;total+=value;
            if !total.is_finite() {return Err("objective overflow");}
            *pred.add(row)=p;*terms.add(row)=value;
            g[id]+=-w*(o.ln()-p.ln())/(s*s);
        }
        if g.iter().any(|v|!v.is_finite()) {return Err("gradient overflow");}
        slice::from_raw_parts_mut(gradient,g.len()).copy_from_slice(&g);
        Ok::<(), &str>(())
    });
    *status=match result {Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
