//! Explicit annual state transition; R column-major group x age x fleet arrays.
use std::slice;
pub struct Step {
    pub z: Vec<f64>, pub survivors: Vec<f64>, pub next: Vec<f64>, pub catch: Vec<f64>,
}
pub fn fleet_step(groups: usize, ages: usize, fleets: usize, n: &[f64], m: &[f64], rates: &[f64], recruits: &[f64], pope: bool) -> Result<Step, &'static str> {
    let cells=groups.checked_mul(ages).ok_or("dimensions")?;
    let count=cells.checked_mul(fleets).ok_or("dimensions")?;
    if groups==0 || ages<2 || fleets==0 || n.len()!=cells || m.len()!=cells || rates.len()!=count || recruits.len()!=groups
        || n.iter().chain(m).chain(rates).chain(recruits).any(|x| !x.is_finite() || *x<0.0) {return Err("invalid fleet step inputs");}
    let mut out=Step {z:vec![0.0;cells],survivors:vec![0.0;cells],next:vec![0.0;cells],catch:vec![0.0;count]};
    out.next[..groups].copy_from_slice(recruits);
    for age in 0..ages {
        for group in 0..groups {
            let k=group+groups*age;
            let total=(0..fleets).map(|f|rates[k+cells*f]).sum::<f64>();
            if !total.is_finite() || (pope && total>=1.0) {return Err("invalid total fishing rate");}
            let z=if pope {m[k]-(-total).ln_1p()} else {m[k]+total};
            out.z[k]=z;
            out.survivors[k]=if pope {n[k]*(-m[k]).exp()*(1.0-total)}else{n[k]*(-z).exp()};
            for fleet in 0..fleets {
                let j=k+cells*fleet;
                out.catch[j]=if pope {n[k]*(-0.5*m[k]).exp()*rates[j]}
                    else if z==0.0 {0.0}else{n[k]*rates[j]/z*-(-z).exp_m1()};
            }
            out.next[group+groups*(age+1).min(ages-1)]+=out.survivors[k];
        }
    }
    if out.z.iter().chain(&out.survivors).chain(&out.next).chain(&out.catch).any(|x|!x.is_finite()) {return Err("fleet step overflow");}
    Ok(out)
}
/// # Safety
/// R validates all lengths. Output arrays match input state/rate dimensions.
#[no_mangle]
pub unsafe extern "C" fn russt_fleet_step(groups:*const i32,ages:*const i32,fleets:*const i32,mode:*const i32,
    n:*const f64,m:*const f64,rates:*const f64,recruits:*const f64,z:*mut f64,survivors:*mut f64,next:*mut f64,catch:*mut f64,status:*mut i32) {
    *status=1;
    if *groups<1 || *ages<2 || *fleets<1 || ![0,1].contains(&*mode) {return;}
    let (g,a,f)=(*groups as usize,*ages as usize,*fleets as usize);
    let result=std::panic::catch_unwind(|| {
        let cells=g.checked_mul(a).ok_or("dimensions")?;let count=cells.checked_mul(f).ok_or("dimensions")?;
        let o=fleet_step(g,a,f,slice::from_raw_parts(n,cells),slice::from_raw_parts(m,cells),slice::from_raw_parts(rates,count),slice::from_raw_parts(recruits,g),*mode==1)?;
        slice::from_raw_parts_mut(z,cells).copy_from_slice(&o.z);
        slice::from_raw_parts_mut(survivors,cells).copy_from_slice(&o.survivors);
        slice::from_raw_parts_mut(next,cells).copy_from_slice(&o.next);
        slice::from_raw_parts_mut(catch,count).copy_from_slice(&o.catch);
        Ok::<(), &str>(())
    });
    *status=match result {Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pope_and_plus_group() {
        let o=fleet_step(1,2,2,&[100.0,50.0],&[0.2;2],&[0.1,0.2,0.2,0.1],&[12.0],true).unwrap();
        assert!((o.catch[0]-10.0*(-0.1_f64).exp()).abs()<1e-12);
        assert!((o.next[1]-150.0*(-0.2_f64).exp()*0.7).abs()<1e-12);
        assert_eq!(o.next[0],12.0);
        assert!(fleet_step(1,2,1,&[1.0;2],&[0.1;2],&[1.0;2],&[1.0],true).is_err());
    }
    #[test]
    fn baranov_and_zero_mortality() {
        let o=fleet_step(1,2,2,&[100.0;2],&[0.0;2],&[0.0;4],&[3.0],false).unwrap();
        assert_eq!(o.next,vec![3.0,200.0]);assert_eq!(o.catch,vec![0.0;4]);
        let o=fleet_step(1,2,2,&[100.0;2],&[0.2;2],&[0.1;4],&[3.0],false).unwrap();
        assert!((o.catch[0]-25.0*(1.0-(-0.4_f64).exp())).abs()<1e-12);
    }
}
