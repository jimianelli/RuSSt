//! Catch-conditioned annual Pope transition with SS3-style smooth harvest caps.
use std::slice;
fn positive(x:f64,eps:f64,pen:&mut f64)->f64 {
    if x>=eps {x}else{*pen+=0.01*(x-eps).powi(2);eps/(2.0-x/eps)}
}
/// # Safety
/// R validates all dimensions; matrices are group x age, arrays add fleet last.
#[no_mangle]
pub unsafe extern "C" fn russt_pope_step(g:*const i32,a:*const i32,f:*const i32,
 n:*const f64,m:*const f64,ret:*const f64,dead:*const f64,obs:*const f64,recr:*const f64,settings:*const f64,
 rates:*mut f64,vbio:*mut f64,cat:*mut f64,retcatch:*mut f64,totaldead:*mut f64,z:*mut f64,surv:*mut f64,next:*mut f64,penalty:*mut f64,status:*mut i32){
 *status=1;if *g<1||*a<2||*f<1{return;}
 let (g,a,f)=(*g as usize,*a as usize,*f as usize);
 let result=std::panic::catch_unwind(||{
   let cells=g.checked_mul(a).ok_or("dimensions")?;let size=cells.checked_mul(f).ok_or("dimensions")?;
   let n=slice::from_raw_parts(n,cells);let m=slice::from_raw_parts(m,cells);let ret=slice::from_raw_parts(ret,size);let dead=slice::from_raw_parts(dead,size);
   let obs=slice::from_raw_parts(obs,f);let recr=slice::from_raw_parts(recr,g);let cfg=slice::from_raw_parts(settings,3);
   if n.iter().chain(m).chain(ret).chain(dead).chain(obs).chain(recr).chain(cfg).any(|v|!v.is_finite()||*v<0.0)
    || cfg[0]<=0.0||cfg[0]>=1.0||cfg[1]<=0.0||cfg[1]>=cfg[0]||cfg[2]<=0.0{return Err("invalid Pope data");}
   let (cap,eps,nil)=(cfg[0],cfg[1],cfg[2]);let mut pen=0.0;
   let mid=(0..cells).map(|k|n[k]*(-0.5*m[k]).exp()).collect::<Vec<_>>();
   let mut total=vec![0.0;cells];let mut catches=vec![0.0;size];let mut hs=vec![0.0;f];let mut vb=vec![0.0;f];let mut retained=vec![0.0;f];
   for fleet in 0..f {
     vb[fleet]=(0..cells).map(|k|mid[k]*ret[k+cells*fleet]).sum::<f64>();
     hs[fleet]=cap-positive(cap-obs[fleet]/(vb[fleet]+nil),eps,&mut pen);
     retained[fleet]=hs[fleet]*vb[fleet];
     for k in 0..cells {let j=k+cells*fleet;catches[j]=hs[fleet]*mid[k]*dead[j];total[k]+=catches[j];}
   }
   let mut survivors=vec![0.0;cells];let mut zz=vec![0.0;cells];let mut nn=vec![0.0;cells];nn[..g].copy_from_slice(recr);
   for age in 0..a {for group in 0..g {let k=group+g*age;
     if n[k]>0.0 {
       total[k]=(cap-positive(cap-total[k]/(mid[k]+nil),eps,&mut pen))*mid[k];
       survivors[k]=n[k]*(-m[k]).exp()-total[k]*(-0.5*m[k]).exp();
       zz[k]=-(survivors[k]/n[k]).ln();
     }else{survivors[k]=0.0;total[k]=0.0;zz[k]=m[k];}
     nn[group+g*(age+1).min(a-1)]+=survivors[k];
   }}
   let transformed=(1.0+1000.0*pen/(1000.0+pen)).powi(2)-1.0;
   if !pen.is_finite()||!transformed.is_finite()||nn.iter().chain(&survivors).chain(&zz).chain(&catches).chain(&vb).chain(&hs).chain(&retained).any(|v|!v.is_finite()||*v<0.0){return Err("Pope overflow");}
   slice::from_raw_parts_mut(rates,f).copy_from_slice(&hs);slice::from_raw_parts_mut(vbio,f).copy_from_slice(&vb);slice::from_raw_parts_mut(retcatch,f).copy_from_slice(&retained);
   slice::from_raw_parts_mut(cat,size).copy_from_slice(&catches);slice::from_raw_parts_mut(totaldead,cells).copy_from_slice(&total);
   slice::from_raw_parts_mut(z,cells).copy_from_slice(&zz);slice::from_raw_parts_mut(surv,cells).copy_from_slice(&survivors);slice::from_raw_parts_mut(next,cells).copy_from_slice(&nn);
   *penalty=pen;*penalty.add(1)=transformed;Ok::<(),&str>(())
 });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
#[cfg(test)]mod tests{use super::*;#[test]fn smooth_cap(){let mut p=0.0;assert_eq!(positive(0.3,1e-6,&mut p),0.3);assert_eq!(p,0.0);let v=positive(-1.0,1e-6,&mut p);assert!(v>0.0&&v<1e-6&&p>0.0);}}
