//! Independent equations for SS3's annual hybrid-F iterations and explicit
//! observation projections. No SS3 source is linked or copied.
use std::slice;
use crate::ad::Scalar;
fn bar(z: f64) -> f64 { if z.abs()<1e-8 {1.0-z/2.0+z*z/6.0} else {-(-z).exp_m1()/z} }
fn join(x:f64, threshold:f64)->f64 { let t=30.0*(x-threshold);1.0/(1.0+<f64 as Scalar>::exp(t)) }
pub fn solve(n:&[f64],m:&[f64],ret:&[f64],dead:&[f64],obs:&[f64],cap:f64,iters:usize)->Result<(Vec<f64>,Vec<f64>,Vec<f64>,Vec<f64>,Vec<f64>),&'static str>{
 let cells=n.len(); let fleets=obs.len();
 if cells==0||fleets==0||m.len()!=cells||ret.len()!=cells*fleets||dead.len()!=ret.len()||iters==0||iters>100||cap<=0.0||!cap.is_finite()||n.iter().chain(m).chain(ret).chain(dead).chain(obs).any(|v|!v.is_finite()||*v<0.0){return Err("hybrid inputs")}
 let mut rates=vec![0.0;fleets];
 for f in 0..fleets {
  if obs[f]==0.0 {continue}
  let vulnerable=(0..cells).map(|k|n[k]*(-m[k]/2.0).exp()*ret[f*cells+k]).sum::<f64>();
  let u=obs[f]/(vulnerable+0.1*obs[f]); let j=join(u,0.95);
  rates[f]=-(1.0-(j*u+(1.0-j)*0.95)).ln();
 }
 let mortality=|rates:&[f64]| (0..cells).map(|k|m[k]+(0..fleets).map(|f|rates[f]*dead[f*cells+k]).sum::<f64>()).collect::<Vec<_>>();
 for _ in 1..iters {
  let z=mortality(&rates);
  let predicted=(0..fleets).map(|f|rates[f]*(0..cells).map(|k|n[k]*ret[f*cells+k]*bar(z[k])).sum::<f64>()).sum::<f64>();
  let adjust=obs.iter().sum::<f64>()/(predicted+0.0001);
  let adjusted=(0..cells).map(|k|m[k]+adjust*(z[k]-m[k])).collect::<Vec<_>>();
  for f in 0..fleets {
   if obs[f]==0.0 {rates[f]=0.0;continue}
   let vulnerable=(0..cells).map(|k|n[k]*ret[f*cells+k]*bar(adjusted[k])).sum::<f64>();
   let proposed=obs[f]/(vulnerable+0.0001);let j=join(proposed,0.95*cap);
   rates[f]=j*proposed+(1.0-j)*cap;
  }
 }
 let z=mortality(&rates);let survivors=(0..cells).map(|k|n[k]*(-z[k]).exp()).collect::<Vec<_>>();
 let mut catches=vec![0.0;cells*fleets];let mut retained=vec![0.0;fleets];
 for f in 0..fleets {for k in 0..cells {catches[f*cells+k]=n[k]*rates[f]*dead[f*cells+k]*bar(z[k]);retained[f]+=n[k]*rates[f]*ret[f*cells+k]*bar(z[k]);}}
 if rates.iter().chain(&z).chain(&survivors).chain(&catches).chain(&retained).any(|x|!x.is_finite()){return Err("hybrid overflow")}
 Ok((rates,z,survivors,catches,retained))
}
/// # Safety
/// R validates group/age/fleet dimensions and exact buffer sizes.
#[no_mangle]
pub unsafe extern "C" fn russt_hybrid(g:*const i32,a:*const i32,f:*const i32,n:*const f64,m:*const f64,ret:*const f64,dead:*const f64,obs:*const f64,recr:*const f64,fec:*const f64,cfg:*const f64,rates:*mut f64,z:*mut f64,surv:*mut f64,catch:*mut f64,retcatch:*mut f64,next:*mut f64,spawning:*mut f64,status:*mut i32){
 *status=1;if *g<1||*a<2||*f<1{return}let(g,a,f)=(*g as usize,*a as usize,*f as usize);
 let result=std::panic::catch_unwind(||{let size=g.checked_mul(a).ok_or("dimensions")?;let total=size.checked_mul(f).ok_or("dimensions")?;
  let cfg=slice::from_raw_parts(cfg,2);if cfg[1].fract()!=0.0||cfg[1]<1.0||cfg[1]>100.0{return Err("iterations")}
  let (rr,zz,ss,cc,rc)=solve(slice::from_raw_parts(n,size),slice::from_raw_parts(m,size),slice::from_raw_parts(ret,total),slice::from_raw_parts(dead,total),slice::from_raw_parts(obs,f),cfg[0],cfg[1] as usize)?;
  let fec=slice::from_raw_parts(fec,size);if fec.iter().any(|x|!x.is_finite()||*x<0.0){return Err("spawning weights")}
  let spawning_value=(0..size).map(|k|*n.add(k)*fec[k]).sum::<f64>();if !spawning_value.is_finite(){return Err("spawning overflow")};*spawning=spawning_value;
  let recruits=slice::from_raw_parts(recr,g);if recruits.iter().any(|x|!x.is_finite()||*x<0.0){return Err("recruitment")}
  let mut nn=vec![0.0;size];nn[..g].copy_from_slice(recruits);for age in 0..a{for group in 0..g{nn[group+g*(age+1).min(a-1)]+=ss[group+g*age];}}
  slice::from_raw_parts_mut(rates,f).copy_from_slice(&rr);slice::from_raw_parts_mut(z,size).copy_from_slice(&zz);slice::from_raw_parts_mut(surv,size).copy_from_slice(&ss);slice::from_raw_parts_mut(catch,total).copy_from_slice(&cc);slice::from_raw_parts_mut(retcatch,f).copy_from_slice(&rc);slice::from_raw_parts_mut(next,size).copy_from_slice(&nn);Ok::<(),&str>(())
 });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
/// # Safety
/// Exact state-by-bin column-major kernel and observed/returned bin vectors.
#[no_mangle]
pub unsafe extern "C" fn russt_projection(n:*const i32,b:*const i32,x:*const f64,kernel:*const f64,obs:*const f64,cfg:*const f64,pred:*mut f64,processed:*mut f64,loss:*mut f64,status:*mut i32){
 *status=1;if *n<1||*b<2{return}let(n,b)=(*n as usize,*b as usize);
 let result=std::panic::catch_unwind(||{let x=slice::from_raw_parts(x,n);let k=slice::from_raw_parts(kernel,n.checked_mul(b).ok_or("dimensions")?);let o=slice::from_raw_parts(obs,b);let cfg=slice::from_raw_parts(cfg,4);
 if x.iter().chain(k).chain(o).chain(cfg).any(|v|!v.is_finite()||*v<0.0)||o.iter().sum::<f64>()<=0.0{return Err("projection inputs")}
 let mut p=(0..b).map(|j|(0..n).map(|i|x[i]*k[i+n*j]).sum::<f64>()).collect::<Vec<_>>();let sum=p.iter().sum::<f64>();if sum<=0.0{return Err("empty prediction")}
 let os=o.iter().sum::<f64>();let mut o=o.iter().map(|v|v/os+cfg[0]).collect::<Vec<_>>();for v in &mut p{*v=*v/sum+cfg[0];}
 let ps=p.iter().sum::<f64>();let os=o.iter().sum::<f64>();let mut value=0.0;
 for j in 0..b{p[j]/=ps;o[j]/=os;if o[j]>0.0{if p[j]<=0.0{return Err("zero predicted bin")};value+=o[j]*(o[j]/p[j]).ln();}}
 value*=cfg[1].max(cfg[2])*cfg[3];if !value.is_finite(){return Err("projection overflow")}
 slice::from_raw_parts_mut(pred,b).copy_from_slice(&p);slice::from_raw_parts_mut(processed,b).copy_from_slice(&o);*loss=value;Ok::<(),&str>(())
 });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
fn index_value(coef:&[f64],obs:&[f64],sd:&[f64],q:f64,extra:f64)->f64{(0..coef.len()).map(|i|{let s=sd[i]+extra;let r=(obs[i].ln()-coef[i].ln())-q;0.5*(r/s).powi(2)+s.ln()}).sum()}
/// # Safety
/// R passes positive coefficients, observations, input SDs and six fit controls.
#[no_mangle]
pub unsafe extern "C" fn russt_index_variance(n:*const i32,coef:*const f64,obs:*const f64,sd:*const f64,cfg:*const f64,out:*mut f64,status:*mut i32){
 *status=1;if *n<2{return}let n=*n as usize;
 let result=std::panic::catch_unwind(||{let c=slice::from_raw_parts(coef,n);let o=slice::from_raw_parts(obs,n);let s=slice::from_raw_parts(sd,n);let cfg=slice::from_raw_parts(cfg,6);
 if c.iter().chain(o).chain(s).any(|x|!x.is_finite()||*x<=0.0)||cfg.iter().any(|x|!x.is_finite())||cfg[0]>=cfg[1]||cfg[2]<0.0||cfg[2]>=cfg[3]||cfg[4]<cfg[0]||cfg[4]>cfg[1]||cfg[5]<cfg[2]||cfg[5]>cfg[3]{return Err("index inputs")}
 let profile=|extra:f64|{let mut wsum=0.0;let mut qsum=0.0;for i in 0..n{let w=1.0/(s[i]+extra).powi(2);wsum+=w;qsum+=w*(o[i].ln()-c[i].ln());}let q=(qsum/wsum).clamp(cfg[0],cfg[1]);(index_value(c,o,s,q,extra),q)};
 // Cover every grid bracket, refine local minima, and include both boundaries.
 let grid=(0..=128).map(|i|cfg[2]+(cfg[3]-cfg[2])*i as f64/128.0).collect::<Vec<_>>();
 let vals=grid.iter().map(|v|profile(*v).0).collect::<Vec<_>>();let mut best=(vals[0],grid[0],profile(grid[0]).1);
 for i in 0..=128{if vals[i]<best.0{best=(vals[i],grid[i],profile(grid[i]).1);}}
 for i in 1..128{if vals[i]<=vals[i-1]&&vals[i]<=vals[i+1]{let mut lo=grid[i-1];let mut hi=grid[i+1];
  for _ in 0..80{let x=lo+(hi-lo)*0.3819660112501051;let y=hi-(hi-lo)*0.3819660112501051;if profile(x).0<profile(y).0{hi=y}else{lo=x}}
  let extra=(lo+hi)*0.5;let(v,q)=profile(extra);if v<best.0{best=(v,extra,q);}
 }}
 let result=[best.2,best.1,best.0,index_value(c,o,s,cfg[4],cfg[5])];if result.iter().any(|x|!x.is_finite()){return Err("index overflow")};slice::from_raw_parts_mut(out,4).copy_from_slice(&result);Ok::<(),&str>(())
 });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
#[cfg(test)]mod tests{use super::*;
 #[test]fn zero_fishing_and_plus_inputs(){let(r,z,s,c,ret)=solve(&[20.,10.],&[0.,0.],&[1.,1.],&[1.,1.],&[0.],3.,5).unwrap();assert_eq!(r,vec![0.]);assert_eq!(z,vec![0.,0.]);assert_eq!(s,vec![20.,10.]);assert_eq!(c,vec![0.,0.]);assert_eq!(ret,vec![0.]);}
 #[test]fn invalid_tuning(){assert!(solve(&[1.],&[0.1],&[1.],&[1.],&[1.],3.,0).is_err());}
}
