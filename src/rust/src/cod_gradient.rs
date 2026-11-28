//! Canonical-parameter reverse derivatives of the integrated cod objective.
use crate::ad::Reverse;
use std::slice;
pub fn gradient(data:&[f64],parameters:&[f64],controls:&[f64])->Result<(f64,Vec<f64>,usize),&'static str>{
 gradient_mode(data,parameters,controls,None)
}
pub fn gradient_active(data:&[f64],parameters:&[f64],controls:&[f64],active:&[usize])->Result<(f64,Vec<f64>,usize),&'static str>{
 gradient_mode(data,parameters,controls,Some(active))
}
fn gradient_mode(data:&[f64],parameters:&[f64],controls:&[f64],active:Option<&[usize]>)->Result<(f64,Vec<f64>,usize),&'static str>{
 if parameters.len()!=207||controls.len()!=9{return Err("cod dimensions")}
 Reverse::begin();
 let mut p=parameters.iter().map(|x|Reverse::input(*x)).collect::<Vec<_>>();
 // Keep input indices in canonical slot order. Fixed slots remain unused input
 // nodes but their values enter arithmetic as constants, just as in ADMB phases.
 if let Some(active)=active {
  let mut keep=[false;207];for &j in active{if j>=207{return Err("active index")};keep[j]=true;}
  for j in 0..207{if !keep[j]{p[j]=Reverse::constant(parameters[j]);}}
 }
 let data=data.iter().map(|x|Reverse::constant(*x)).collect::<Vec<_>>();
 let mut cfg=controls.iter().map(|x|Reverse::constant(*x)).collect::<Vec<_>>();cfg[0]=p[25];
 let mut dev=vec![Reverse::constant(0.0);150];
 for y in 23..50{dev[y*3]=p[108+y-23];dev[y*3+1]=p[135+y-23];}
 for y in 5..50{dev[y*3+2]=p[162+y-5];}
 let out=crate::cod_ad::objective::evaluate(&data,&p[..19],&p[28..44],&dev,&p[19..25],&p[44..108],&p[26..28],&cfg)?;
 let v=out[11];let(g,nodes)=v.backward(207);
 if !v.value.is_finite()||g.iter().any(|x|!x.is_finite()){return Err("nonfinite cod derivative")}
 Ok((v.value,g,nodes))
}
/// # Safety
/// R supplies packet n, parameter207, controls9, output209 and status.
#[no_mangle]
pub unsafe extern "C" fn russt_cod_gradient(n:*const i32,data:*const f64,p:*const f64,cfg:*const f64,out:*mut f64,status:*mut i32){
 *status=1;if *n<3{return}
 let run=std::panic::catch_unwind(||{
  let(v,g,nodes)=gradient(slice::from_raw_parts(data,*n as usize),slice::from_raw_parts(p,207),slice::from_raw_parts(cfg,9))?;
  let out=slice::from_raw_parts_mut(out,209);out[0]=v;out[1..208].copy_from_slice(&g);out[208]=nodes as f64;Ok::<(),&str>(())
 });*status=match run{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}

/// # Safety
/// As russt_cod_gradient, plus a 207-entry integer activity mask.
#[no_mangle]
pub unsafe extern "C" fn russt_cod_gradient_active(n:*const i32,data:*const f64,p:*const f64,cfg:*const f64,mask:*const i32,out:*mut f64,status:*mut i32){
 *status=1;if *n<3{return}
 let run=std::panic::catch_unwind(||{
  let active=slice::from_raw_parts(mask,207).iter().enumerate().filter_map(|(j,v)|if *v!=0{Some(j)}else{None}).collect::<Vec<_>>();
  let(v,g,nodes)=gradient_active(slice::from_raw_parts(data,*n as usize),slice::from_raw_parts(p,207),slice::from_raw_parts(cfg,9),&active)?;
  let out=slice::from_raw_parts_mut(out,209);out[0]=v;out[1..208].copy_from_slice(&g);out[208]=nodes as f64;Ok::<(),&str>(())
 });*status=match run{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
