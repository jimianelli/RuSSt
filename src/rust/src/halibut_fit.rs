//! Native projected BFGS history with reverse-mode automatic derivatives.
//! Main recruitment deviations use the box/zero-sum intersection projection.
use crate::halibut::Model;
use std::slice;
fn dot(x:&[f64],y:&[f64])->f64{x.iter().zip(y).map(|(a,b)|a*b).sum()}
fn value(m:&Model,p:&[f64])->f64{match m.evaluate(p){Ok(v)=>v[8],Err(_)=>f64::INFINITY}}
fn gradient(m:&Model,p:&[f64],active:&[usize],_lo:&[f64],_hi:&[f64],_threads:usize)->Result<Vec<f64>,&'static str>{
 let (_,raw,_)=m.value_gradient(p)?;let mut result=vec![0.0;p.len()];for &j in active{result[j]=raw[j];}
 if active.iter().any(|j|*j>=507&&*j<596){let mean=result[507..596].iter().sum::<f64>()/89.0;for j in 507..596{result[j]-=mean;}}
 Ok(result)
}
fn factor(mut a:Vec<f64>,n:usize)->Option<Vec<f64>>{
 for i in 0..n{for j in 0..=i{let mut v=a[i*n+j];for k in 0..j{v-=a[i*n+k]*a[j*n+k];}if i==j{if !v.is_finite()||v<=0.0{return None};a[i*n+j]=v.sqrt();}else{a[i*n+j]=v/a[j*n+j];}}}Some(a)
}
fn solve_factor(l:&[f64],b:&[f64])->Vec<f64>{let n=b.len();let mut x=b.to_vec();for i in 0..n{for j in 0..i{x[i]-=l[i*n+j]*x[j];}x[i]/=l[i*n+i];}for i in(0..n).rev(){for j in i+1..n{x[i]-=l[j*n+i]*x[j];}x[i]/=l[i*n+i];}x}
fn metric(m:&Model,p:&[f64],active:&[usize],scale:&[f64],lo:&[f64],hi:&[f64],threads:usize)->Result<Vec<f64>,&'static str>{
 let (_,weights)=m.features(p)?;let k=active.len();let used=(0..weights.len()).filter(|i|weights[*i]>0.0).collect::<Vec<_>>();
 let chunk=(k+threads-1)/threads;
 let pieces=std::thread::scope(|scope|{let mut handles=Vec::new();for part in active.chunks(chunk.max(1)){let weights=&weights;let used=&used;
  handles.push(scope.spawn(move||{let mut columns=Vec::new();let mut pp=p.to_vec();for &j in part{let step=1e-6*(1.0+p[j].abs());let up=(p[j]+step).min(hi[j]);let down=(p[j]-step).max(lo[j]);
   pp[j]=up;let (a,_)=m.features(&pp)?;pp[j]=down;let(b,_)=m.features(&pp)?;pp[j]=p[j];
   columns.push(used.iter().map(|i|(a[*i]-b[*i])/(up-down)*scale[j]*weights[*i].sqrt()).collect::<Vec<_>>());
  }Ok::<_,&str>(columns)}));}handles.into_iter().map(|h|h.join()).collect::<Vec<_>>()});
 let mut columns=Vec::new();for piece in pieces{columns.extend(piece.map_err(|_|"metric worker")??);}
 let columns=&columns;
 let pieces=std::thread::scope(|scope|{let mut handles=Vec::new();for rows in (0..k).collect::<Vec<_>>().chunks(chunk.max(1)){
  let rows=rows.to_vec();handles.push(scope.spawn(move||{let mut entries=Vec::new();for i in rows{for j in 0..=i{entries.push((i,j,dot(&columns[i],&columns[j])));}}entries}));}handles.into_iter().map(|h|h.join()).collect::<Vec<_>>()});
 let mut h=vec![0.0;k*k];for piece in pieces{for(i,j,v)in piece.map_err(|_|"metric multiplication")?{h[i*k+j]=v;h[j*k+i]=v;}}
 for(i,&j)in active.iter().enumerate(){h[i*k+i]+=m.penalty_precision(p,j)*scale[j]*scale[j];}
 for damping in [1e-3,1e-2,0.1,1.0,10.0]{let mut trial=h.clone();for i in 0..k{trial[i*k+i]+=damping;}if let Some(l)=factor(trial,k){return Ok(l)}}Err("metric not positive definite")
}
fn precondition(l:&[f64],q:&[f64],active:&[usize],scale:&[f64])->Vec<f64>{
 let rhs=active.iter().map(|j|q[*j]).collect::<Vec<_>>();let mut d=solve_factor(l,&rhs);
 let c=active.iter().map(|j|if *j>=507&&*j<596{scale[*j]}else{0.0}).collect::<Vec<_>>();
 if dot(&c,&c)>0.0{let invc=solve_factor(l,&c);let multiplier=dot(&c,&d)/dot(&c,&invc);for i in 0..d.len(){d[i]-=multiplier*invc[i];}}
 let mut full=vec![0.0;606];for(i,&j)in active.iter().enumerate(){full[j]=d[i];}full
}

fn project(x:&mut[f64],lo:&[f64],hi:&[f64],active:&[usize]){
 for &j in active{x[j]=x[j].clamp(lo[j],hi[j]);}
 // Full parameter indices: main recruitment years 1925..2013.
 if active.iter().any(|j|*j>=507&&*j<596){
  let mut left=-20.0;let mut right=20.0;
  for _ in 0..70{let shift=0.5*(left+right);let sum=(507..596).map(|j|(x[j]-shift).clamp(lo[j],hi[j])).sum::<f64>();if sum>0.0{left=shift}else{right=shift}}
  let shift=0.5*(left+right);for j in 507..596{x[j]=(x[j]-shift).clamp(lo[j],hi[j]);}
 }
}
/// # Safety
/// Buffers carry 606 parameters/bounds/scales/phases, six controls and diagnostics.
#[no_mangle]
pub unsafe extern "C" fn russt_halibut_fit(n:*const i32,data:*const f64,p:*mut f64,lo:*const f64,hi:*const f64,scale:*const f64,phase:*const i32,control:*const f64,diagnostic:*mut f64,status:*mut i32){
 *status=2;if *n<4{return}
 let run=std::panic::catch_unwind(||{
 let m=Model::read(slice::from_raw_parts(data,*n as usize))?;
 let p=slice::from_raw_parts_mut(p,606);let lo=slice::from_raw_parts(lo,606);let hi=slice::from_raw_parts(hi,606);let mut scale=slice::from_raw_parts(scale,606).to_vec();let phase=slice::from_raw_parts(phase,606);let cfg=slice::from_raw_parts(control,6);
 let maxit=cfg[0]as usize;let tol=cfg[1];let threads=(cfg[2]as usize).clamp(1,16);let phased=cfg[3]!=0.0;let maximum=phase.iter().copied().max().unwrap_or(0);
 if maxit==0||tol<=0.0||!tol.is_finite()||p.iter().chain(lo).chain(hi).chain(&scale).any(|x|!x.is_finite())||scale.iter().any(|x|*x<=0.0){return Err("fit controls")}
 let stages=if phased{(1..=maximum).filter(|s|phase.contains(s)).collect::<Vec<_>>()}else{vec![maximum]};
 let mut iterations=0;let mut evaluations=0;let mut final_pg=f64::INFINITY;let mut converged=false;let mut stage_rows=Vec::new();
 let mut v=value(&m,p);if !v.is_finite(){return Err("initial objective")}
 for stage in stages{
  let active=(0..606).filter(|j|phase[*j]>0&&phase[*j]<=stage&&hi[*j]>lo[*j]).collect::<Vec<_>>();
  if active.is_empty(){continue}
  // Normalize each coordinate by local objective curvature at this phase's start.
  let mut probe=p.to_vec();for &j in &active{let step=1e-4*(1.0+p[j].abs());let up=(p[j]+step).min(hi[j]);let down=(p[j]-step).max(lo[j]);
   if up>p[j]&&down<p[j]{probe[j]=up;let vu=value(&m,&probe);probe[j]=down;let vd=value(&m,&probe);probe[j]=p[j];evaluations+=2;
    let curvature=2.0*((vu-v)/(up-p[j])-(v-vd)/(p[j]-down))/(up-down);
    if curvature.is_finite()&&curvature>1e-8{scale[j]=(1.0/curvature.sqrt()).clamp((hi[j]-lo[j])*1e-5,(hi[j]-lo[j])*0.25);}
   }
  }
  // Equal scales retain orthogonality of the main zero-sum deviation subspace.
  if active.iter().any(|j|*j>=507&&*j<596){let common=scale[507..596].iter().copied().fold(f64::INFINITY,f64::min);for j in 507..596{scale[j]=common;}}
  let mut g=gradient(&m,p,&active,lo,hi,threads)?;evaluations+=1;
  let mut sh:Vec<Vec<f64>>=Vec::new();let mut yh:Vec<Vec<f64>>=Vec::new();
  let mut metric_l=metric(&m,p,&active,&scale,lo,hi,threads)?;evaluations+=active.len()*2;
  for iteration in 0..maxit{
   if iteration>0&&iteration%1000==0{metric_l=metric(&m,p,&active,&scale,lo,hi,threads)?;evaluations+=active.len()*2;sh.clear();yh.clear();}
   let x=p.iter().zip(&scale).map(|(a,b)|a/b).collect::<Vec<_>>();
   let mut gg=vec![0.0;606];for &j in &active{gg[j]=g[j]*scale[j];}
   let mut trial=p.to_vec();for &j in &active{trial[j]-=gg[j]*scale[j];}project(&mut trial,lo,hi,&active);
   let pg=active.iter().map(|j|((p[*j]-trial[*j])/scale[*j]).abs()).fold(0.0_f64,f64::max);
   if pg<=tol{break}
   let mut q=gg.clone();let mut alpha=vec![0.0;sh.len()];
   for i in (0..sh.len()).rev(){alpha[i]=dot(&sh[i],&q)/dot(&sh[i],&yh[i]);for &j in &active{q[j]-=alpha[i]*yh[i][j];}}
   let mut direction=precondition(&metric_l,&q,&active,&scale);
   for i in 0..sh.len(){let beta=dot(&yh[i],&direction)/dot(&sh[i],&yh[i]);for &j in &active{direction[j]+=sh[i][j]*(alpha[i]-beta);}}
   let mut step=1.0;let mut accepted=None;
   for _ in 0..35{
    let mut candidate=p.to_vec();for &j in &active{candidate[j]-=step*direction[j]*scale[j];}project(&mut candidate,lo,hi,&active);
    let slope=active.iter().map(|j|g[*j]*(candidate[*j]-p[*j])).sum::<f64>();
    let next=value(&m,&candidate);evaluations+=1;
    if slope<0.0&&next.is_finite()&&next<=v+1e-4*slope{accepted=Some((candidate,next));break}
    step*=0.5;
   }
   if accepted.is_none(){
    sh.clear();yh.clear();step=1.0;
    for _ in 0..45{let mut candidate=p.to_vec();for &j in &active{candidate[j]-=step*gg[j]*scale[j];}project(&mut candidate,lo,hi,&active);
     let slope=active.iter().map(|j|g[*j]*(candidate[*j]-p[*j])).sum::<f64>();let next=value(&m,&candidate);evaluations+=1;
     if slope<0.0&&next.is_finite()&&next<=v+1e-4*slope{accepted=Some((candidate,next));break}step*=0.5;
    }
   }
   let (candidate,next)=match accepted{Some(z)=>z,None=>break};
   let ng=gradient(&m,&candidate,&active,lo,hi,threads)?;evaluations+=1;
   let mut s=vec![0.0;606];let mut y=vec![0.0;606];for &j in &active{s[j]=candidate[j]/scale[j]-x[j];y[j]=(ng[j]-g[j])*scale[j];}
   if dot(&s,&y)>1e-12*dot(&s,&s).sqrt()*dot(&y,&y).sqrt(){if sh.len()==600{sh.remove(0);yh.remove(0);}sh.push(s);yh.push(y);}
   p.copy_from_slice(&candidate);v=next;g=ng;iterations+=1;
  }
  let mut projected=p.to_vec();for &j in &active{projected[j]-=g[j]*scale[j]*scale[j];}project(&mut projected,lo,hi,&active);
  final_pg=active.iter().map(|j|((p[*j]-projected[*j])/scale[*j]).abs()).fold(0.0_f64,f64::max);converged=final_pg<=tol;
  stage_rows.push((stage,v,final_pg,converged));
 }
 let diag=slice::from_raw_parts_mut(diagnostic,5+9*4);diag.fill(0.0);diag[0]=v;diag[1]=iterations as f64;diag[2]=evaluations as f64;diag[3]=final_pg;diag[4]=if converged{0.0}else{1.0};
 for (i,(stage,val,pg,conv))in stage_rows.iter().take(9).enumerate(){diag[5+4*i]=*stage as f64;diag[6+4*i]=*val;diag[7+4*i]=*pg;diag[8+4*i]=if *conv{0.0}else{1.0};}
 Ok::<(),&str>(())
 });*status=match run{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
