//! Native phased projected inverse-BFGS; every accepted derivative is reverse AD.
use crate::{cod_gradient, cod_objective};
use std::{slice, thread, time::Instant};
fn scalar(data:&[f64],p:&[f64],controls:&[f64])->f64{
 let mut dev=vec![0.0;150];for y in 23..50{dev[y*3]=p[108+y-23];dev[y*3+1]=p[135+y-23];}for y in 5..50{dev[y*3+2]=p[162+y-5];}
 let mut cfg=controls.to_vec();cfg[0]=p[25];
 cod_objective::evaluate(data,&p[..19],&p[28..44],&dev,&p[19..25],&p[44..108],&p[26..28],&cfg).map(|x|x[11]).unwrap_or(f64::INFINITY)
}
fn project(p:&mut[f64],lo:&[f64],hi:&[f64],active:&[usize]){
 for &j in active{p[j]=p[j].clamp(lo[j],hi[j]);}
 if active.contains(&58){
  let mut l=-20.0;let mut r=20.0;for _ in 0..70{let t=(l+r)*0.5;let s=(58..108).map(|j|(p[j]-t).clamp(lo[j],hi[j])).sum::<f64>();if s>0.0{l=t}else{r=t}}
  for j in 58..108{p[j]=(p[j]-(l+r)*0.5).clamp(lo[j],hi[j]);}
 }
}
fn tangent(mut g:Vec<f64>,active:&[usize])->Vec<f64>{
 if active.contains(&58){let mean=g[58..108].iter().sum::<f64>()/50.0;for j in 58..108{g[j]-=mean;}}
 g
}
fn dot(a:&[f64],b:&[f64])->f64{a.iter().zip(b).map(|(a,b)|a*b).sum()}
fn identity(k:usize)->Vec<f64>{let mut h=vec![0.0;k*k];for i in 0..k{h[i*k+i]=1.0;}h}
// Each block owns its perturbation vector. The inputs are immutable, and
// probes use only the scalar Rust evaluator, with no tape or calls into R.
fn curvature_block(
    objective: &impl Fn(&[f64]) -> f64,
    parameters: &[f64],
    lower: &[f64],
    upper: &[f64],
    value: f64,
    active: &[usize],
) -> Vec<(usize, f64)> {
    let mut probe = parameters.to_vec();
    let mut result = Vec::with_capacity(active.len());
    for &j in active {
        let start = parameters[j];
        let step = 1e-4 * (1.0 + start.abs());
        let up = (start + step).min(upper[j]);
        let down = (start - step).max(lower[j]);
        if up > start && down < start {
            probe[j] = up;
            let above = objective(&probe);
            probe[j] = down;
            let below = objective(&probe);
            probe[j] = start;
            let curvature = 2.0 * ((above - value) / (up - start)
                - (value - below) / (start - down)) / (up - down);
            let scale = if curvature > 1e-10 && curvature.is_finite() {
                let width = upper[j] - lower[j];
                (1.0 / curvature.sqrt()).clamp(width * 1e-6, width * 0.25)
            } else {
                1.0
            };
            result.push((j, scale));
        }
    }
    result
}

fn curvature_scales(
    objective: impl Fn(&[f64]) -> f64 + Sync,
    parameters: &[f64],
    lower: &[f64],
    upper: &[f64],
    value: f64,
    active: &[usize],
    workers: usize,
) -> (Vec<f64>, usize) {
    let block = |indices: &[usize]| curvature_block(
        &objective, parameters, lower, upper, value, indices,
    );
    let mut scales = vec![1.0; parameters.len()];
    let mut evaluations = 0;
    let mut merge = |results: Vec<(usize, f64)>| {
        evaluations += 2 * results.len();
        for (j, scale) in results {
            scales[j] = scale;
        }
    };
    if workers <= 1 || active.len() <= 1 {
        merge(block(active));
    } else {
        let chunk_size = (active.len() + workers - 1) / workers;
        thread::scope(|scope| {
            let mut chunks = active.chunks(chunk_size);
            let first = chunks.next().expect("nonempty active phase");
            // Join and merge in the original coordinate order. The calling
            // thread computes one block while the other blocks run.
            let handles: Vec<_> = chunks.map(|indices| {
                let block = &block;
                scope.spawn(move || block(indices))
            }).collect();
            merge(block(first));
            for handle in handles {
                merge(handle.join().expect("curvature worker completed"));
            }
        });
    }
    (scales, evaluations)
}

/// # Safety
/// n packet values; 207 parameters/bounds/phases; controls9; fit controls4;
/// diagnostics69 (six overall, ten phase rows of six, three curvature fields).
/// R validates buffers.
#[no_mangle]
pub unsafe extern "C" fn russt_cod_fit(n:*const i32,data:*const f64,p:*mut f64,lo:*const f64,hi:*const f64,phase:*const i32,controls:*const f64,fit:*const f64,diagnostics:*mut f64,status:*mut i32){
 *status=1;if *n<3{return}
 let run=std::panic::catch_unwind(||{
 let data=slice::from_raw_parts(data,*n as usize);let p=slice::from_raw_parts_mut(p,207);let lo=slice::from_raw_parts(lo,207);let hi=slice::from_raw_parts(hi,207);let phase=slice::from_raw_parts(phase,207);let controls=slice::from_raw_parts(controls,9);let fit=slice::from_raw_parts(fit,4);
 if fit[0]<1.0||fit[1]<=0.0||fit[3]<1.0||fit[3]>16.0||fit[3].fract()!=0.0||fit.iter().any(|x|!x.is_finite()){return Err("fit controls")}
 let out=slice::from_raw_parts_mut(diagnostics,69);out.fill(0.0);
 let available = thread::available_parallelism().map_or(1, |count| count.get());
 let workers = (fit[3] as usize).min(available);
 let mut curvature_evaluations = 0;
 let mut curvature_seconds = 0.0;
 let maxphase=phase.iter().copied().max().unwrap_or(0);if maxphase>10{return Err("phase limit")}
 let stages=if fit[2]!=0.0{(1..=maxphase).collect::<Vec<_>>()}else{vec![maxphase]};
 let mut previous_active=Vec::new();let mut previous_error=f64::INFINITY;
 let mut total_iters=0;let mut nvalue=0;let mut ngrad=0;let mut v=scalar(data,p,controls);nvalue+=1;let initial=v;
 let mut final_error=f64::INFINITY;
 for stage in stages{
  let active=(0..207).filter(|j|phase[*j]>0&&phase[*j]<=stage).collect::<Vec<_>>();let k=active.len();
  let criterion=if fit[2]!=0.0&&stage<maxphase{if stage<=2{10.0}else{1.0}}else{fit[1]};
  if active==previous_active&&previous_error<=criterion {let at=6+(stage as usize-1)*6;out[at..at+6].copy_from_slice(&[stage as f64,k as f64,v,0.0,previous_error,1.0]);continue;}
  let curvature_start = Instant::now();
  let (mut scale, evaluations) = curvature_scales(
      |probe| scalar(data, probe, controls), p, lo, hi, v, &active, workers,
  );
  curvature_seconds += curvature_start.elapsed().as_secs_f64();
  curvature_evaluations += evaluations;
  nvalue += evaluations;
  if active.contains(&58){let s=scale[58..108].iter().copied().fold(f64::INFINITY,f64::min);scale[58..108].fill(s);}
  let(mut av,raw,_)=cod_gradient::gradient_active(data,p,controls,&active)?;ngrad+=1;let mut g=tangent(raw,&active);let mut h=identity(k);let mut completed=0;let mut stopped=0.0;
  for iteration in 0..fit[0]as usize{
   // Interior sine-coordinate norm matches the reported ADMB gradient scale.
   let error=active.iter().map(|j|{let blocked=(p[*j]<=lo[*j]+1e-12&&g[*j]>0.0)||(p[*j]>=hi[*j]-1e-12&&g[*j]<0.0);if blocked{0.0}else{g[*j].abs()*std::f64::consts::FRAC_PI_2*((p[*j]-lo[*j])*(hi[*j]-p[*j])).max(0.0).sqrt()}}).fold(0.0,f64::max);
   final_error=error;if error<=criterion{stopped=1.0;break}
   let gg=active.iter().map(|j|g[*j]*scale[*j]).collect::<Vec<_>>();
   let mut direction=(0..k).map(|i|-(0..k).map(|j|h[i*k+j]*gg[j]).sum::<f64>()).collect::<Vec<_>>();
   if dot(&direction,&gg)>=0.0{h=identity(k);for i in 0..k{direction[i]=-gg[i];}}
   let mut accepted=None;
   for attempt in 0..2{
    let mut step=1.0;
    for _ in 0..40{
     let mut candidate=p.to_vec();for(i,&j)in active.iter().enumerate(){candidate[j]+=step*direction[i]*scale[j];}project(&mut candidate,lo,hi,&active);
     let slope=active.iter().map(|j|g[*j]*(candidate[*j]-p[*j])).sum::<f64>();
     if slope<0.0{let value=scalar(data,&candidate,controls);nvalue+=1;if value.is_finite()&&value<=av+1e-4*slope{accepted=Some((candidate,value));break}}
     step*=0.5;
    }
    if accepted.is_some(){break}if attempt==0{h=identity(k);for i in 0..k{direction[i]=-gg[i];}}
   }
   let(candidate,value)=match accepted{Some(x)=>x,None=>{stopped=-1.0;break}};
   let(ngvalue,raw,_)=cod_gradient::gradient_active(data,&candidate,controls,&active)?;ngrad+=1;
   if (ngvalue-value).abs()>1e-7*(1.0+value.abs()){return Err("AD/scalar objective discrepancy")}
   let ng=tangent(raw,&active);
   let s=active.iter().map(|j|(candidate[*j]-p[*j])/scale[*j]).collect::<Vec<_>>();let y=active.iter().map(|j|(ng[*j]-g[*j])*scale[*j]).collect::<Vec<_>>();let sy=dot(&s,&y);
   if sy>1e-12*dot(&s,&s).sqrt()*dot(&y,&y).sqrt(){
    let hy=(0..k).map(|i|(0..k).map(|j|h[i*k+j]*y[j]).sum::<f64>()).collect::<Vec<_>>();let a=(1.0+dot(&y,&hy)/sy)/sy;
    for i in 0..k{for j in 0..k{h[i*k+j]+=a*s[i]*s[j]-(s[i]*hy[j]+hy[i]*s[j])/sy;}}
   }
   p.copy_from_slice(&candidate);av=ngvalue;g=ng;completed=iteration+1;total_iters+=1;
  }
  v=av;previous_active=active.clone();previous_error=final_error;let at=6+(stage as usize-1)*6;out[at..at+6].copy_from_slice(&[stage as f64,k as f64,v,completed as f64,final_error,stopped]);
 }
 // Recompute diagnostics at the actual final accepted point.
 let active=(0..207).filter(|j|phase[*j]>0).collect::<Vec<_>>();let(_,g,_)=cod_gradient::gradient_active(data,p,controls,&active)?;ngrad+=1;let g=tangent(g,&active);
 final_error=active.iter().map(|j|g[*j].abs()*std::f64::consts::FRAC_PI_2*((p[*j]-lo[*j])*(hi[*j]-p[*j])).max(0.0).sqrt()).fold(0.0,f64::max);
 out[..6].copy_from_slice(&[v,initial,total_iters as f64,nvalue as f64,ngrad as f64,final_error]);
 out[66..].copy_from_slice(&[curvature_evaluations as f64, curvature_seconds, workers as f64]);
 Ok::<(),&str>(())
 });*status=match run{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
