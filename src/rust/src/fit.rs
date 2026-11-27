//! Bounded quadratic log-index fitting, entirely in Rust (no optimizer crate).
use std::slice;
fn solve(a:&[f64], b:&[f64])->Result<Vec<f64>, &'static str> {
    let n=b.len();let mut l=vec![0.0;n*n];
    let scale=(0..n).map(|i|a[i*n+i]).fold(0.0_f64,f64::max);
    for i in 0..n {for j in 0..=i {
        let mut value=a[i*n+j];for k in 0..j {value-=l[i*n+k]*l[j*n+k];}
        if i==j {if !value.is_finite() || value<=scale*1e-14 {return Err("unidentified or ill-conditioned log-index model");}l[i*n+j]=value.sqrt();}
        else {l[i*n+j]=value/l[j*n+j];}
    }}
    let mut x=b.to_vec();
    for i in 0..n {for j in 0..i {x[i]-=l[i*n+j]*x[j];}x[i]/=l[i*n+i];}
    for i in (0..n).rev() {for j in i+1..n {x[i]-=l[j*n+i]*x[j];}x[i]/=l[i*n+i];}
    Ok(x)
}
struct Problem<'a> {n:usize,k:usize,x:&'a[f64],base:&'a[f64],obs:&'a[f64],sd:&'a[f64],weight:&'a[f64],mean:&'a[f64],precision:&'a[f64],ss3:bool}
struct Evaluation {prediction:Vec<f64>,terms:Vec<f64>,penalties:Vec<f64>,gradient:Vec<f64>,value:f64}
impl Problem<'_> {
 fn evaluate(&self,p:&[f64])->Result<Evaluation,&'static str> {
    let mut o=Evaluation{prediction:vec![0.0;self.n],terms:vec![0.0;self.n],penalties:vec![0.0;self.k],gradient:vec![0.0;self.k],value:0.0};
    for i in 0..self.n {
        let eta=(0..self.k).map(|j|self.x[i+self.n*j]*p[j]).sum::<f64>();
        let residual=self.base[i].ln()+eta-self.obs[i].ln();
        o.prediction[i]=(self.base[i].ln()+eta).exp();
        o.terms[i]=self.weight[i]*(0.5*(residual/self.sd[i]).powi(2)+if self.ss3 {self.sd[i].ln()}else{0.0});
        o.value+=o.terms[i];
        for j in 0..self.k {o.gradient[j]+=self.weight[i]*residual/self.sd[i].powi(2)*self.x[i+self.n*j];}
    }
    for j in 0..self.k {let d=p[j]-self.mean[j];o.penalties[j]=0.5*self.precision[j]*d*d;o.value+=o.penalties[j];o.gradient[j]+=self.precision[j]*d;}
    if !o.value.is_finite() || o.prediction.iter().any(|x|!x.is_finite() || *x<=0.0) || o.gradient.iter().any(|x|!x.is_finite()) {return Err("log-index numerical overflow");}
    Ok(o)
 }
 fn hessian(&self)->Vec<f64> {
    let mut h=vec![0.0;self.k*self.k];
    for j in 0..self.k {for l in 0..=j {
        let v=(0..self.n).map(|i|self.weight[i]/self.sd[i].powi(2)*self.x[i+self.n*j]*self.x[i+self.n*l]).sum::<f64>();
        h[j*self.k+l]=v;h[l*self.k+j]=v;
    }h[j*self.k+j]+=self.precision[j];}h
 }
}
fn projected(p:&[f64],g:&[f64],lower:&[f64],upper:&[f64])->f64 {
    (0..p.len()).map(|j|if(p[j]==lower[j]&&g[j]>=0.0)||(p[j]==upper[j]&&g[j]<=0.0){0.0}else{g[j].abs()}).fold(0.0_f64,f64::max)
}
struct Fit {par:Vec<f64>,initial:f64,final_eval:Evaluation,hessian:Vec<f64>,iterations:usize,pg:f64,converged:bool}
fn optimize(problem:&Problem<'_>,start:&[f64],lower:&[f64],upper:&[f64],tol:f64,maxit:usize)->Result<Fit,&'static str> {
    let k=problem.k;let h=problem.hessian();
    // Require a uniquely identified quadratic before fitting, including priors.
    solve(&h,&vec![0.0;k])?;
    let initial=problem.evaluate(start)?.value;
    let mut p=start.to_vec();let mut active=(0..k).map(|j|p[j]==lower[j]||p[j]==upper[j]).collect::<Vec<_>>();
    let mut iterations=0;
    for iter in 0..maxit {
        iterations=iter+1;let e=problem.evaluate(&p)?;
        if projected(&p,&e.gradient,lower,upper)<=tol {break;}
        let free=(0..k).filter(|j|!active[*j]).collect::<Vec<_>>();
        let free_max=free.iter().map(|j|e.gradient[*j].abs()).fold(0.0_f64,f64::max);
        if free_max>tol {
            let mut sub=Vec::with_capacity(free.len()*free.len());let rhs=free.iter().map(|j|-e.gradient[*j]).collect::<Vec<_>>();
            for &j in &free {for &l in &free {sub.push(h[j*k+l]);}}
            let direction=solve(&sub,&rhs)?;let mut alpha=1.0_f64;let mut hit=None;
            for (i,&j) in free.iter().enumerate() {
                let limit=if direction[i]>0.0 {(upper[j]-p[j])/direction[i]}else if direction[i]<0.0 {(lower[j]-p[j])/direction[i]}else{f64::INFINITY};
                if limit<alpha {alpha=limit.max(0.0);hit=Some(j);}
            }
            for (i,&j) in free.iter().enumerate(){p[j]=(p[j]+alpha*direction[i]).clamp(lower[j],upper[j]);}
            if let Some(j)=hit {p[j]=if (p[j]-lower[j]).abs()<(p[j]-upper[j]).abs(){lower[j]}else{upper[j]};active[j]=true;}
        } else {
            let release=(0..k).filter(|j|active[*j]).map(|j|{let violation=if p[j]==lower[j]{-e.gradient[j]}else{e.gradient[j]};(j,violation)}).filter(|(_,v)|*v>tol).max_by(|a,b|a.1.total_cmp(&b.1));
            if let Some((j,_))=release {active[j]=false;}else{break;}
        }
    }
    let e=problem.evaluate(&p)?;let pg=projected(&p,&e.gradient,lower,upper);
    Ok(Fit{par:p,initial,final_eval:e,hessian:h,iterations,pg,converged:pg<=tol})
}
/// # Safety
/// R validates dimensions. Matrix X is column-major, Hessian is symmetric.
#[no_mangle]
pub unsafe extern "C" fn russt_fit_indices(n:*const i32,k:*const i32,x:*const f64,base:*const f64,obs:*const f64,sd:*const f64,weight:*const f64,
 start:*const f64,lower:*const f64,upper:*const f64,mean:*const f64,precision:*const f64,mode:*const i32,tol:*const f64,maxit:*const i32,
 par:*mut f64,pred:*mut f64,terms:*mut f64,penalty:*mut f64,gradient:*mut f64,hessian:*mut f64,stats:*mut f64,status:*mut i32) {
 *status=1;if *n<1||*k<1||*maxit<1||![0,2].contains(&*mode)||!(*tol).is_finite()||*tol<=0.0{return;}
 let (n,k)=(*n as usize,*k as usize);
 let result=std::panic::catch_unwind(||{
    let x=slice::from_raw_parts(x,n*k);let base=slice::from_raw_parts(base,n);let obs=slice::from_raw_parts(obs,n);let sd=slice::from_raw_parts(sd,n);let weight=slice::from_raw_parts(weight,n);
    let start=slice::from_raw_parts(start,k);let lower=slice::from_raw_parts(lower,k);let upper=slice::from_raw_parts(upper,k);let mean=slice::from_raw_parts(mean,k);let precision=slice::from_raw_parts(precision,k);
    if x.iter().chain(base).chain(obs).chain(sd).chain(weight).chain(start).chain(lower).chain(upper).chain(mean).chain(precision).any(|v|!v.is_finite())
        || base.iter().chain(obs).chain(sd).any(|v|*v<=0.0)||weight.iter().chain(precision).any(|v|*v<0.0)
        || (0..k).any(|j|lower[j]>=upper[j]||start[j]<lower[j]||start[j]>upper[j]){return Err("invalid fitting data");}
    let problem=Problem{n,k,x,base,obs,sd,weight,mean,precision,ss3:*mode==2};
    let o=optimize(&problem,start,lower,upper,*tol,*maxit as usize)?;
    slice::from_raw_parts_mut(par,k).copy_from_slice(&o.par);slice::from_raw_parts_mut(pred,n).copy_from_slice(&o.final_eval.prediction);
    slice::from_raw_parts_mut(terms,n).copy_from_slice(&o.final_eval.terms);slice::from_raw_parts_mut(penalty,k).copy_from_slice(&o.final_eval.penalties);
    slice::from_raw_parts_mut(gradient,k).copy_from_slice(&o.final_eval.gradient);slice::from_raw_parts_mut(hessian,k*k).copy_from_slice(&o.hessian);
    slice::from_raw_parts_mut(stats,5).copy_from_slice(&[o.initial,o.final_eval.value,o.pg,o.iterations as f64,if o.converged{0.0}else{1.0}]);
    Ok::<(),&str>(())
 });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
#[cfg(test)]
mod tests{
 use super::*;
 #[test]fn coupled_box_solution(){
  let p=Problem{n:2,k:2,x:&[1.0,1.0,0.0,1.0],base:&[1.0;2],obs:&[1.0,2.0_f64.exp()],sd:&[1.0;2],weight:&[1.0;2],mean:&[0.0;2],precision:&[0.0;2],ss3:false};
  let f=optimize(&p,&[0.0;2],&[-1.0;2],&[1.0;2],1e-10,100).unwrap();
  assert!(f.converged);assert!((f.par[0]-0.5).abs()<1e-12);assert_eq!(f.par[1],1.0);
 }
 #[test]fn unidentifiable_rejected(){assert!(solve(&[1.0,1.0,1.0,1.0],&[0.0,0.0]).is_err());}
}
