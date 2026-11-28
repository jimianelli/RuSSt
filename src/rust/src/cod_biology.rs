//! Configuration-specific Pacific cod biology built from parameters, not
//! report-generated sizes, weights, selection or age-length keys.
//! Equations independently implemented from pinned SS3 conventions.
use crate::ad::Scalar;
use std::slice;
pub const YEARS: usize = 50;
pub const AGES: usize = 15;
pub const LENGTHS: usize = 121;
fn ex(x: f64) -> f64 { <f64 as Scalar>::exp(x) }
fn logistic(x: f64) -> f64 { 1.0 / (1.0 + ex(-x)) }
fn no_shrink(old: f64, new: f64) -> f64 {
    let increment = new-old;
    let j=logistic(-200.0*increment/(1.0+increment.abs()));
    old*j+new*(1.0-j)
}
pub fn curve(age: f64, lmin: f64, linf: f64, k: f64, shape: f64) -> f64 {
    (linf.powf(shape)+(lmin.powf(shape)-linf.powf(shape))*ex(-k*(age-1.5))).powf(1.0/shape)
}
fn increment(size: f64, time: f64, linf: f64, k: f64, shape: f64) -> f64 {
    (size.powf(shape)+(linf.powf(shape)-size.powf(shape))*(1.0-ex(-k*time))).powf(1.0/shape)
}
fn bounded(base: f64, lo: f64, hi: f64, delta: f64) -> f64 {
    lo+(hi-lo)*logistic(((base-lo+1e-7)/(hi-base+1e-7)).ln()+delta)
}
pub fn cdf(x: f64) -> f64 {
    let t=1.0/(1.0+0.2316419*x.abs());
    let tail=0.3989422804*ex(-x*x/2.0)*t*(0.319381530+t*(-0.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))));
    if x>=0.0 {1.0-tail} else {tail}
}
fn key(mean: f64, sd: f64, lower: &[f64]) -> Vec<f64> {
    let mut out=vec![0.0;lower.len()];let mut prev=0.0;
    for j in 0..lower.len()-1 {let p=cdf((lower[j+1]-mean)/sd);out[j]=p-prev;prev=p;}
    out[lower.len()-1]=1.0-prev;out
}
fn selection(p: &[f64], means: &[f64]) -> Vec<f64> {
    let peak=p[0];let second=peak+1.0+(0.99*means[LENGTHS-1]-peak-1.0)*logistic(p[1]);
    let up=ex(p[2]);let down=ex(p[3]);let first=5; // first observed data lower edge 4.5, bin mean 5
    let amin=ex(-(means[first]-peak).powi(2)/up);
    let dmin=ex(-(means[LENGTHS-1]-second).powi(2)/down);
    let mut out=vec![0.0;LENGTHS];
    for j in first..LENGTHS {
        let a=means[j]-peak;let d=means[j]-second;
        let ja=logistic(20.0*a/(1.0+a.abs()));let jd=logistic(20.0*d/(1.0+d.abs()));
        let asc=if p[4]>-999.0 {let q=logistic(p[4]);q+(1.0-q)*(ex(-a*a/up)-amin)/(1.0-amin)}else{ex(-a*a/up)};
        let desc=if p[5]>-999.0 {1.0+(logistic(p[5])-1.0)*(ex(-d*d/down)-1.0)/(dmin-1.0)}else{ex(-d*d/down)};
        out[j]=asc*(1.0-ja)+ja*((1.0-jd)+desc*jd);
    }
    for j in 0..first {out[j]=(means[j]/means[first]).powi(2)*out[first];}
    out
}
pub struct Biology {
    pub annual: Vec<f64>, pub mean: Vec<f64>, pub sd: Vec<f64>, pub alk: Vec<f64>,
    pub length_selection: Vec<f64>, pub age_selection: Vec<f64>,
    pub selected_weight: Vec<f64>, pub fecundity: Vec<f64>, pub weight: Vec<f64>,
}
impl Biology {
    pub fn flattened(self) -> Vec<f64> {
        let mut out=self.annual;out.extend(self.mean);out.extend(self.sd);out.extend(self.alk);
        out.extend(self.length_selection);out.extend(self.age_selection);out.extend(self.selected_weight);
        out.extend(self.fecundity);out.extend(self.weight);out
    }
}
pub fn evaluate(mg: &[f64], sel: &[f64], dev: &[f64], numbers: &[f64]) -> Result<Biology, &'static str> {
    evaluate_cached(mg, sel, dev, numbers, None)
}
// The cache is local to one population evaluation at exactly the same
// parameters. Non-plus biology and length selection do not depend on numbers.
// Reverse scalars retain their tape links when reused; no derivative is frozen.
pub(crate) fn evaluate_cached(mg: &[f64], sel: &[f64], dev: &[f64], numbers: &[f64], cached: Option<&Biology>) -> Result<Biology, &'static str> {
    if mg.len()!=19||sel.len()!=16||dev.len()!=YEARS*3||numbers.len()!=YEARS*AGES||mg.iter().chain(sel).chain(dev).chain(numbers).any(|x|!x.is_finite())||numbers.iter().any(|x|*x<0.0)||mg[13]!=1.0||mg[14]!=0.5||mg[16]!=0.0||mg[18]!=0.0||sel[15]!=0.0||mg[1]<=1.0||mg[1]>=20.0||mg[2]<=mg[1]||mg[3]<=0.0||mg[3]>=1.0||mg[4]<=0.0||mg[5]<=0.0||mg[6]<=0.0||mg[7]<=0.0||mg[8]<=0.0||mg[15]<0.0||mg[17]<0.0||sel[4]< -999.0||sel[5]< -999.0||sel[10]< -999.0||sel[11]< -999.0 {return Err("cod biology parameters")}
    let lower=(0..LENGTHS).map(|j|if j==0 {0.001} else {j as f64-0.5}).collect::<Vec<_>>();
    let length=(0..LENGTHS).map(|j|if j==0 {0.2505} else {j as f64}).collect::<Vec<_>>();
    let wt=length.iter().map(|l|mg[7]*l.powf(mg[8])).collect::<Vec<_>>();
    let fec=length.iter().zip(&wt).map(|(l,w)|logistic(-mg[10]*(l-mg[9]))*w*(mg[11]+mg[12]*w)).collect::<Vec<_>>();
    let mut out=Biology{annual:vec![0.0;YEARS*4],mean:vec![0.0;YEARS*AGES*2],sd:vec![0.0;YEARS*AGES*2],alk:vec![0.0;YEARS*AGES*2*LENGTHS],length_selection:vec![0.0;YEARS*2*LENGTHS],age_selection:vec![0.0;YEARS*2*AGES],selected_weight:vec![0.0;YEARS*2*AGES],fecundity:vec![0.0;YEARS*AGES],weight:vec![0.0;YEARS*AGES]};
    let mut current=(0..AGES).map(|a|if a as f64>1.5 {curve(a as f64,mg[1],mg[2],mg[3],mg[4])}else{mg[1]}).collect::<Vec<_>>();
    let raw=current[14];let weights=(0..AGES).map(|a|ex(-0.2*a as f64)).collect::<Vec<_>>();
    current[14]=(0..AGES).map(|a|weights[a]*(raw+a as f64/14.0*(mg[2]-raw))).sum::<f64>()/weights.iter().sum::<f64>();
    let mut birth=vec![mg[1];YEARS];let mut frozen=vec![0.0;AGES*2];
    for y in 0..YEARS {
        let calendar=1977+y;
        let update=calendar>=2000;
        let lmin=if update {bounded(mg[1],1.0,20.0,dev[y*3]*mg[15])}else{mg[1]};
        let k=if update {bounded(mg[3],0.0,1.0,dev[y*3+1]*mg[17])}else{mg[3]};
        birth[y]=lmin;
        out.annual[y*4..y*4+4].copy_from_slice(&[lmin,mg[2],k,mg[4]]);
        let mut next=current.clone();
        if update {
            for a in 0..AGES {
                let proposed=if a<=1 { // last subseason still in the linear phase
                    let cohort=if y>=a {birth[y-a]}else{mg[1]};0.001+((a as f64+0.5)/1.5)*(cohort-0.001)
                }else if a==2 {curve((a+1)as f64,lmin,mg[2],k,mg[4])}
                else{increment(current[a],1.0,mg[2],k,mg[4])};
                if a<14 {next[a+1]=no_shrink(current[a],proposed);}
                else {
                    // SS3 guards the incoming age-13 size against current age-14
                    // before averaging with growth of fish already in 14+.
                    next[14]=no_shrink(current[14],next[14]);
                    let diff=proposed-current[13];let j=logistic(-200.0*diff/(1.0+diff.abs()));
                    let old=current[14]*j+proposed*(1.0-j);
                    let entering=numbers[y*AGES+13]+1e-9;let resident=numbers[y*AGES+14]+1e-9;
                    next[14]=(entering*next[14]+resident*old)/(entering+resident);
                }
            }
        }
        let mut keys=vec![vec![vec![0.0;LENGTHS];AGES];2];
        for t in 0..2 {for a in 0..AGES {
            if let Some(cache) = cached {
                if a + 1 < AGES {
                    let at=y*AGES*2+t*AGES+a;
                    out.mean[at]=cache.mean[at];out.sd[at]=cache.sd[at];
                    keys[t][a].copy_from_slice(&cache.alk[at*LENGTHS..(at+1)*LENGTHS]);
                    out.alk[at*LENGTHS..(at+1)*LENGTHS].copy_from_slice(&keys[t][a]);
                    if t==0 {out.weight[y*AGES+a]=cache.weight[y*AGES+a];out.fecundity[y*AGES+a]=cache.fecundity[y*AGES+a];}
                    continue;
                }
            }
            let age=a as f64+t as f64*0.5;
            let mu=if age<=1.5 {let cohort=if y>=a {birth[y-a]}else{mg[1]};0.001+(age/1.5)*(cohort-0.001)}
                else if a==2 {curve(age,lmin,mg[2],k,mg[4])}
                else if t==0 {current[a]}
                else {let grown=increment(current[a],0.5,mg[2],k,mg[4]);if update {no_shrink(current[a],grown)}else{grown}};
            if y==0 {frozen[t*AGES+a]=if age<1.5 {mg[5]}else if age>=14.0 {mg[6]}else{mg[5]+(mu-mg[1])*(mg[6]-mg[5])/(mg[2]-mg[1])};}
            let sd=frozen[t*AGES+a]*mu;
            let at=y*AGES*2+t*AGES+a;out.mean[at]=mu;out.sd[at]=sd;
            keys[t][a]=key(mu,sd,&lower);
            out.alk[at*LENGTHS..(at+1)*LENGTHS].copy_from_slice(&keys[t][a]);
            if t==0 {
                out.weight[y*AGES+a]=(0..LENGTHS).map(|b|keys[t][a][b]*wt[b]).sum();
                out.fecundity[y*AGES+a]=if a==0 {0.0}else{(0..LENGTHS).map(|b|keys[t][a][b]*fec[b]).sum()};
            }
        }}
        for f in 0..2 {
            let mut p=sel[f*6..f*6+6].to_vec();
            if f==0&&calendar<=1989 {p[0]=sel[12];p[2]=sel[13];}
            if f==1&&calendar>=1982 {p[2]+=dev[y*3+2]*sel[14];}
            let selected=if let Some(cache)=cached {
                cache.length_selection[(y*2+f)*LENGTHS..(y*2+f+1)*LENGTHS].to_vec()
            }else{selection(&p,&length)};
            out.length_selection[(y*2+f)*LENGTHS..(y*2+f+1)*LENGTHS].copy_from_slice(&selected);
            for a in 0..AGES {
                let at=(y*2+f)*AGES+a;
                if let Some(cache)=cached {
                    if a + 1 < AGES {
                        out.age_selection[at]=cache.age_selection[at];
                        out.selected_weight[at]=cache.selected_weight[at];
                        continue;
                    }
                }
                out.age_selection[at]=(0..LENGTHS).map(|b|keys[1][a][b]*selected[b]).sum();
                out.selected_weight[at]=(0..LENGTHS).map(|b|keys[1][a][b]*selected[b]*wt[b]).sum();
            }
        }
        if update {current=next;}
    }
    if out.mean.iter().chain(&out.sd).chain(&out.alk).chain(&out.age_selection).chain(&out.selected_weight).chain(&out.fecundity).any(|x|!x.is_finite()||*x<0.0){return Err("cod biology numerical result")}
    Ok(out)
}
/// # Safety
/// Exact fixed-size buffers: MG=19, selection=16, deviations=150,
/// numbers=750 and output=Biology::flattened length.
#[no_mangle]
pub unsafe extern "C" fn russt_cod_biology(mg:*const f64,sel:*const f64,dev:*const f64,numbers:*const f64,nout:*const i32,out:*mut f64,status:*mut i32){
    *status=1;let result=std::panic::catch_unwind(||{
        let result=evaluate(slice::from_raw_parts(mg,19),slice::from_raw_parts(sel,16),slice::from_raw_parts(dev,YEARS*3),slice::from_raw_parts(numbers,YEARS*AGES))?.flattened();
        if *nout<0||result.len()!=*nout as usize{return Err("output size")}
        slice::from_raw_parts_mut(out,result.len()).copy_from_slice(&result);Ok::<(),&str>(())
    });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
#[cfg(test)]mod tests{use super::*;
    #[test]fn richards_reduces_to_von_bert(){let x=curve(5.0,10.,100.,0.2,1.0);assert!((x-(100.0-90.0*(-0.2_f64*3.5).exp())).abs()<1e-12);}
    #[test]fn cached_biology_keeps_number_dependent_plus_size(){
        let mg=[0.3,10.0,100.0,0.2,1.0,0.2,0.06,1e-5,3.0,50.0,-0.2,1.0,0.0,1.0,0.5,0.3,0.0,0.08,0.0];
        let sel=[60.0,5.0,4.0,6.0,-999.0,5.0,20.0,5.0,3.0,6.0,-10.0,5.0,55.0,4.5,0.3,0.0];
        let dev=vec![0.1;150];let mut n=vec![0.0;YEARS*AGES];
        let cache=evaluate(&mg,&sel,&dev,&n).unwrap();
        for y in 23..YEARS{n[y*AGES+13]=10.0+y as f64;n[y*AGES+14]=1500.0-y as f64;}
        let expected=evaluate(&mg,&sel,&dev,&n).unwrap();
        let actual=evaluate_cached(&mg,&sel,&dev,&n,Some(&cache)).unwrap();
        assert!(actual.mean.iter().zip(&cache.mean).map(|(a,b)|(a-b).abs()).fold(0.0,f64::max)>1e-4);
        assert_eq!(actual.flattened(),expected.flattened());
    }
    #[test]fn cdf_and_mass(){assert!((cdf(0.0)-0.5).abs()<1e-8);let p=key(10.,2.,&[0.001,5.,10.,15.]);assert!((p.iter().sum::<f64>()-1.0).abs()<1e-14);assert!(p.iter().all(|v|*v>=0.0));}
}
/// # Safety
/// Exact n-state mean/SD vectors, b-1 upper cutpoints and n*b output values.
#[no_mangle]
pub unsafe extern "C" fn russt_normal_key(n:*const i32,b:*const i32,mean:*const f64,sd:*const f64,cuts:*const f64,out:*mut f64,status:*mut i32){
    *status=1;if *n<1||*b<2{return}let(n,b)=(*n as usize,*b as usize);
    let result=std::panic::catch_unwind(||{
        let mu=slice::from_raw_parts(mean,n);let sigma=slice::from_raw_parts(sd,n);let cut=slice::from_raw_parts(cuts,b-1);
        if mu.iter().chain(sigma).chain(cut).any(|v|!v.is_finite())||sigma.iter().any(|v|*v<=0.0)||cut.windows(2).any(|p|p[0]>=p[1]){return Err("normal key inputs")}
        let size=n.checked_mul(b).ok_or("dimensions")?;let mut result=vec![0.0;size];
        for i in 0..n {let mut previous=0.0;for j in 0..b-1{let value=cdf((cut[j]-mu[i])/sigma[i]);result[i*b+j]=value-previous;previous=value;}result[i*b+b-1]=1.0-previous;}
        if result.iter().any(|x|!x.is_finite()||*x<0.0){return Err("normal key result")}
        slice::from_raw_parts_mut(out,size).copy_from_slice(&result);Ok::<(),&str>(())
    });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
