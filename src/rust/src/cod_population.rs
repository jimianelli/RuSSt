//! Fixed-parameter Pacific cod population; no SS3 state or biology inputs.
use crate::cod_biology::{self, Biology, YEARS, AGES};
use crate::hybrid;
use std::slice;
fn bias(year: f64, cfg: &[f64]) -> f64 {
    if year<=cfg[0]||year>=cfg[3] {0.0}
    else if year<cfg[1] {(year-cfg[0])/(cfg[1]-cfg[0])*cfg[4]}
    else if year<=cfg[2] {cfg[4]}
    else {(cfg[3]-year)/(cfg[3]-cfg[2])*cfg[4]}
}
fn equilibrium(recruitment:f64,m:f64,f:f64,selection:&[f64])->Vec<f64>{
    let mut n=vec![0.0;AGES];n[0]=recruitment;
    for a in 1..AGES {n[a]=n[a-1]*(-m-f*selection[a-1]).exp();}
    n[AGES-1]/=1.0-(-m-f*selection[AGES-1]).exp();n
}
fn dot(a:&[f64],b:&[f64])->f64{a.iter().zip(b).map(|(x,y)|x*y).sum()}
pub struct Population {
    pub diagnostic:Vec<f64>, pub numbers:Vec<f64>, pub z:Vec<f64>,pub dead:Vec<f64>,
    pub rates:Vec<f64>,pub catch:Vec<f64>,pub spawn:Vec<f64>,pub recruits:Vec<f64>,
    pub virgin:Vec<f64>,pub initial:Vec<f64>,pub adjusted:Vec<f64>,pub bias:Vec<f64>,pub biology:Biology,
}
impl Population {pub fn flattened(self)->Vec<f64>{
    let mut x=self.diagnostic;x.extend(self.numbers);x.extend(self.z);x.extend(self.dead);x.extend(self.rates);x.extend(self.catch);x.extend(self.spawn);x.extend(self.recruits);x.extend(self.virgin);x.extend(self.initial);x.extend(self.adjusted);x.extend(self.bias);x.extend(self.biology.flattened());x
}}
pub fn evaluate(mg:&[f64],sel:&[f64],dev:&[f64],sr:&[f64],rdev:&[f64],catch:&[f64],cfg:&[f64])->Result<Population,&'static str>{
    if sr.len()!=6||rdev.len()!=64||catch.len()!=YEARS||cfg.len()!=8||mg[0]<=0.0||sr[1]<=0.2||sr[1]>1.0||sr[2]<=0.0||sr[4]!=0.0||sr.iter().chain(rdev).chain(catch).chain(cfg).any(|x|!x.is_finite())||catch.iter().any(|x|*x<0.0)||cfg[0]<0.0||cfg[1]>=cfg[2]||cfg[2]>cfg[3]||cfg[3]>=cfg[4]||cfg[5]<0.0||cfg[5]>1.0||cfg[6].fract()!=0.0||cfg[7].fract()!=0.0||cfg[6]<0.0||cfg[6]>1.0||cfg[7]<0.0||cfg[7]>1.0 {return Err("cod population controls")}
    let mut guess=vec![0.0;YEARS*AGES];let first=cod_biology::evaluate(mg,sel,dev,&guess)?;
    let zero_sel=vec![0.0;AGES];let r0=sr[0].exp();let r1=(sr[0]+sr[3]+sr[5]).exp();
    let virgin=equilibrium(r0,mg[0],0.0,&zero_sel);let initial=equilibrium(r1,mg[0],cfg[0],&first.age_selection[..AGES]);
    let b0=dot(&virgin,&first.fecundity[..AGES]);let init_b=dot(&initial,&first.fecundity[..AGES]);
    let init_c=(0..AGES).map(|a|{let z=mg[0]+cfg[0]*first.age_selection[a];initial[a]*cfg[0]*first.selected_weight[a]*(-(-z).exp_m1())/z}).sum::<f64>();
    let mut biases=(1963..=2026).map(|y|bias(y as f64,&cfg[1..6])*cfg[if y<1977{6}else{7}]).collect::<Vec<_>>();
    let mut adjusted=initial.clone();for a in 1..AGES{let j=14-a;adjusted[a]*=(rdev[j]-0.5*sr[2]*sr[2]*biases[j]).exp();}
    let mut result=None;
    for pass in 1..=51 {
        let biology=cod_biology::evaluate_cached(mg,sel,dev,&guess,Some(&first))?;
        let mut n=vec![0.0;YEARS*AGES];let mut zz=n.clone();let mut dead=n.clone();let mut rates=vec![0.0;YEARS];let mut biomass=rates.clone();let mut spawn=rates.clone();let mut recruitment=rates.clone();let mut state=adjusted.clone();
        for y in 0..YEARS {
            let b=dot(&state,&biology.fecundity[y*AGES..(y+1)*AGES]);spawn[y]=b;
            let robust=b+0.1;
            let expected=4.0*sr[1]*r0*robust/(b0*(1.0-sr[1])+(5.0*sr[1]-1.0)*robust);
            let rec=expected*(sr[3]+rdev[14+y]-0.5*sr[2]*sr[2]*biases[14+y]).exp();
            state[0]=rec;recruitment[y]=rec;n[y*AGES..(y+1)*AGES].copy_from_slice(&state);
            let start=y*2*AGES;
            let (f,z,survivors,c,caught)=hybrid::solve(&state,&vec![mg[0];AGES],&biology.selected_weight[start..start+AGES],&biology.age_selection[start..start+AGES],&catch[y..y+1],3.0,5)?;
            rates[y]=f[0];biomass[y]=caught[0];zz[y*AGES..(y+1)*AGES].copy_from_slice(&z);dead[y*AGES..(y+1)*AGES].copy_from_slice(&c);
            state.fill(0.0);for a in 0..AGES{state[(a+1).min(AGES-1)]+=survivors[a];}
        }
        let delta=n.iter().zip(&guess).map(|(a,b)|(a-b).abs()/a.abs().max(1.0)).fold(0.0,f64::max);
        if delta<1e-13 {result=Some(Population{diagnostic:vec![b0,r0,r1,init_b,init_c,pass as f64,delta],numbers:n,z:zz,dead,rates,catch:biomass,spawn,recruits:recruitment,virgin:virgin.clone(),initial:initial.clone(),adjusted:adjusted.clone(),bias:std::mem::take(&mut biases),biology});break;}
        guess=n;
    }
    result.ok_or("cod growth/population coupling did not settle")
}
/// # Safety
/// Exact MG19, selection16, growth dev150, SR6, recdev64, catches50,
/// controls8 and declared-length output buffers supplied by R.
#[no_mangle]
pub unsafe extern "C" fn russt_cod_population(mg:*const f64,sel:*const f64,dev:*const f64,sr:*const f64,recdev:*const f64,catch:*const f64,cfg:*const f64,nout:*const i32,out:*mut f64,status:*mut i32){
    *status=1;let result=std::panic::catch_unwind(||{
        let x=evaluate(slice::from_raw_parts(mg,19),slice::from_raw_parts(sel,16),slice::from_raw_parts(dev,150),slice::from_raw_parts(sr,6),slice::from_raw_parts(recdev,64),slice::from_raw_parts(catch,50),slice::from_raw_parts(cfg,8))?.flattened();
        if *nout<0||x.len()!=*nout as usize||x.iter().any(|v|!v.is_finite()){return Err("population output")}
        slice::from_raw_parts_mut(out,x.len()).copy_from_slice(&x);Ok::<(),&str>(())
    });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
