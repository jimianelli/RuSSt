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
    let r0 = sr[0].exp();
    let r1 = (sr[0] + sr[3] + sr[5]).exp();
    let natural_mortality = vec![mg[0]; AGES];
    let zero_selectivity = vec![0.0; AGES];
    let virgin = equilibrium(r0, mg[0], 0.0, &zero_selectivity);
    let biases = (1963..=2026).map(|y| bias(y as f64, &cfg[1..6]) *
        cfg[if y < 1977 { 6 } else { 7 }]).collect::<Vec<_>>();
    let mut initial = vec![0.0; AGES];
    let mut adjusted = initial.clone();
    let mut state = initial.clone();
    let mut b0 = 0.0;
    let mut init_b = 0.0;
    let mut init_c = 0.0;
    let mut numbers = vec![0.0; YEARS * AGES];
    let mut mortality = numbers.clone();
    let mut dead = numbers.clone();
    let mut rates = vec![0.0; YEARS];
    let mut biomass = rates.clone();
    let mut spawn = rates.clone();
    let mut recruitment = rates.clone();

    let biology = cod_biology::annual_biology(mg, sel, dev, |year, biology| {
        if year == 0 {
            let selectivity = &biology.age_selection[..AGES];
            initial = equilibrium(r1, mg[0], cfg[0], selectivity);
            b0 = dot(&virgin, &biology.fecundity[..AGES]);
            init_b = dot(&initial, &biology.fecundity[..AGES]);
            init_c = (0..AGES).map(|a| {
                let z = mg[0] + cfg[0] * selectivity[a];
                initial[a] * cfg[0] * biology.selected_weight[a] * (-(-z).exp_m1()) / z
            }).sum::<f64>();
            adjusted = initial.clone();
            for age in 1..AGES {
                let j = 14 - age;
                adjusted[age] *= (rdev[j] - 0.5 * sr[2] * sr[2] * biases[j]).exp();
            }
            state = adjusted.clone();
        }
        let ages = year * AGES..(year + 1) * AGES;
        let spawning = dot(&state, &biology.fecundity[ages.clone()]);
        spawn[year] = spawning;
        let robust = spawning + 0.1;
        let expected = 4.0 * sr[1] * r0 * robust /
            (b0 * (1.0 - sr[1]) + (5.0 * sr[1] - 1.0) * robust);
        let recruits = expected *
            (sr[3] + rdev[14 + year] - 0.5 * sr[2] * sr[2] * biases[14 + year]).exp();
        state[0] = recruits;
        recruitment[year] = recruits;
        numbers[ages.clone()].copy_from_slice(&state);

        // The next plus-group mean uses January numbers, before mortality.
        let plus = [state[13], state[14]];
        let start = year * 2 * AGES;
        let (f, z, survivors, caught_numbers, caught_weight) = hybrid::solve(
            &state, &natural_mortality,
            &biology.selected_weight[start..start + AGES],
            &biology.age_selection[start..start + AGES],
            &catch[year..year + 1], 3.0, 5,
        )?;
        rates[year] = f[0];
        biomass[year] = caught_weight[0];
        mortality[ages.clone()].copy_from_slice(&z);
        dead[ages].copy_from_slice(&caught_numbers);
        state.fill(0.0);
        for age in 0..AGES {
            state[(age + 1).min(AGES - 1)] += survivors[age];
        }
        Ok(plus)
    })?;
    Ok(Population {
        diagnostic: vec![b0, r0, r1, init_b, init_c, 1.0, 0.0],
        numbers, z: mortality, dead, rates, catch: biomass, spawn,
        recruits: recruitment, virgin, initial, adjusted, bias: biases, biology,
    })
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
