//! Independent annual model; no upstream SS3 source has been translated yet.
use std::slice;

pub struct Input<'a> {
    pub m: f64,
    pub recruitment: f64,
    pub q: f64,
    pub timing: f64,
    pub index_epsilon: f64,
    pub f: &'a [f64],
    pub weight: &'a [f64],
    pub maturity: &'a [f64],
    pub selectivity: &'a [f64],
}
pub struct Output {
    pub numbers: Vec<f64>, // year-major, including next-year population
    pub catch_age: Vec<f64>,
    pub end_numbers: Vec<f64>, // survivors before ageing/recruitment
    pub fishing_mortality: Vec<f64>,
    pub total_mortality: Vec<f64>,
    pub catch: Vec<f64>,
    pub index: Vec<f64>,
    pub spawning: Vec<f64>,
}

pub fn simulate(x: &Input<'_>) -> Result<Output, &'static str> {
    let a = x.weight.len();
    let y = x.f.len();
    if a < 2 || y == 0 || x.maturity.len() != a || x.selectivity.len() != a {
        return Err("invalid dimensions");
    }
    if !x.m.is_finite() || x.m <= 0.0 || !x.recruitment.is_finite()
        || x.recruitment <= 0.0 || !x.q.is_finite() || x.q <= 0.0
        || !x.index_epsilon.is_finite() || x.index_epsilon < 0.0
        || !x.timing.is_finite() || !(0.0..=1.0).contains(&x.timing)
        || x.f.iter().any(|v| !v.is_finite() || *v < 0.0)
        || x.weight.iter().any(|v| !v.is_finite() || *v <= 0.0)
        || x.maturity.iter().chain(x.selectivity).any(|v| !v.is_finite() || !(0.0..=1.0).contains(v)) {
        return Err("invalid model values");
    }
    let mut o = Output { numbers: vec![0.0; (y + 1) * a], catch_age: vec![0.0; y*a],
        end_numbers: vec![0.0; y*a], fishing_mortality: vec![0.0; y*a],
        total_mortality: vec![0.0; y*a], catch: vec![0.0; y], index: vec![0.0; y], spawning: vec![0.0; y] };
    // Unfished equilibrium with constant recruitment; oldest age accumulates survivors.
    for age in 0..a {
        o.numbers[age] = x.recruitment * (-x.m * age as f64).exp();
    }
    o.numbers[a-1] /= -(-x.m).exp_m1();
    for year in 0..y {
        o.numbers[(year+1)*a] = x.recruitment;
        for age in 0..a {
            let n = o.numbers[year*a+age];
            let fa = x.f[year] * x.selectivity[age];
            let z = x.m + fa;
            o.fishing_mortality[year*a+age] = fa;
            o.total_mortality[year*a+age] = z;
            o.end_numbers[year*a+age] = n * (-z).exp();
            let c = n * fa / z * -(-z).exp_m1();
            o.catch_age[year*a+age] = c;
            o.catch[year] += c * x.weight[age];
            let timed = n * (-x.timing * z).exp() * x.weight[age];
            o.index[year] += x.q * timed * x.selectivity[age];
            o.spawning[year] += timed * x.maturity[age];
            let next_age = (age+1).min(a-1);
            o.numbers[(year+1)*a+next_age] += o.end_numbers[year*a+age];
        }
        o.index[year] += x.q * x.index_epsilon;
    }
    if o.numbers.iter().chain(&o.catch).chain(&o.index).chain(&o.spawning)
        .any(|v| !v.is_finite()) { return Err("numerical overflow"); }
    Ok(o)
}

// Lognormal likelihood, observation SD in log space; all parameter-independent
// constants omitted. Observations target the median, with no bias correction.
pub fn objective(o: &Output, catch: &[f64], index: &[f64], sd: [f64;2]) -> Result<[f64;2], &'static str> {
    if catch.len() != o.catch.len() || index.len() != o.index.len()
        || sd.iter().any(|v| !v.is_finite() || *v <= 0.0) { return Err("invalid likelihood dimensions or SD"); }
    let mut out = [0.0;2];
    for (k, (obs, pred)) in [(catch, &o.catch), (index, &o.index)].iter().enumerate() {
        for (v,p) in obs.iter().zip(pred.iter()) {
            if !v.is_finite() || *v <= 0.0 || *p <= 0.0 { return Err("nonpositive likelihood value"); }
            out[k] += 0.5 * ((v.ln()-p.ln())/sd[k]).powi(2);
        }
    }
    if out.iter().any(|v| !v.is_finite()) { return Err("objective overflow"); }
    Ok(out)
}

/// # Safety
/// Called only via the registered R wrapper. All pointers must be non-null,
/// non-overlapping and hold the declared number of elements. Dimensions and
/// input lengths are checked by R before entering the ABI. Status 1 = model
/// error, 2 = caught Rust panic. No panic unwinds through R.
#[no_mangle]
pub unsafe extern "C" fn russt_run(
    years: *const i32, ages: *const i32, m: *const f64, r: *const f64,
    q: *const f64, timing: *const f64, index_epsilon: *const f64, f: *const f64, w: *const f64,
    mat: *const f64, sel: *const f64, obs_c: *const f64, obs_i: *const f64,
    sd: *const f64, numbers: *mut f64, ca: *mut f64, catch: *mut f64,
    index: *mut f64, spawning: *mut f64, nll: *mut f64, end_numbers: *mut f64, fishing: *mut f64, total: *mut f64,
    status: *mut i32,
) {
    *status = 1;
    if *years <= 0 || *ages < 2 { return; }
    let y = *years as usize;
    let a = *ages as usize;
    let result = std::panic::catch_unwind(|| {
        let x = Input { m: *m, recruitment: *r, q: *q, timing: *timing, index_epsilon: *index_epsilon,
            f: slice::from_raw_parts(f,y), weight: slice::from_raw_parts(w,a),
            maturity: slice::from_raw_parts(mat,a), selectivity: slice::from_raw_parts(sel,a) };
        let o = simulate(&x)?;
        let likelihood = objective(&o, slice::from_raw_parts(obs_c,y), slice::from_raw_parts(obs_i,y), [*sd,*sd.add(1)])?;
        slice::from_raw_parts_mut(numbers,(y+1)*a).copy_from_slice(&o.numbers);
        slice::from_raw_parts_mut(ca,y*a).copy_from_slice(&o.catch_age);
        slice::from_raw_parts_mut(catch,y).copy_from_slice(&o.catch);
        slice::from_raw_parts_mut(index,y).copy_from_slice(&o.index);
        slice::from_raw_parts_mut(spawning,y).copy_from_slice(&o.spawning);
        slice::from_raw_parts_mut(end_numbers,y*a).copy_from_slice(&o.end_numbers);
        slice::from_raw_parts_mut(fishing,y*a).copy_from_slice(&o.fishing_mortality);
        slice::from_raw_parts_mut(total,y*a).copy_from_slice(&o.total_mortality);
        slice::from_raw_parts_mut(nll,2).copy_from_slice(&likelihood);
        Ok::<(), &str>(())
    });
    *status = match result { Ok(Ok(())) => 0, Ok(Err(_)) => 1, Err(_) => 2 };
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn equilibrium_and_zero_fishing() {
        let x = Input { m:0.2, recruitment:1000.0, q:0.5, timing:0.5, index_epsilon:0.0,
            f:&[0.0;4], weight:&[1.0;3], maturity:&[1.0;3], selectivity:&[1.0;3] };
        let o = simulate(&x).unwrap();
        assert_eq!(o.catch, vec![0.0;4]);
        for row in o.numbers.chunks(3) { for (v,expected) in row.iter().zip(&o.numbers[..3]) { assert!((v-expected).abs()<1e-10); } }
    }
    #[test]
    fn baranov_and_survivor_balance() {
        let x = Input { m:0.2, recruitment:100.0, q:0.5, timing:0.0, index_epsilon:0.0,
            f:&[0.3], weight:&[1.0;2], maturity:&[1.0;2], selectivity:&[1.0;2] };
        let o = simulate(&x).unwrap();
        for age in 0..2 {
            let n = o.numbers[age];
            assert!((o.catch_age[age]-n*0.3/0.5*(1.0-(-0.5_f64).exp())).abs()<1e-12);
        }
        let expected = (o.numbers[0]+o.numbers[1])*(-0.5_f64).exp();
        assert!((o.numbers[3]-expected).abs()<1e-12);
        assert_eq!(objective(&o,&o.catch,&o.index,[0.1,0.2]).unwrap(),[0.0,0.0]);
    }
    #[test]
    fn invalid_inputs() {
        let x = Input { m:f64::NAN, recruitment:100.0, q:0.5, timing:0.0, index_epsilon:0.0,
            f:&[0.3], weight:&[1.0;2], maturity:&[1.0;2], selectivity:&[1.0;2] };
        assert!(simulate(&x).is_err());
    }
}
