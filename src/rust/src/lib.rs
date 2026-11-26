//! Annual model and explicit, limited SS3 likelihood conventions.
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

// Conventions are explicit; synthetic defaults remain ordinary lognormal.
pub fn observation_term(obs: f64, pred: f64, sd: f64, mode: i32) -> Result<f64, &'static str> {
    if !obs.is_finite() || obs <= 0.0 || !pred.is_finite() || pred <= 0.0
        || !sd.is_finite() || sd <= 0.0 { return Err("invalid observation"); }
    let residual = match mode {
        0 | 2 => obs.ln() - pred.ln(),
        1 => (1.1*obs).ln() - (pred + 0.1*obs).ln(),
        _ => return Err("invalid convention"),
    };
    let value = 0.5 * (residual/sd).powi(2) + if mode == 2 { sd.ln() } else { 0.0 };
    if !value.is_finite() { return Err("objective overflow"); }
    Ok(value)
}

pub struct Objective { pub components: [f64;2], pub catch: Vec<f64>, pub index: Vec<f64> }
pub fn objective_terms(o: &Output, catch: &[f64], index: &[f64], sd: [f64;2], ss3: bool) -> Result<Objective, &'static str> {
    if catch.len() != o.catch.len() || index.len() != o.index.len() { return Err("invalid dimensions"); }
    let c = catch.iter().zip(&o.catch).map(|(v,p)| observation_term(*v,*p,sd[0],if ss3 {1} else {0})).collect::<Result<Vec<_>,_>>()?;
    let i = index.iter().zip(&o.index).map(|(v,p)| observation_term(*v,*p,sd[1],if ss3 {2} else {0})).collect::<Result<Vec<_>,_>>()?;
    let components = [c.iter().sum::<f64>(), i.iter().sum::<f64>()];
    if components.iter().any(|v| !v.is_finite()) { return Err("objective overflow"); }
    Ok(Objective { components, catch:c, index:i })
}
#[cfg(test)]
pub fn objective(o: &Output, catch: &[f64], index: &[f64], sd: [f64;2]) -> Result<[f64;2], &'static str> {
    Ok(objective_terms(o,catch,index,sd,false)?.components)
}

/// Positive, already-transformed composition bins; saturated-data offset included.
pub fn multinomial(obs: &[f64], pred: &[f64], n: f64) -> Result<f64, &'static str> {
    if obs.len()<2 || obs.len()!=pred.len() || !n.is_finite() || n<=0.0
        || obs.iter().chain(pred).any(|v| !v.is_finite() || *v<=0.0)
        || (obs.iter().sum::<f64>()-1.0).abs()>1e-8 || (pred.iter().sum::<f64>()-1.0).abs()>1e-8 {
        return Err("invalid positive composition");
    }
    let value = n * obs.iter().zip(pred).map(|(v,p)| v*(v.ln()-p.ln())).sum::<f64>();
    if !value.is_finite() { return Err("objective overflow"); }
    Ok(value)
}

/// # Safety
/// All vectors have n elements; out has n elements (one for multinomial).
/// R validates lengths and values; panic cannot cross the ABI.
#[no_mangle]
pub unsafe extern "C" fn russt_nll(n: *const i32, obs: *const f64, pred: *const f64,
    sd_or_n: *const f64, mode: *const i32, out: *mut f64, status: *mut i32) {
    *status=1;
    if *n<=0 {return;}
    let n=*n as usize;
    let result=std::panic::catch_unwind(|| {
        let obs=slice::from_raw_parts(obs,n); let pred=slice::from_raw_parts(pred,n);
        if *mode==3 { *out=multinomial(obs,pred,*sd_or_n)?; }
        else {
            for k in 0..n { *out.add(k)=observation_term(obs[k],pred[k],*sd_or_n.add(k),*mode)?; }
        }
        Ok::<(), &str>(())
    });
    *status=match result {Ok(Ok(()))=>0, Ok(Err(_))=>1, Err(_)=>2};
}

/// # Safety
/// Matrix is R column-major (reported age rows, true age columns); all input
/// and output lengths are validated by the R entry point before calling.
#[no_mangle]
pub unsafe extern "C" fn russt_age_comp(na:*const i32, nr:*const i32, nb:*const i32,
    counts:*const f64, error:*const f64, bins:*const i32, obs:*const f64,
    settings:*const f64, key_out:*mut f64, obs_out:*mut f64, pred_out:*mut f64, terms:*mut f64,
    totals:*mut f64, status:*mut i32) {
    *status=1;
    if *na<1 || *nr<2 || *nb<2 {return;}
    let (a,r,b)=(*na as usize,*nr as usize,*nb as usize);
    let result=std::panic::catch_unwind(|| {
        let counts=slice::from_raw_parts(counts,a);
        let error=slice::from_raw_parts(error,r*a);
        let bins=slice::from_raw_parts(bins,b);
        let obs=slice::from_raw_parts(obs,b);
        let config=slice::from_raw_parts(settings,5);
        let (add,n,mult,min_n,lambda)=(config[0],config[1],config[2],config[3],config[4]);
        if config.iter().any(|v| !v.is_finite()) || add<0.0 || n<=0.0 || mult<=0.0 || min_n<0.0 || lambda<=0.0
            || counts.iter().any(|v| !v.is_finite() || *v<0.0) || counts.iter().sum::<f64>()<=0.0
            || obs.iter().any(|v| !v.is_finite() || *v<=0.0)
            || bins.iter().any(|v| *v<0 || *v as usize>=r) || bins.windows(2).any(|w|w[1]<=w[0])
            || error.iter().any(|v| !v.is_finite() || *v<0.0) {return Err("invalid age inputs");}
        for column in error.chunks(r) {
            if (column.iter().sum::<f64>()-1.0).abs()>1e-8 {return Err("matrix columns must sum to one");}
        }
        let mut key=vec![0.0;b*a];
        for reported in 0..r {
            let group=bins.iter().rposition(|v|*v as usize<=reported).unwrap_or(0);
            for true_age in 0..a {key[group+b*true_age]+=error[reported+r*true_age];}
        }
        let mut pred=vec![0.0;b];
        for group in 0..b {pred[group]=(0..a).map(|k|key[group+b*k]*counts[k]).sum::<f64>();}
        slice::from_raw_parts_mut(key_out,b*a).copy_from_slice(&key);
        let sum=pred.iter().sum::<f64>()+1e-15;
        for value in &mut pred {*value=*value/sum+add;}
        let sum=pred.iter().sum::<f64>()+1e-15;
        for value in &mut pred {*value/=sum;}
        let sum=obs.iter().sum::<f64>();
        let mut observed=obs.iter().map(|v|v/sum+add).collect::<Vec<_>>();
        let sum=observed.iter().sum::<f64>();
        for value in &mut observed {*value/=sum;}
        let effective=(n*mult).max(min_n);
        let value=multinomial(&observed,&pred,effective)?;
        if !(value*lambda).is_finite() {return Err("age objective overflow");}
        slice::from_raw_parts_mut(obs_out,b).copy_from_slice(&observed);
        slice::from_raw_parts_mut(pred_out,b).copy_from_slice(&pred);
        for k in 0..b {*terms.add(k)=effective*observed[k]*(observed[k].ln()-pred[k].ln());}
        *totals=effective; *totals.add(1)=value; *totals.add(2)=lambda*value;
        Ok::<(), &str>(())
    });
    *status=match result {Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}

/// # Safety
/// All observation vectors contain n elements, sd has two, output has two.
/// Predictions are produced by the validated annual-model entry point.
#[no_mangle]
pub unsafe extern "C" fn russt_gradient(n:*const i32, catch:*const f64, index:*const f64,
    obs_c:*const f64, obs_i:*const f64, sd:*const f64, q_epsilon:*const f64,
    ss3:*const i32, gradient:*mut f64, status:*mut i32) {
    *status=1;
    if *n<1 || ![0,1].contains(&*ss3) {return;}
    let result=std::panic::catch_unwind(|| {
        let mut g=[0.0;2];
        if !(*q_epsilon).is_finite() || *q_epsilon<0.0 {return Err("invalid gradient epsilon");}
        for k in 0..*n as usize {
            let (c,i,o_c,o_i)=(*catch.add(k),*index.add(k),*obs_c.add(k),*obs_i.add(k));
            observation_term(o_c,c,*sd,if *ss3==1 {1} else {0})?;
            observation_term(o_i,i,*sd.add(1),if *ss3==1 {2} else {0})?;
            let (residual, elasticity)=if *ss3==1 {
                ((1.1*o_c).ln()-(c+0.1*o_c).ln(), c/(c+0.1*o_c))
            } else {(o_c.ln()-c.ln(),1.0)};
            let c_score=-(residual / *sd) / *sd * elasticity;
            let i_score=-((o_i.ln()-i.ln()) / *sd.add(1)) / *sd.add(1);
            g[0]+=c_score+i_score*(1.0-*q_epsilon/i);
            g[1]+=i_score;
        }
        if g.iter().any(|v|!v.is_finite()) {return Err("gradient overflow");}
        slice::from_raw_parts_mut(gradient,2).copy_from_slice(&g);
        Ok::<(), &str>(())
    });
    *status=match result {Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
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
    sd: *const f64, likelihood_mode: *const i32, numbers: *mut f64, ca: *mut f64, catch: *mut f64,
    index: *mut f64, spawning: *mut f64, nll: *mut f64, end_numbers: *mut f64, fishing: *mut f64, total: *mut f64,
    catch_nll: *mut f64, index_nll: *mut f64, status: *mut i32,
) {
    *status = 1;
    if *years <= 0 || *ages < 2 || ![0,1].contains(&*likelihood_mode) { return; }
    let y = *years as usize;
    let a = *ages as usize;
    let result = std::panic::catch_unwind(|| {
        let x = Input { m: *m, recruitment: *r, q: *q, timing: *timing, index_epsilon: *index_epsilon,
            f: slice::from_raw_parts(f,y), weight: slice::from_raw_parts(w,a),
            maturity: slice::from_raw_parts(mat,a), selectivity: slice::from_raw_parts(sel,a) };
        let o = simulate(&x)?;
        let likelihood = objective_terms(&o, slice::from_raw_parts(obs_c,y), slice::from_raw_parts(obs_i,y), [*sd,*sd.add(1)],*likelihood_mode==1)?;
        slice::from_raw_parts_mut(numbers,(y+1)*a).copy_from_slice(&o.numbers);
        slice::from_raw_parts_mut(ca,y*a).copy_from_slice(&o.catch_age);
        slice::from_raw_parts_mut(catch,y).copy_from_slice(&o.catch);
        slice::from_raw_parts_mut(index,y).copy_from_slice(&o.index);
        slice::from_raw_parts_mut(spawning,y).copy_from_slice(&o.spawning);
        slice::from_raw_parts_mut(end_numbers,y*a).copy_from_slice(&o.end_numbers);
        slice::from_raw_parts_mut(fishing,y*a).copy_from_slice(&o.fishing_mortality);
        slice::from_raw_parts_mut(total,y*a).copy_from_slice(&o.total_mortality);
        slice::from_raw_parts_mut(nll,2).copy_from_slice(&likelihood.components);
        slice::from_raw_parts_mut(catch_nll,y).copy_from_slice(&likelihood.catch);
        slice::from_raw_parts_mut(index_nll,y).copy_from_slice(&likelihood.index);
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
    fn likelihood_hand_checks() {
        assert!((observation_term(100.0,80.0,0.2,1).unwrap()-0.5033591002157931).abs()<1e-13);
        assert!((multinomial(&[0.6,0.4],&[0.5,0.5],100.0).unwrap()-2.0135513550688864).abs()<1e-12);
        assert!(multinomial(&[0.0,1.0],&[0.5,0.5],100.0).is_err());
    }
    #[test]
    fn invalid_inputs() {
        let x = Input { m:f64::NAN, recruitment:100.0, q:0.5, timing:0.0, index_epsilon:0.0,
            f:&[0.3], weight:&[1.0;2], maturity:&[1.0;2], selectivity:&[1.0;2] };
        assert!(simulate(&x).is_err());
    }
}
