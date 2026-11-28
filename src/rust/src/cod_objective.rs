//! Complete fixed-parameter historical objective for the supported cod case.
//! Uses only original observations/controls and parameter values.
use crate::cod_population;
use crate::cod_biology::{AGES,LENGTHS};
use std::slice;
fn softened(observed:f64,predicted:f64,sd:f64)->f64{0.5*((1.1*observed).ln()-(predicted+0.1*observed).ln()).powi(2)/(sd*sd)}
fn composition(raw:&[f64],mut pred:Vec<f64>,n:f64)->(Vec<f64>,f64){
    let sum=pred.iter().sum::<f64>();let os=raw.iter().sum::<f64>();let normal=1.0+1e-6*raw.len()as f64;let mut loss=0.0;
    for j in 0..pred.len(){pred[j]=(pred[j]/sum+1e-6)/normal;let obs=(raw[j]/os+1e-6)/normal;loss+=n.max(1.0)*obs*(obs/pred[j]).ln();}
    (pred,loss)
}
// The first observed length bin includes fine bins below its nominal lower
// edge. The remaining bins have five fine cells, except the last, which has one.
fn length_bin_range(bin: usize) -> std::ops::Range<usize> {
    let start = if bin == 0 { 0 } else { 5 * (bin + 1) };
    start..(5 * (bin + 2)).min(LENGTHS)
}

fn project_length(abundance: &[f64], alk: &[f64], selection: &[f64]) -> Vec<f64> {
    (0..24).map(|bin| {
        let mut weight = 0.0;
        for (age, amount) in abundance.iter().enumerate() {
            for length in length_bin_range(bin) {
                weight += amount * alk[age * LENGTHS + length] * selection[length];
            }
        }
        weight
    }).collect()
}

fn selected_at_age(alk: &[f64], selection: &[f64]) -> f64 {
    alk.iter().zip(selection).map(|(key, selected)| key * selected).sum()
}

fn project_age(selected_abundance: &[f64], error: &[f64]) -> Vec<f64> {
    (0..13).map(|bin| {
        selected_abundance.iter().zip(error[bin..].iter().step_by(13))
            .map(|(amount, probability)| amount * probability).sum()
    }).collect()
}

struct Reader<'a>{x:&'a[f64],k:usize}
impl<'a> Reader<'a>{fn take(&mut self,n:usize)->Result<&'a[f64],&'static str>{let end=self.k.checked_add(n).ok_or("packet dimensions")?;let v=self.x.get(self.k..end).ok_or("short packet")?;self.k=end;Ok(v)}fn count(&mut self)->Result<usize,&'static str>{let x=self.take(1)?[0];if !x.is_finite()||x<0.0||x>10000.0||x.fract()!=0.0{return Err("packet count")};Ok(x as usize)}}
pub fn evaluate(packet:&[f64],mg:&[f64],sel:&[f64],dev:&[f64],sr:&[f64],rd:&[f64],q:&[f64],cfg:&[f64])->Result<Vec<f64>,&'static str>{
    if packet.iter().any(|v|!v.is_finite())||q.len()!=2||q.iter().any(|v|!v.is_finite())||q[1]<0.0||cfg.len()!=9{return Err("objective input")}
    let mut r=Reader{x:packet,k:0};let ni=r.count()?;let nl=r.count()?;let na=r.count()?;
    let catches=r.take(50)?;let catchsd=r.take(50)?;let eq=r.take(2)?;
    let indices=r.take(ni*3)?;let lengths=r.take(nl*27)?;let ages=r.take(na*19)?;let error=r.take(2*15*13)?;let soft=r.take(16*3)?;
    if r.k!=packet.len()||catchsd.iter().chain(eq).any(|v|*v<=0.0){return Err("objective packet")}
    let pop=cod_population::evaluate(mg,sel,dev,sr,rd,catches,&cfg[..8])?;
    let b=&pop.biology;let mut comp=vec![0.0;12];let mut index=Vec::new();let mut lp=Vec::new();let mut ap=Vec::new();let mut ll=Vec::new();let mut al=Vec::new();let mut cl=Vec::new();
    for y in 0..50{let loss=softened(catches[y],pop.catch[y],catchsd[y]);cl.push(loss);comp[0]+=loss;}
    comp[1]=softened(eq[0],pop.diagnostic[4],eq[1]);
    for i in 0..ni{
        let x=&indices[i*3..i*3+3];let y=x[0]as usize;if x[0].fract()!=0.0||y>=50||x[1]<=0.0||x[2]<=0.0{return Err("index row")}
        let selected=(0..AGES).map(|a|pop.numbers[y*AGES+a]*(-pop.z[y*AGES+a]*0.5).exp()*b.age_selection[(y*2+1)*AGES+a]).sum::<f64>()+1e-6;
        let pred=q[0].exp()*selected;let sd=x[2]+q[1];index.push(pred);comp[2]+=0.5*((x[1].ln()-pred.ln())/sd).powi(2)+sd.ln();
    }
    for i in 0..nl{
        let x=&lengths[i*27..i*27+27];let y=x[0]as usize;let f=x[1]as usize;if y>=50||f>1||x[2]<0.0||x[3..].iter().any(|v|*v<0.0){return Err("length row")}
        let abundance = (0..AGES).map(|age| {
            let z = pop.z[y * AGES + age];
            let duration = if f == 0 { -(-z).exp_m1() / z } else { (-z * 0.5).exp() };
            pop.numbers[y * AGES + age] * duration
        }).collect::<Vec<_>>();
        let alk_start = (y * 2 * AGES + AGES) * LENGTHS;
        let selection_start = (y * 2 + f) * LENGTHS;
        let weights = project_length(
            &abundance,
            &b.alk[alk_start..alk_start + AGES * LENGTHS],
            &b.length_selection[selection_start..selection_start + LENGTHS],
        );
        let(p,loss)=composition(&x[3..],weights,x[2]);lp.extend(p);ll.push(loss);comp[3]+=loss;
    }
    for i in 0..na{
        let x=&ages[i*19..i*19+19];let y=x[0]as usize;let f=x[1]as usize;let err=x[3]as usize;let lo=x[4]as usize;let hi=x[5]as usize;
        if y>=50||f>1||err>1||lo>hi||hi>=LENGTHS||x[2]<0.0||x[6..].iter().any(|v|*v<0.0){return Err("age row")}
        let selection_start = (y * 2 + f) * LENGTHS;
        let selection = &b.length_selection[selection_start + lo..=selection_start + hi];
        let selected_abundance = (0..AGES).map(|age| {
            let abundance = pop.numbers[y * AGES + age] * (-pop.z[y * AGES + age] * 0.5).exp();
            let alk_start = (y * 2 * AGES + AGES + age) * LENGTHS;
            let selected = selected_at_age(&b.alk[alk_start + lo..=alk_start + hi], selection);
            abundance * selected
        }).collect::<Vec<_>>();
        let error_start = err * AGES * 13;
        let weights = project_age(
            &selected_abundance, &error[error_start..error_start + AGES * 13],
        );
        let(p,loss)=composition(&x[6..],weights,x[2]);ap.extend(p);al.push(loss);comp[4]+=loss;
    }
    comp[5]=rd.iter().map(|v|0.5*(v/sr[2]).powi(2)).sum::<f64>()+pop.bias.iter().sum::<f64>()*sr[2].ln();
    comp[6]=0.5*((sr[3]+sr[5])*(1.0/mg[0]-0.5)/sr[2]).powi(2);
    comp[7]=0.5*dev.iter().map(|v|v*v).sum::<f64>();
    if cfg[8]!=0.0{for j in 0..16{let lo=soft[j*3];let hi=soft[j*3+1];if soft[j*3+2]>0.0{comp[8]-=0.001*(4.0*(sel[j]-lo+0.0001)*(hi-sel[j]+0.0001)/(hi-lo).powi(2)).ln();}}}
    comp[11]=comp[..11].iter().sum();let mut out=comp;out.extend(index);out.extend(lp);out.extend(ap);out.extend(ll);out.extend(al);out.extend(cl);
    if out.iter().any(|x|!x.is_finite()){return Err("nonfinite objective")};Ok(out)
}
/// # Safety
/// Exact packet, parameter, control and output buffer lengths supplied by R.
#[no_mangle]
pub unsafe extern "C" fn russt_cod_objective(n:*const i32,data:*const f64,mg:*const f64,sel:*const f64,dev:*const f64,sr:*const f64,rd:*const f64,q:*const f64,cfg:*const f64,nout:*const i32,out:*mut f64,status:*mut i32){
    *status=1;if *n<3||*nout<12{return}let result=std::panic::catch_unwind(||{
        let x=evaluate(slice::from_raw_parts(data,*n as usize),slice::from_raw_parts(mg,19),slice::from_raw_parts(sel,16),slice::from_raw_parts(dev,150),slice::from_raw_parts(sr,6),slice::from_raw_parts(rd,64),slice::from_raw_parts(q,2),slice::from_raw_parts(cfg,9))?;
        if x.len()!=*nout as usize{return Err("objective output length")};slice::from_raw_parts_mut(out,x.len()).copy_from_slice(&x);Ok::<(),&str>(())
    });*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn length_projection_matches_legacy_bin_edges_and_summation_order() {
        let abundance = [8.1, 12.3, 0.9];
        let alk: Vec<_> = (0..abundance.len() * LENGTHS)
            .map(|j| ((j * 19 + 7) % 47) as f64 / 47.0).collect();
        let selection: Vec<_> = (0..LENGTHS).map(|j| (j + 1) as f64 / LENGTHS as f64).collect();
        let mut expected: [f64; 24] = [0.0; 24];
        for (age, amount) in abundance.iter().enumerate() {
            for length in 0..LENGTHS {
                let lower_edge = if length == 0 { 0.001 } else { length as f64 - 0.5 };
                let bin = if lower_edge < 4.5 {
                    0
                } else {
                    (((lower_edge - 4.5) / 5.0).floor() as usize).min(23)
                };
                expected[bin] += amount * alk[age * LENGTHS + length] * selection[length];
            }
        }
        let actual = project_length(&abundance, &alk, &selection);
        assert_eq!(actual.len(), expected.len());
        assert!(actual.iter().zip(expected).all(|(a, b)| a.to_bits() == b.to_bits()));
    }
}
