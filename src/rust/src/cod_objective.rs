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
        let mut weights=vec![0.0;24];
        for a in 0..AGES{let z=pop.z[y*AGES+a];let abundance=pop.numbers[y*AGES+a]*if f==0{-(-z).exp_m1()/z}else{(-z*0.5).exp()};
            for l in 0..LENGTHS{let lo=if l==0{0.001}else{l as f64-0.5};let bin=if lo<4.5{0}else{((lo-4.5)/5.0).floor()as usize}.min(23);
                weights[bin]+=abundance*b.alk[(y*2*AGES+AGES+a)*LENGTHS+l]*b.length_selection[(y*2+f)*LENGTHS+l];}
        }
        let(p,loss)=composition(&x[3..],weights,x[2]);lp.extend(p);ll.push(loss);comp[3]+=loss;
    }
    for i in 0..na{
        let x=&ages[i*19..i*19+19];let y=x[0]as usize;let f=x[1]as usize;let err=x[3]as usize;let lo=x[4]as usize;let hi=x[5]as usize;
        if y>=50||f>1||err>1||lo>hi||hi>=LENGTHS||x[2]<0.0||x[6..].iter().any(|v|*v<0.0){return Err("age row")}
        let mut weights=vec![0.0;13];
        for a in 0..AGES{let abundance=pop.numbers[y*AGES+a]*(-pop.z[y*AGES+a]*0.5).exp();
            let selected=(lo..=hi).map(|l|b.alk[(y*2*AGES+AGES+a)*LENGTHS+l]*b.length_selection[(y*2+f)*LENGTHS+l]).sum::<f64>();
            for j in 0..13{weights[j]+=abundance*selected*error[(err*AGES+a)*13+j];}
        }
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
