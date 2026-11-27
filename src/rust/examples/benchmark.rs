//! Local fixed-input timing harness, not an SS3/ADMB kernel comparison.
use russt_core::{Input, RecruitmentDeviations, simulate, objective_terms, recruitment_gradient};
use std::{hint::black_box, time::Instant};
fn main() {
    let path=std::env::args().nth(1).expect("input path");
    let text=std::fs::read_to_string(path).expect("read input");
    let v:Vec<Vec<f64>>=text.lines().map(|line|line.split_whitespace().map(|s|s.parse().expect("number")).collect()).collect();
    assert_eq!(v.len(),10);
    assert_eq!(v[0].len(),8);
    assert_eq!(v[9].len(),2);
    let c=&v[0];
    let x=Input {m:c[0],recruitment:c[1],q:c[2],timing:c[3],index_epsilon:c[4],
        sr_mode:1,survey:None,steepness:c[5],spawning_epsilon:c[6],
        f:&v[1],weight:&v[2],maturity:&v[3],selectivity:&v[4],
        deviations:Some(RecruitmentDeviations {deviations:&v[7],bias:&v[8],sigma:c[7]})};
    let evaluate=|| {
        let o=simulate(black_box(&x)).expect("model");
        let nll=objective_terms(&o,&v[5],&v[6],[v[9][0],v[9][1]],true).expect("objective");
        let value=nll.components.iter().sum::<f64>()+o.recruitment_nll;
        black_box((o,value))
    };
    let (_,expected)=evaluate();
    eprintln!("objective,{expected:.17}");
    let (o,_)=evaluate();
    let gradient=recruitment_gradient(&x,&o,&v[5],&v[6],[v[9][0],v[9][1]],true).unwrap();
    eprintln!("gradient0,{:.17}",gradient[0]);
    println!("task,batch,iterations,seconds,seconds_per_call");
    for mode in 0..2 {
        for batch in 1..=5 {
            let n=1000;
            let start=Instant::now();
            for _ in 0..n {
                let (o,value)=evaluate();
                assert!((value-expected).abs()<1e-10);
                if mode==1 {
                    black_box(recruitment_gradient(&x,&o,&v[5],&v[6],[v[9][0],v[9][1]],true).unwrap());
                }
            }
            let elapsed=start.elapsed().as_secs_f64();
            println!("rust_core_{},{batch},{n},{elapsed:.9},{:.12}",if mode==0 {"evaluation"}else{"evaluation_and_gradient"},elapsed/n as f64);
        }
    }
}
