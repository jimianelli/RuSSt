//! Small reverse-mode scalar engine. Original RuSSt implementation of the
//! chain rule; no code or dependency is imported from neighboring projects.
use std::cell::RefCell;
use std::iter::Sum;
use std::ops::{Add,Sub,Mul,Div,Neg,AddAssign,SubAssign,MulAssign,DivAssign};
const NONE: usize = usize::MAX;
const PROJECTION: usize = usize::MAX - 1;

#[derive(Clone, Copy)]
struct Edge {
    parent: usize,
    weight: f64,
}

#[derive(Clone, Copy)]
struct Node {
    edges: [Edge; 2],
}

struct Tape {
    nodes: Vec<Node>,
    projection_edges: Vec<Edge>,
    projection_spans: Vec<std::ops::Range<usize>>,
}

impl Tape {
    const fn new() -> Self {
        Self {
            nodes: Vec::new(),
            projection_edges: Vec::new(),
            projection_spans: Vec::new(),
        }
    }

    fn push(&mut self, value: f64, edges: [Edge; 2]) -> Reverse {
        let index = self.nodes.len();
        self.nodes.push(Node { edges });
        Reverse { value, index }
    }

    #[inline]
    fn push_partial(&mut self, parent: Reverse, weight: f64) {
        if parent.index != NONE && weight != 0.0 {
            self.projection_edges.push(Edge { parent: parent.index, weight });
        }
    }

    fn finish_projection(&mut self, value: f64, begin: usize) -> Reverse {
        let end = self.projection_edges.len();
        if begin == end {
            return Reverse::constant(value);
        }
        // The first edge tags a variable-arity node. The second stores its
        // span index, keeping ordinary unary and binary nodes the same size.
        let span = self.projection_spans.len();
        self.projection_spans.push(begin..end);
        self.push(value, [
            Edge { parent: PROJECTION, weight: 0.0 },
            Edge { parent: span, weight: 0.0 },
        ])
    }
}

thread_local! {
    static TAPE: RefCell<Tape> = const { RefCell::new(Tape::new()) };
}

#[derive(Clone, Copy, Debug)]
pub struct Reverse {
    pub value: f64,
    index: usize,
}

impl Reverse {
    pub fn constant(value: f64) -> Self {
        Self { value, index: NONE }
    }

    pub fn input(value: f64) -> Self {
        TAPE.with(|store| {
            store.borrow_mut().push(value, [Edge { parent: NONE, weight: 0.0 }; 2])
        })
    }

    fn operation(value: f64, a: Self, da: f64, b: Self, db: f64) -> Self {
        if a.index == NONE && b.index == NONE {
            return Self::constant(value);
        }
        TAPE.with(|store| {
            store.borrow_mut().push(value, [
                Edge { parent: a.index, weight: da },
                Edge { parent: b.index, weight: db },
            ])
        })
    }

    pub fn begin() {
        TAPE.with(|store| {
            let mut tape = store.borrow_mut();
            tape.nodes.clear();
            tape.projection_edges.clear();
            tape.projection_spans.clear();
        });
    }

    pub fn backward(self, inputs: usize) -> (Vec<f64>, usize) {
        TAPE.with(|store| {
            let tape = store.borrow();
            let mut adj = vec![0.0; tape.nodes.len()];
            if self.index != NONE {
                adj[self.index] = 1.0;
            }
            for (i, node) in tape.nodes.iter().enumerate().rev() {
                let seed = adj[i];
                if seed == 0.0 {
                    continue;
                }
                let edges = if node.edges[0].parent == PROJECTION {
                    let span = &tape.projection_spans[node.edges[1].parent];
                    &tape.projection_edges[span.clone()]
                } else {
                    &node.edges[..]
                };
                for edge in edges {
                    if edge.parent != NONE {
                        adj[edge.parent] += seed * edge.weight;
                    }
                }
            }
            adj.truncate(inputs);
            (adj, tape.nodes.len())
        })
    }

    /// Record a sum of products with one node and the active local partials.
    pub(crate) fn cod_dot(pairs: impl Iterator<Item = (Self, Self)>) -> Self {
        TAPE.with(|store| {
            let mut tape = store.borrow_mut();
            let begin = tape.projection_edges.len();
            let mut value = 0.0;
            for (a, b) in pairs {
                value += a.value * b.value;
                tape.push_partial(a, b.value);
                tape.push_partial(b, a.value);
            }
            tape.finish_projection(value, begin)
        })
    }

    /// Project one observed length bin. Fine-bin abundance is summed in the
    /// scalar model's order: age first, then fine length within the observed bin.
    pub(crate) fn cod_length_bin(
        abundance: &[Self],
        age_length_key: &[Self],
        selection: &[Self],
        lengths: std::ops::Range<usize>,
    ) -> Self {
        const MAX_FINE_LENGTHS: usize = 10;
        assert!(lengths.len() <= MAX_FINE_LENGTHS);
        TAPE.with(|store| {
            let mut tape = store.borrow_mut();
            let begin = tape.projection_edges.len();
            let mut value = 0.0;
            let mut selection_partials = [0.0; MAX_FINE_LENGTHS];
            for (age, &amount) in abundance.iter().enumerate() {
                let mut amount_partial = 0.0;
                for (within_bin, length) in lengths.clone().enumerate() {
                    let key = age_length_key[age * selection.len() + length];
                    let selected = selection[length];
                    let at_length = amount.value * key.value;
                    value += at_length * selected.value;
                    amount_partial += key.value * selected.value;
                    tape.push_partial(key, amount.value * selected.value);
                    selection_partials[within_bin] += at_length;
                }
                tape.push_partial(amount, amount_partial);
            }
            for (length, partial) in lengths.zip(selection_partials) {
                tape.push_partial(selection[length], partial);
            }
            tape.finish_projection(value, begin)
        })
    }
}
// ADMB's standard robust-exponential equations, independently implemented as
// value/local derivative. ADMB source provenance/notice: inst/ADMB-LICENSE.txt.
// The rational continuations join exp at +/-60 with the same first derivative.
fn guarded_exp(x:f64)->(f64,f64){
 if x>60.0{let d=x-60.0;let base=60.0_f64.exp();(base*(1.0+2.0*d)/(1.0+d),base/(1.0+d).powi(2))}
 else if x< -60.0{let d=-x-60.0;let base=(-60.0_f64).exp();(base*(1.0+d)/(1.0+2.0*d),base/(1.0+2.0*d).powi(2))}
 else{let v=x.exp();(v,v)}
}
pub trait Scalar:Copy+Add<Output=Self>+Sub<Output=Self>+Mul<Output=Self>+Div<Output=Self>+Neg<Output=Self>+Add<f64,Output=Self>+Sub<f64,Output=Self>+Mul<f64,Output=Self>+Div<f64,Output=Self>+AddAssign+SubAssign+MulAssign+DivAssign+AddAssign<f64>+Sum<Self>{
 fn constant(x:f64)->Self;fn value(self)->f64;fn exp(self)->Self;fn ln(self)->Self;fn abs(self)->Self;fn powi(self,n:i32)->Self;
}
impl Scalar for f64{fn constant(x:f64)->Self{x}fn value(self)->f64{self}fn exp(self)->Self{guarded_exp(self).0}fn ln(self)->Self{f64::ln(self)}fn abs(self)->Self{f64::abs(self)}fn powi(self,n:i32)->Self{f64::powi(self,n)}}
impl Add for Reverse{type Output=Self;fn add(self,b:Self)->Self{Self::operation(self.value+b.value,self,1.0,b,1.0)}}
impl Sub for Reverse{type Output=Self;fn sub(self,b:Self)->Self{Self::operation(self.value-b.value,self,1.0,b,-1.0)}}
impl Mul for Reverse{type Output=Self;fn mul(self,b:Self)->Self{if (self.index==NONE&&self.value==0.0)||(b.index==NONE&&b.value==0.0){return Self::constant(0.0)}Self::operation(self.value*b.value,self,b.value,b,self.value)}}
impl Div for Reverse{type Output=Self;fn div(self,b:Self)->Self{let value=self.value/b.value;Self::operation(value,self,1.0/b.value,b,-value/b.value)}}
impl Neg for Reverse{type Output=Self;fn neg(self)->Self{Self::operation(-self.value,self,-1.0,Self::constant(0.0),0.0)}}
macro_rules! mixed{($trait:ident,$method:ident)=>{impl $trait<f64> for Reverse{type Output=Self;fn $method(self,b:f64)->Self{self.$method(Self::constant(b))}}};}
mixed!(Add,add);mixed!(Sub,sub);mixed!(Mul,mul);mixed!(Div,div);
macro_rules! assign{($trait:ident,$method:ident,$op:tt)=>{impl $trait for Reverse{fn $method(&mut self,b:Self){*self=*self $op b;}}};}
assign!(AddAssign,add_assign,+);assign!(SubAssign,sub_assign,-);assign!(MulAssign,mul_assign,*);assign!(DivAssign,div_assign,/);
impl AddAssign<f64> for Reverse{fn add_assign(&mut self,b:f64){*self=*self+b;}}
impl Sum for Reverse{fn sum<I:Iterator<Item=Self>>(iter:I)->Self{iter.fold(Self::constant(0.0),|a,b|a+b)}}
impl Scalar for Reverse{
 fn constant(x:f64)->Self{Self::constant(x)}fn value(self)->f64{self.value}
 fn exp(self)->Self{let(v,d)=guarded_exp(self.value);Self::operation(v,self,d,Self::constant(0.0),0.0)}
 fn ln(self)->Self{Self::operation(self.value.ln(),self,1.0/self.value,Self::constant(0.0),0.0)}
 fn abs(self)->Self{Self::operation(self.value.abs(),self,if self.value>0.0{1.0}else if self.value<0.0{-1.0}else{0.0},Self::constant(0.0),0.0)}
 fn powi(self,n:i32)->Self{if n==0{Self::constant(1.0)}else{Self::operation(self.value.powi(n),self,n as f64*self.value.powi(n-1),Self::constant(0.0),0.0)}}
}
#[cfg(test)]mod tests{use super::*;
 #[test]fn reverse_chain_rule(){Reverse::begin();let x=Reverse::input(0.7);let y=Reverse::input(1.3);let z=((x*y).exp()/(x+2.0)).ln()+y.powi(2);let(g,_)=z.backward(2);assert!((g[0]-(1.3-1.0/2.7)).abs()<1e-12);assert!((g[1]-(0.7+2.6)).abs()<1e-12);}
 #[test]fn robust_exponential_value_and_derivative(){
  for x in [-75.0,0.7,75.0]{Reverse::begin();let input=Reverse::input(x);let result=input.exp();let(g,_)=result.backward(1);let h=1e-4;let fd=(guarded_exp(x+h).0-guarded_exp(x-h).0)/(2.0*h);assert!((g[0]-fd).abs()/(1.0+g[0].abs())<1e-7);if x<0.0{assert!((g[0]/fd-1.0).abs()<1e-7);}}
  let upper=guarded_exp(75.0).0;assert!((upper/(60.0_f64.exp()*31.0/16.0)-1.0).abs()<1e-14);
  let lower=guarded_exp(-75.0).0;assert!((lower/((-60.0_f64).exp()*16.0/31.0)-1.0).abs()<1e-14);
 }
 #[test]fn unused_and_zero_constants(){Reverse::begin();let x=Reverse::input(3.0);let _=Reverse::input(8.0);let z=x*0.0+x;let(g,_)=z.backward(2);assert_eq!(g,vec![1.0,0.0]);}
}

// Scalar operations used by the cod model. Branches inspect primal values;
// active arithmetic retains both base and exponent dependencies.
impl Reverse {
 pub fn exp_m1(self)->Self { Self::operation(self.value.exp_m1(),self,self.value.exp(),Self::constant(0.0),0.0) }
 pub fn powf(self,b:Self)->Self { let v=self.value.powf(b.value); Self::operation(v,self,b.value*self.value.powf(b.value-1.0),b,v*self.value.ln()) }
 pub fn is_finite(self)->bool {self.value.is_finite()}
 pub fn fract(self)->Self {Self::constant(self.value.fract())}
 pub fn floor(self)->Self {Self::constant(self.value.floor())}
 pub fn max(self,b:Self)->Self {if self.value>=b.value {self}else{b}}
}
impl PartialEq for Reverse {fn eq(&self,b:&Self)->bool{self.value==b.value}}
impl PartialOrd for Reverse {fn partial_cmp(&self,b:&Self)->Option<std::cmp::Ordering>{self.value.partial_cmp(&b.value)}}
impl<'a> Sum<&'a Reverse> for Reverse {fn sum<I:Iterator<Item=&'a Reverse>>(it:I)->Self{it.copied().sum()}}

macro_rules! borrowed {($trait:ident,$method:ident)=>{
 impl $trait<Reverse> for &Reverse {type Output=Reverse;fn $method(self,b:Reverse)->Reverse{(*self).$method(b)}}
 impl $trait<&Reverse> for Reverse {type Output=Reverse;fn $method(self,b:&Reverse)->Reverse{self.$method(*b)}}
 impl $trait<&Reverse> for &Reverse {type Output=Reverse;fn $method(self,b:&Reverse)->Reverse{(*self).$method(*b)}}
};}
borrowed!(Add,add);borrowed!(Sub,sub);borrowed!(Mul,mul);borrowed!(Div,div);
// Differentiate the actual ADMB-compatible polynomial and the robust
// exponential. At zero use the derivative of the nonnegative branch.
#[inline]
fn cod_cdf_with_slope(x: f64) -> (f64, f64) {
    let a = x.abs();
    let t = 1.0 / (1.0 + 0.2316419 * a);
    let polynomial = 0.319381530
        + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429)));
    let (e, de) = guarded_exp(-x * x / 2.0);
    let tail = 0.3989422804 * e * t * polynomial;
    let prime = 0.319381530
        + t * (-2.0 * 0.356563782
            + t * (3.0 * 1.781477937 + t * (-4.0 * 1.821255978 + t * 5.0 * 1.330274429)));
    let slope = 0.3989422804 * (de * a * t * polynomial + e * 0.2316419 * t * t * prime);
    (if x >= 0.0 { 1.0 - tail } else { tail }, slope)
}

/// A CDF boundary and its local derivatives for one age-length distribution.
/// Carry the upper boundary into the next bin to evaluate each cutpoint once.
#[derive(Clone, Copy)]
pub(crate) struct CodCdfBoundary {
    value: f64,
    mean_partial: f64,
    sd_partial: f64,
}

impl CodCdfBoundary {
    pub(crate) const ZERO: Self = Self { value: 0.0, mean_partial: 0.0, sd_partial: 0.0 };
    pub(crate) const ONE: Self = Self { value: 1.0, ..Self::ZERO };
}

impl Reverse {
    #[cfg(test)]
    pub fn cod_cdf(self) -> Self {
        let (value, slope) = cod_cdf_with_slope(self.value);
        Self::operation(value, self, slope, Self::constant(0.0), 0.0)
    }

    /// Evaluate a finite cutpoint with no tape allocations.
    #[inline]
    pub(crate) fn cod_normal_cut(mean: Self, sd: Self, cut: f64) -> CodCdfBoundary {
        let standardized = (cut - mean.value) / sd.value;
        let (value, slope) = cod_cdf_with_slope(standardized);
        CodCdfBoundary {
            value,
            mean_partial: -(slope / sd.value),
            sd_partial: slope * (-standardized / sd.value),
        }
    }

    /// Record the bin probability directly against its mean and SD.
    /// Bounds must come from this distribution or be one of the tail constants.
    #[inline]
    pub(crate) fn cod_normal_bin(
        mean: Self,
        sd: Self,
        lower: CodCdfBoundary,
        upper: CodCdfBoundary,
    ) -> Self {
        Self::operation(
            upper.value - lower.value,
            mean,
            upper.mean_partial - lower.mean_partial,
            sd,
            upper.sd_partial - lower.sd_partial,
        )
    }
}

#[cfg(test)] mod cod_primitive_tests {
 use super::*;
 #[test] fn cdf_primitive_derivative_and_tails(){
  for x in [-100.0,-4.0,-0.2,0.2,1.0,15.0,100.0]{
   Reverse::begin();let y=Reverse::input(x).cod_cdf();let(g,_)=y.backward(1);
   let h=1e-5;let fd=(crate::cod_biology::cdf(x+h)-crate::cod_biology::cdf(x-h))/(2.0*h);
   assert!((g[0]-fd).abs()<1e-9);
   assert_eq!(y.value,crate::cod_biology::cdf(x));
  }
  Reverse::begin();let y=Reverse::input(0.0).cod_cdf();let(g,_)=y.backward(1);
  assert!((g[0]-0.39894484309542794).abs()<1e-12);
 }
    #[test]
    fn normal_bin_matches_expanded_tape_at_cutpoints_and_tails() {
        let cuts = [-80.0, -0.2, 0.0, 0.7, 90.0];
        for (center, spread) in [(0.0, 1.0), (-0.4, 2.1), (0.7, 0.18)] {
            for bin in 0..=cuts.len() {
                let lower = bin.checked_sub(1).map(|j| cuts[j]);
                let upper = cuts.get(bin).copied();

                Reverse::begin();
                let mean = Reverse::input(center);
                let sd = Reverse::input(spread);
                let lower_cdf = lower.map_or(Reverse::constant(0.0), |cut| {
                    ((Reverse::constant(cut) - mean) / sd).cod_cdf()
                });
                let upper_cdf = upper.map_or(Reverse::constant(1.0), |cut| {
                    ((Reverse::constant(cut) - mean) / sd).cod_cdf()
                });
                let expanded = upper_cdf - lower_cdf;
                let (expected, _) = expanded.backward(2);

                Reverse::begin();
                let mean = Reverse::input(center);
                let sd = Reverse::input(spread);
                let lower_cut = lower.map_or(CodCdfBoundary::ZERO, |cut| {
                    Reverse::cod_normal_cut(mean, sd, cut)
                });
                let upper_cut = upper.map_or(CodCdfBoundary::ONE, |cut| {
                    Reverse::cod_normal_cut(mean, sd, cut)
                });
                let fused = Reverse::cod_normal_bin(mean, sd, lower_cut, upper_cut);
                let (actual, nodes) = fused.backward(2);

                assert_eq!(fused.value.to_bits(), expanded.value.to_bits());
                assert_eq!(nodes, 3);
                for (actual, expected) in actual.iter().zip(expected) {
                    assert!((actual - expected).abs() <= 1e-14 * (1.0 + expected.abs()));
                }
            }
        }
    }

    #[test]
    fn composition_projections_preserve_values_and_active_gradients() {
        let inputs = || {
            let a = Reverse::input(2.7);
            let b = Reverse::input(0.3);
            let c = Reverse::input(0.85);
            // Reusing variables gives the same tape parent multiple edges.
            let abundance = [a, Reverse::constant(1.8), b];
            let key = [
                b, Reverse::constant(0.0), a, c,
                c, Reverse::constant(0.2), b, b,
                Reverse::constant(0.1), c, a, Reverse::constant(0.4),
            ];
            let selection = [c, b, Reverse::constant(0.0), a];
            (abundance, key, selection)
        };

        for (begin, end) in [(0, 1), (0, 4), (1, 4)] {
            Reverse::begin();
            let (abundance, key, selection) = inputs();
            let mut length = Reverse::constant(0.0);
            for (age, &amount) in abundance.iter().enumerate() {
                for bin in begin..end {
                    length += amount * key[age * selection.len() + bin] * selection[bin];
                }
            }
            let dot: Reverse = key[begin..end].iter().zip(&selection[begin..end])
                .map(|(a, b)| *a * *b).sum();
            let expanded = length + dot;
            let (expected, expanded_nodes) = expanded.backward(3);

            Reverse::begin();
            let (abundance, key, selection) = inputs();
            let length = Reverse::cod_length_bin(&abundance, &key, &selection, begin..end);
            let dot = Reverse::cod_dot(
                key[begin..end].iter().copied().zip(selection[begin..end].iter().copied())
            );
            let fused = length + dot;
            let (actual, fused_nodes) = fused.backward(3);

            assert_eq!(fused.value.to_bits(), expanded.value.to_bits());
            assert!(fused_nodes < expanded_nodes);
            for (actual, expected) in actual.iter().zip(expected) {
                assert!((actual - expected).abs() <= 1e-14 * (1.0 + expected.abs()));
            }
        }

        // Constant projections create no tape nodes.
        Reverse::begin();
        let constant_pair = [(Reverse::constant(2.0), Reverse::constant(3.0))];
        let dot = Reverse::cod_dot(constant_pair.into_iter());
        assert_eq!(dot.value, 6.0);
        assert_eq!(dot.backward(0).1, 0);
    }

 #[test] fn variable_power_chain_rule(){
  Reverse::begin();let x=Reverse::input(2.3);let b=Reverse::input(1.7);let y=x.powf(b);let(g,_)=y.backward(2);
  assert!((g[0]-1.7*2.3_f64.powf(0.7)).abs()<1e-12);
  assert!((g[1]-2.3_f64.powf(1.7)*2.3_f64.ln()).abs()<1e-12);
 }
}
