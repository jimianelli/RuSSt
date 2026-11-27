//! Small reverse-mode scalar engine. Original RuSSt implementation of the
//! chain rule; no code or dependency is imported from neighboring projects.
use std::cell::RefCell;
use std::iter::Sum;
use std::ops::{Add,Sub,Mul,Div,Neg,AddAssign,SubAssign,MulAssign,DivAssign};
const NONE:usize=usize::MAX;
#[derive(Clone,Copy)]struct Edge{parent:usize,weight:f64}
#[derive(Clone,Copy)]struct Node{edges:[Edge;2]}
thread_local!{static NODES:RefCell<Vec<Node>>=const{RefCell::new(Vec::new())};}
#[derive(Clone,Copy,Debug)]pub struct Reverse{pub value:f64,index:usize}
impl Reverse{
 pub fn constant(value:f64)->Self{Self{value,index:NONE}}
 pub fn input(value:f64)->Self{NODES.with(|store|{let mut nodes=store.borrow_mut();let index=nodes.len();nodes.push(Node{edges:[Edge{parent:NONE,weight:0.0};2]});Self{value,index}})}
 fn operation(value:f64,a:Self,da:f64,b:Self,db:f64)->Self{
  if a.index==NONE&&b.index==NONE{return Self::constant(value)}
  NODES.with(|store|{let mut nodes=store.borrow_mut();let index=nodes.len();nodes.push(Node{edges:[Edge{parent:a.index,weight:da},Edge{parent:b.index,weight:db}]});Self{value,index}})
 }
 pub fn begin(){NODES.with(|store|store.borrow_mut().clear());}
 pub fn backward(self,inputs:usize)->(Vec<f64>,usize){NODES.with(|store|{let nodes=store.borrow();let mut adj=vec![0.0;nodes.len()];if self.index!=NONE{adj[self.index]=1.0;}
  for i in(0..nodes.len()).rev(){let seed=adj[i];if seed==0.0{continue}for edge in nodes[i].edges{if edge.parent!=NONE{adj[edge.parent]+=seed*edge.weight;}}}
  adj.truncate(inputs);(adj,nodes.len())})}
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
