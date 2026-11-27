//! Annual two-sex, six-fleet empirical-weight halibut assessment objective.
//! Input preparation is in R; all parameter-dependent calculations are native.
use std::slice;
use crate::ad::{Scalar,Reverse};
const A:usize=31;const C:usize=62;const F:usize=6;const B:usize=24;const P:usize=606;
fn pos<S:Scalar>(x:S,pen:&mut S)->S{if x.value()>=1e-6{x}else{*pen+=(x-1e-6).powi(2)*0.01;S::constant(1e-6)/(S::constant(2.0)-x/1e-6)}}
fn logistic<S:Scalar>(x:S)->S{S::constant(1.0)/(S::constant(1.0)+(-x).exp())}
fn selection<S:Scalar>(p:&[S],sex:usize,mode:i32)->Vec<S>{
 let offset=(mode==3&&sex==1)||(mode==4&&sex==0);
 let peak=p[0]+if offset{p[6]}else{S::constant(0.0)};
 let up=(p[2]+if offset{p[7]}else{S::constant(0.0)}).exp();let down=(p[3]+if offset{p[8]}else{S::constant(0.0)}).exp();
 let finalp=p[5]+if offset&&p[5].value()>-999.0{p[9]}else{S::constant(0.0)};let apical=if offset{p[10]}else{S::constant(1.0)};
 let low=if p[4].value()< -1000.0{(-1001-p[4].value() as i32).max(-1)}else{-1};
 let high=if p[5].value()< -1000.0{(-1000-p[5].value() as i32).clamp(0,30)as usize}else{30};
 let peak2=peak+1.0+(S::constant(0.99*high as f64)-peak-1.0)*logistic(p[1]);
 let tmin=(-peak*peak/up).exp();let tmax=(-((S::constant(30.0)-peak2).powi(2))/down).exp();
 let mut out=vec![S::constant(1e-6);A];
 for a in (low+1).max(0)as usize..=high{
  let t=S::constant(a as f64)-peak;let u=S::constant(a as f64)-peak2;
  let j1=logistic(t*20.0/(t.abs()+1.0));let j2=logistic(u*20.0/(u.abs()+1.0));
  let asc=if p[4].value()>-999.0{let point=logistic(p[4]);point+(apical-point)*((-t*t/up).exp()-tmin)/(S::constant(1.0)-tmin)}else{apical*(-t*t/up).exp()};
  let dsc=if p[5].value()>-999.0{apical+(logistic(finalp)-apical)*((-u*u/down).exp()-1.0)/(tmax-1.0)}else{apical*(-u*u/down).exp()};
  out[a]=asc*(S::constant(1.0)-j1)+j1*(apical*(S::constant(1.0)-j2)+dsc*j2);
 }
 for a in high+1..A{out[a]=out[high];}out
}
struct Reader<'a>{x:&'a[f64],k:usize}
impl<'a> Reader<'a>{fn take(&mut self,n:usize)->Result<&'a[f64],&'static str>{let end=self.k.checked_add(n).ok_or("packet size")?;let v=self.x.get(self.k..end).ok_or("short packet")?;self.k=end;Ok(v)}fn int(&mut self)->Result<usize,&'static str>{let x=self.take(1)?[0];if !x.is_finite()||x<0.0||x.fract()!=0.0||x>1e7{return Err("packet integer")};Ok(x as usize)}}
pub struct Model<'a>{ny:usize,ni:usize,no:usize,nmap:usize,w:&'a[f64],fec:&'a[f64],catch:&'a[f64],env:&'a[f64],bias:&'a[f64],maps:&'a[f64],error:&'a[f64],index:&'a[f64],ages:&'a[f64],prior:&'a[f64]}
impl<'a> Model<'a>{pub fn read(x:&'a[f64])->Result<Self,&'static str>{
 let mut r=Reader{x,k:0};let ny=r.int()?;let ni=r.int()?;let no=r.int()?;let nmap=r.int()?;
 if ny!=132||ni>10000||no>10000||nmap>100000{return Err("unsupported dimensions")}
 let m=Self{ny,ni,no,nmap,w:r.take(ny*C*F)?,fec:r.take(ny*A)?,catch:r.take(ny*5)?,env:r.take(ny)?,bias:r.take(165)?,maps:r.take(nmap*3)?,error:r.take(2*A*B)?,index:r.take(ni*6)?,ages:r.take(no*54)?,prior:r.take(441*2)?};
 if r.k!=x.len()||x.iter().any(|v|!v.is_finite()){return Err("invalid packet")};Ok(m)
 }
 pub fn output_len(&self)->usize{9+self.ny*(C+C*F+C*5+2)+self.ni+self.no*(4*B+1)}
 pub fn features(&self,p:&[f64])->Result<(Vec<f64>,Vec<f64>),&'static str>{
  let out=self.evaluate(p)?;let at=9+self.ny*(C+C*F+C*5+2);let mut v=Vec::new();let mut w=Vec::new();
  for i in 0..self.ni{v.push(out[at+i].ln());w.push(1.0/self.index[i*6+5].powi(2));}
  for i in 0..self.no{for b in 0..2*B{let pred=out[at+self.ni+i*(4*B+1)+b];v.push(pred);w.push(if pred>0.0{self.ages[i*54+5]/pred}else{0.0});}}
  Ok((v,w))
 }
 pub fn penalty_precision(&self,p:&[f64],j:usize)->f64{if j<441{self.prior[j*2+1]}else{1.0/p[24].powi(2)}}
 pub fn evaluate(&self,p:&[f64])->Result<Vec<f64>,&'static str>{self.evaluate_typed(p)}
 pub fn value_gradient(&self,p:&[f64])->Result<(f64,Vec<f64>,usize),&'static str>{
  Reverse::begin();let variables=p.iter().map(|v|Reverse::input(*v)).collect::<Vec<_>>();
  let result=self.evaluate_typed(&variables)?;let value=result[8].value();let (g,nodes)=result[8].backward(P);
  if g.iter().any(|x|!x.is_finite()){return Err("nonfinite reverse gradient")};Ok((value,g,nodes))
 }
 pub fn evaluate_typed<S:Scalar>(&self,p:&[S])->Result<Vec<S>,&'static str>{
 if p.len()!=P||p.iter().any(|x|!x.value().is_finite())||p[0].value()<=0.0||p[12].value()<=0.0||p[23].value()<=0.2||p[23].value()>1.0||p[24].value()<=0.0{return Err("parameters")}
 let r0=p[22].exp();let h=p[23];let sigma=p[24];let female=p[21];
 if female.value()<=0.0||female.value()>=1.0{return Err("sex fraction")}
 let mut working=vec![S::constant(0.0);self.ny*441];for y in 0..self.ny{working[y*441..(y+1)*441].copy_from_slice(&p[..441]);}
 for k in 0..self.nmap{let y=self.maps[3*k]as usize;let target=self.maps[3*k+1]as usize;let delta=self.maps[3*k+2]as usize;
 if y>=self.ny||target>=441||delta>=441{return Err("map")};working[y*441+target]+=p[delta];}
 let mut selex=vec![S::constant(0.0);self.ny*C*F];let starts=[142,153,164,170,170,176];let modes=[3,4,0,0,0,3];
 for y in 0..self.ny{for f in 0..F{for sex in 0..2{let s=selection(&working[y*441+starts[f]..],sex,modes[f]);for a in 0..A{selex[y*C*F+f*C+a*2+sex]=s[a];}}}}
 let mut state=vec![S::constant(0.0);C];for sex in 0..2{let m=p[if sex==0{0}else{12}];let split=if sex==0{female}else{S::constant(1.0)-female};for a in 0..A{state[a*2+sex]=r0*split*(-m*a as f64).exp();}state[60+sex]/=S::constant(1.0)-(-m).exp();}
 let b0=(0..A).map(|a|state[a*2]*self.fec[a]).sum::<S>();
 for a in 1..30{let cohort=29-a;for sex in 0..2{state[a*2+sex]*=(p[441+cohort]-sigma*sigma*(0.5*self.bias[cohort])).exp();}}
 let mut numbers=vec![S::constant(0.0);self.ny*C];let mut catches=vec![S::constant(0.0);self.ny*C*5];let mut zs=vec![S::constant(0.0);self.ny*C];let mut ssb=vec![S::constant(0.0);self.ny];let mut recruits=vec![S::constant(0.0);self.ny];let mut crash=S::constant(0.0);
 for y in 0..self.ny{
  let b=(0..A).map(|a|state[a*2]*self.fec[y*A+a]).sum::<S>();ssb[y]=b;
  let sb=b+0.1;let rec=h*r0*sb*4.0/(b0*(S::constant(1.0)-h)+(h*5.0-1.0)*sb)*(p[25]+p[27]*self.env[y]+p[441+29+y]-sigma*sigma*(0.5*self.bias[29+y])).exp();
  recruits[y]=rec;state[0]=female*rec;state[1]=(S::constant(1.0)-female)*rec;numbers[y*C..(y+1)*C].copy_from_slice(&state);
  let mut mid=vec![S::constant(0.0);C];for k in 0..C{mid[k]=state[k]*(-p[if k%2==0{0}else{12}]*0.5).exp();}
  let mut dead=vec![S::constant(0.0);C];for f in 0..5{
   let vulnerable=(0..C).map(|k|mid[k]*selex[y*C*F+f*C+k]*self.w[y*C*F+f*C+k]).sum::<S>();
   let rate=S::constant(0.8)-pos(S::constant(0.8)-S::constant(self.catch[y*5+f])/(vulnerable+1e-7),&mut crash);
   for k in 0..C{let c=rate*mid[k]*selex[y*C*F+f*C+k];catches[y*C*5+f*C+k]=c;dead[k]+=c;}
  }
  let mut next=vec![S::constant(0.0);C];for k in 0..C{
   let m=p[if k%2==0{0}else{12}];let d=(S::constant(0.8)-pos(S::constant(0.8)-dead[k]/(mid[k]+1e-7),&mut crash))*mid[k];
   let surv=state[k]*(-m).exp()-d*(-m/2.0).exp();zs[y*C+k]=-(surv/state[k]).ln();
   let a=k/2;next[2*(a+1).min(30)+k%2]+=surv;
  }state=next;
 }
 let mut components=vec![S::constant(0.0);9];let mut indices=vec![S::constant(0.0);self.ni];
 for i in 0..self.ni{let x=&self.index[i*6..i*6+6];let y=x[0]as usize;let f=x[1]as usize;if y>=self.ny||f>=F{return Err("index mapping")}
  let mut selected=S::constant(0.0);for k in 0..C{let rate=if x[2]<0.0{p[if k%2==0{0}else{12}]*0.5}else{zs[y*C+k]*x[2]};let weight=if x[3]==1.0{self.w[y*C*F+f*C+k]}else{1.0};selected+=numbers[y*C+k]*(-rate).exp()*selex[y*C*F+f*C+k]*weight;}
  let q=working[y*441+if f==0{28}else{29}].exp();let pred=q*(selected+1e-6);indices[i]=pred;components[0]+=((pred.ln()-x[4].ln())/x[5]).powi(2)*0.5+x[5].ln();
 }
 let mut ageout=vec![S::constant(0.0);self.no*(4*B+1)];
 for i in 0..self.no{let x=&self.ages[i*54..(i+1)*54];let y=x[0]as usize;let f=x[1]as usize;let sexcode=x[2]as usize;let err=x[3]as usize;
  if y>=self.ny||f>=F||sexcode>3||err>=2{return Err("age mapping")}
  let mut pred=vec![S::constant(0.0);2*B];let mut obs=x[6..54].to_vec();
  for sex in 0..2{for a in 0..A{let k=2*a+sex;let rate=if x[4]<0.0{p[if sex==0{0}else{12}]*0.5}else{zs[y*C+k]*x[4]};let value=numbers[y*C+k]*(-rate).exp()*selex[y*C*F+f*C+k];
   for b in 0..B{pred[sex*B+b]+=value*self.error[err*A*B+a*B+b];}
  }}
  if sexcode==0{for b in 0..B{let male=pred[B+b];pred[b]+=male;pred[B+b]=S::constant(0.0);obs[B+b]=0.0;}}
  if sexcode==1{for b in B..2*B{pred[b]=S::constant(0.0);obs[b]=0.0;}}
  if sexcode==2{for b in 0..B{pred[b]=S::constant(0.0);obs[b]=0.0;}}
  let os=obs.iter().sum::<f64>();let ps=pred.iter().copied().sum::<S>();for b in 0..2*B{obs[b]/=os;pred[b]/=ps+1e-15;}
  for sex in 0..2{if (sex==0&&sexcode==2)||(sex==1&&sexcode<=1){continue}
   let start=sex*B;let mut low=start;let mut high=start+B-1;
   if obs[start..start+B].iter().filter(|v|**v>0.0).count()>1{
    while low<start+B-1&&obs[low]<=0.001{obs[low+1]+=obs[low];obs[low]=0.0;low+=1;}
    while high>low&&obs[high]<=0.001{obs[high-1]+=obs[high];obs[high]=0.0;high-=1;}
   }
   let lo_sum=pred[start..=low].iter().copied().sum::<S>();let hi_sum=pred[high..start+B].iter().copied().sum::<S>();
   for b in start..low{pred[b]=S::constant(0.0)}pred[low]=lo_sum;
   if high>low{for b in high+1..start+B{pred[b]=S::constant(0.0)}pred[high]=hi_sum;}
   for b in low..=high{obs[b]+=1e-4;pred[b]+=1e-4;}
  }
  let os=obs.iter().sum::<f64>();let ps=pred.iter().copied().sum::<S>();let mut loss=S::constant(0.0);
  for b in 0..2*B{obs[b]/=os;pred[b]/=ps+1e-15;if obs[b]>0.0{loss+=(S::constant(obs[b])/pred[b]).ln()*(x[5]*obs[b]);}ageout[i*(4*B+1)+b]=pred[b];ageout[i*(4*B+1)+2*B+b]=S::constant(obs[b]);}
  ageout[i*(4*B+1)+4*B]=loss;components[1]+=loss;
 }
 for j in 0..165{components[if j<155{2}else{5}]+=(p[441+j]/sigma).powi(2)*0.5;components[2]+=sigma.ln()*self.bias[j];}
 for j in 0..441{components[3]+=(p[j]-self.prior[j*2]).powi(2)*(0.5*self.prior[j*2+1]);}
 components[4]=(S::constant(1.0)+crash*1000.0/(crash+1000.0)).powi(2)-1.0;components[6]=b0;components[7]=r0;components[8]=components[..6].iter().copied().sum();
 let mut out=components;out.extend(numbers);out.extend(selex);out.extend(catches);out.extend(ssb);out.extend(recruits);out.extend(indices);out.extend(ageout);
 if out.len()!=self.output_len()||out.iter().any(|v|!v.value().is_finite()){return Err("nonfinite model")};Ok(out)
 }
}
/// # Safety
/// R passes validated owned buffers and their exact lengths.
#[no_mangle]
pub unsafe extern "C" fn russt_halibut(n:*const i32,data:*const f64,p:*const f64,nout:*const i32,out:*mut f64,status:*mut i32){
 *status=1;if *n<4||*nout<1{return}let result=std::panic::catch_unwind(||{let m=Model::read(slice::from_raw_parts(data,*n as usize))?;if m.output_len()!=*nout as usize{return Err("output length")};let v=m.evaluate(slice::from_raw_parts(p,P))?;slice::from_raw_parts_mut(out,v.len()).copy_from_slice(&v);Ok::<(),&str>(())});*status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}

/// # Safety
/// Exact packet length, 606 parameters/gradient entries, two scalar diagnostics.
#[no_mangle]
pub unsafe extern "C" fn russt_halibut_gradient(n:*const i32,data:*const f64,p:*const f64,value:*mut f64,g:*mut f64,nodes:*mut f64,status:*mut i32){
 *status=1;if *n<4{return}let result=std::panic::catch_unwind(||{let m=Model::read(slice::from_raw_parts(data,*n as usize))?;
 let(v,gradient,count)=m.value_gradient(slice::from_raw_parts(p,P))?;*value=v;*nodes=count as f64;slice::from_raw_parts_mut(g,P).copy_from_slice(&gradient);Ok::<(),&str>(())});
 *status=match result{Ok(Ok(()))=>0,Ok(Err(_))=>1,Err(_)=>2};
}
