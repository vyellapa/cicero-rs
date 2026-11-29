//! Encounter-ordered dynamic breakpoint bins shared by annotation and ranking.
use std::collections::{HashMap,HashSet};
use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

#[derive(Clone)]
struct Point {a:u32,b:u32,x:i64,y:i64,ordinal:u64}
#[pyclass]
pub struct BreakpointIndex {
    bin:i64,chromosomes:HashMap<String,u32>,rows:HashMap<u64,Point>,
    buckets:HashMap<(u32,u32,i64,i64),Vec<u64>>,next:u64,
}
impl BreakpointIndex {
    fn chromosome(&mut self,name:&str)->u32{
        let next=self.chromosomes.len() as u32;
        *self.chromosomes.entry(name.to_string()).or_insert(next)
    }
    fn drop_row(&mut self,id:u64)->Option<Point>{
        let old=self.rows.remove(&id)?;
        let key=(old.a,old.b,old.x.div_euclid(self.bin),old.y.div_euclid(self.bin));
        let empty=if let Some(ids)=self.buckets.get_mut(&key){ids.retain(|x|*x!=id);ids.is_empty()}else{false};
        if empty{self.buckets.remove(&key);}
        Some(old)
    }
    fn nearby(&self,a:u32,x:i64,b:u32,y:i64,radius:i64,hits:&mut HashSet<u64>){
        let x0=x.saturating_sub(radius).div_euclid(self.bin);let x1=x.saturating_add(radius).div_euclid(self.bin);
        let y0=y.saturating_sub(radius).div_euclid(self.bin);let y1=y.saturating_add(radius).div_euclid(self.bin);
        let cells=(x1 as i128-x0 as i128+1)*(y1 as i128-y0 as i128+1);
        if cells>self.buckets.len() as i128*2+32{
            for (&id,p) in &self.rows{
                if p.a==a && p.b==b && p.x.abs_diff(x)<radius as u64 && p.y.abs_diff(y)<radius as u64{hits.insert(id);}
            }
        }else{
            for bx in x0..=x1 {for by in y0..=y1 {
                if let Some(ids)=self.buckets.get(&(a,b,bx,by)){
                    for id in ids{let p=&self.rows[id];if p.x.abs_diff(x)<radius as u64 && p.y.abs_diff(y)<radius as u64{hits.insert(*id);}}
                }
            }}
        }
    }
}
#[pymethods]
impl BreakpointIndex{
    #[new]
    #[pyo3(signature=(bin_size=10))]
    fn new(bin_size:i64)->PyResult<Self>{
        if bin_size<1{return Err(PyValueError::new_err("Breakpoint bin size must be positive"));}
        Ok(Self{bin:bin_size,chromosomes:HashMap::new(),rows:HashMap::new(),buckets:HashMap::new(),next:0})
    }
    fn insert(&mut self,id:u64,chrom_a:&str,pos_a:i64,chrom_b:&str,pos_b:i64){
        let ordinal=if let Some(old)=self.drop_row(id){old.ordinal}else{let n=self.next;self.next+=1;n};
        let(a,b)=(self.chromosome(chrom_a),self.chromosome(chrom_b));
        self.rows.insert(id,Point{a,b,x:pos_a,y:pos_b,ordinal});
        self.buckets.entry((a,b,pos_a.div_euclid(self.bin),pos_b.div_euclid(self.bin))).or_default().push(id);
    }
    fn remove(&mut self,id:u64)->bool{self.drop_row(id).is_some()}
    #[pyo3(signature=(chrom_a,pos_a,chrom_b,pos_b,radius=10,swapped=false))]
    fn query(&self,chrom_a:&str,pos_a:i64,chrom_b:&str,pos_b:i64,radius:i64,swapped:bool)->PyResult<Vec<u64>>{
        if radius<0{return Err(PyValueError::new_err("Breakpoint radius must be nonnegative"));}
        if radius==0{return Ok(Vec::new());}
        let(a,b)=match(self.chromosomes.get(chrom_a),self.chromosomes.get(chrom_b)){(Some(&a),Some(&b))=>(a,b),_=>return Ok(Vec::new())};
        let mut hits=HashSet::new();self.nearby(a,pos_a,b,pos_b,radius,&mut hits);
        if swapped{self.nearby(b,pos_b,a,pos_a,radius,&mut hits);}
        let mut hits:Vec<u64>=hits.into_iter().collect();hits.sort_unstable_by_key(|id|self.rows[id].ordinal);Ok(hits)
    }
    fn __len__(&self)->usize{self.rows.len()}
}

pub fn register(m:&Bound<'_,PyModule>)->PyResult<()>{m.add_class::<BreakpointIndex>()?;Ok(())}
