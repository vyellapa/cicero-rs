//! Compact exon/CDS coordinate maps; no per-base hash tables.
use std::mem::size_of;
use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

#[pyclass(frozen)]
#[derive(Clone)]
pub struct TranscriptMap {
    pub(crate) exons:Vec<(i64,i64)>,prefix:Vec<i64>,coding:Vec<(i64,i64)>,coding_prefix:Vec<i64>,
    cds_start:i64,cds_end:i64,reverse:bool,length:i64,coding_length:i64,
}
fn prefixes(intervals:&[(i64,i64)])->(Vec<i64>,i64){
    let(mut prefix,mut total)=(Vec::with_capacity(intervals.len()),0);
    for &(s,e) in intervals{prefix.push(total);total+=e-s;}
    (prefix,total)
}
fn to_spliced(intervals:&[(i64,i64)],prefix:&[i64],length:i64,position:i64,reverse:bool)->Option<i64>{
    let base=position-1;let upper=intervals.partition_point(|(s,_)|*s<=base);
    if upper==0{return None;}
    let i=upper-1;let(s,e)=intervals[i];if base>=e{return None;}
    let value=prefix[i]+base-s;Some(if reverse{length-1-value}else{value})
}
fn to_genome(intervals:&[(i64,i64)],prefix:&[i64],length:i64,index:i64,reverse:bool)->Option<i64>{
    if index<0 || index>=length{return None;}
    let index=if reverse{length-1-index}else{index};
    let upper=prefix.partition_point(|p|*p<=index);if upper==0{return None;}
    let i=upper-1;Some(intervals[i].0+(index-prefix[i])+1)
}
#[pymethods]
impl TranscriptMap{
    #[new]
    pub(crate) fn new(exons:Vec<(i64,i64)>,cds_start:i64,cds_end:i64,strand:&str)->PyResult<Self>{
        if exons.is_empty() || exons.iter().any(|(s,e)|*s<0 || s>=e) ||
            exons.windows(2).any(|w|w[0].1>w[1].0) || cds_start>cds_end || !matches!(strand,"+"|"-"){
            return Err(PyValueError::new_err("Expected ordered, nonoverlapping half-open exons and a valid CDS/strand"));
        }
        let coding:Vec<_>=exons.iter().filter_map(|&(s,e)|{let(lo,hi)=(s.max(cds_start),e.min(cds_end));if lo<hi{Some((lo,hi))}else{None}}).collect();
        let(prefix,length)=prefixes(&exons);let(coding_prefix,coding_length)=prefixes(&coding);
        Ok(Self{exons,prefix,coding,coding_prefix,cds_start,cds_end,reverse:strand=="-",length,coding_length})
    }
    #[getter]pub(crate) fn length(&self)->i64{self.length}
    #[getter]fn coding_length(&self)->i64{self.coding_length}
    #[getter]pub(crate) fn nbytes(&self)->usize{size_of::<Self>()+(self.exons.capacity()+self.coding.capacity())*size_of::<(i64,i64)>()+(self.prefix.capacity()+self.coding_prefix.capacity())*size_of::<i64>()}
    pub(crate) fn cdna_index(&self,position:i64)->Option<i64>{to_spliced(&self.exons,&self.prefix,self.length,position,self.reverse)}
    fn cds_index(&self,position:i64)->Option<i64>{to_spliced(&self.coding,&self.coding_prefix,self.coding_length,position,self.reverse)}
    pub(crate) fn cdna_position(&self,index:i64)->Option<i64>{to_genome(&self.exons,&self.prefix,self.length,index,self.reverse)}
    fn cds_position(&self,index:i64)->Option<i64>{to_genome(&self.coding,&self.coding_prefix,self.coding_length,index,self.reverse)}
    pub(crate) fn exon_number(&self,position:i64)->Option<usize>{
        let base=position-1;let upper=self.exons.partition_point(|(s,_)|*s<=base);
        if upper==0 || base>=self.exons[upper-1].1{return None;}
        Some(if self.reverse{self.exons.len()+1-upper}else{upper})
    }
    fn feature_legacy(&self,position:i64)->&'static str{
        if position<self.exons[0].0 || position>self.exons[self.exons.len()-1].1{return "intergenic";}
        if self.exons.iter().any(|&(s,e)|s<position && position<e){
            if position<=self.cds_start{return if self.reverse{"3utr"}else{"5utr"};}
            if position>self.cds_end{return if self.reverse{"5utr"}else{"3utr"};}
            "coding"
        }else{"intron"}
    }
    fn nearest_base(&self,position:i64,maximum_distance:i64,coding_only:bool)->Option<(i64,i64)>{
        if maximum_distance<0{return None;}
        let intervals=if coding_only{&self.coding}else{&self.exons};
        let mut best:Option<i64>=None;
        for &(start,end) in intervals{
            let base=position.max(start+1).min(end);
            if base.abs_diff(position)>maximum_distance as u64{continue;}
            if best.map(|old|base.abs_diff(position)<old.abs_diff(position) || (base.abs_diff(position)==old.abs_diff(position) && base>old)).unwrap_or(true){best=Some(base);}
        }
        best.map(|base|(base,if coding_only{self.cds_index(base).unwrap()}else{self.cdna_index(base).unwrap()}))
    }
}
pub fn register(m:&Bound<'_,PyModule>)->PyResult<()>{m.add_class::<TranscriptMap>()?;Ok(())}
