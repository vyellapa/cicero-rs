//! Compact, lazy codon-map calculations compatible with RefFlat2Genome.
//! Sequence bytes and exon prefix sums replace one hash map per genomic base.
use std::collections::HashSet;
use std::mem::size_of;
use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;
use rust_htslib::faidx;
use crate::transcripts::TranscriptMap;
use crate::err;

fn complement(base:u8)->u8 {
    let lower=base.is_ascii_lowercase();
    let value=match base.to_ascii_uppercase(){b'A'=>b'T',b'C'=>b'G',b'G'=>b'C',b'T'=>b'A',b'R'=>b'Y',b'Y'=>b'R',b'M'=>b'K',b'K'=>b'M',b'B'=>b'V',b'V'=>b'B',b'D'=>b'H',b'H'=>b'D',x=>x};
    if lower{value.to_ascii_lowercase()}else{value}
}
fn mask(base:u8)->u8{match base.to_ascii_uppercase(){
    b'T'|b'U'=>1,b'C'=>2,b'A'=>4,b'G'=>8,b'Y'=>3,b'W'=>5,b'K'=>9,b'M'=>6,b'S'=>10,b'R'=>12,
    b'H'=>7,b'B'=>11,b'D'=>13,b'V'=>14,b'N'|b'X'=>15,_=>0}}
fn codon(bases:&[u8])->u8{
    if bases.len()!=3{return b'X';}
    let masks=[mask(bases[0]),mask(bases[1]),mask(bases[2])];
    if masks.contains(&0){return b'X';}
    let table=b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    let mut amino=None;
    for a in 0..4 {if masks[0]&(1<<a)==0{continue;}
        for b in 0..4 {if masks[1]&(1<<b)==0{continue;}
            for c in 0..4 {if masks[2]&(1<<c)==0{continue;}
                let next=table[a*16+b*4+c];
                amino=Some(match amino{None=>next,Some(old) if old==next=>old,
                    Some(b'D'|b'N'|b'B') if matches!(next,b'D'|b'N')=>b'B',
                    Some(b'E'|b'Q'|b'Z') if matches!(next,b'E'|b'Q')=>b'Z',
                    _=>return b'X'});
            }
        }
    }
    amino.unwrap_or(b'X')
}
#[pyfunction]
#[pyo3(signature=(sequence,offset=0))]
fn translate(sequence:&str,offset:usize)->PyResult<String>{
    if !sequence.is_ascii(){return Err(PyValueError::new_err("Nucleotide sequence must be ASCII"));}
    let bytes=sequence.as_bytes();
    Ok(if offset>=bytes.len(){String::new()}else{bytes[offset..].chunks_exact(3).map(|c|codon(c) as char).collect()})
}

#[pyclass(unsendable)]
pub struct SequenceReader{fasta:faidx::Reader}
#[pymethods]
impl SequenceReader{
    #[new]fn new(path:&str)->PyResult<Self>{Ok(Self{fasta:faidx::Reader::from_path(path).map_err(err)?})}
    fn transcript(&self,chromosome:&str,exons:Vec<(i64,i64)>,strand:&str)->PyResult<String>{
        if !matches!(strand,"+"|"-") || exons.iter().any(|(s,e)|*s<0 || s>=e){return Err(PyValueError::new_err("Invalid transcript exons/strand"));}
        let mut sequence=Vec::new();
        for (start,end) in exons{
            let part=self.fasta.fetch_seq(chromosome,start as usize,end as usize-1).map_err(err)?;
            if part.len()!=(end-start) as usize{return Err(PyValueError::new_err("Transcript exon extends beyond FASTA sequence"));}
            sequence.extend(part);
        }
        if strand=="-"{sequence.reverse();sequence.iter_mut().for_each(|b|*b=complement(*b));}
        String::from_utf8(sequence).map_err(err)
    }
}

#[pyclass(frozen)]
#[derive(Clone)]
pub struct FrameBase{
    #[pyo3(get)] ref_base_num:i64,#[pyo3(get)] exon_number:usize,
    #[pyo3(get)] in_cds:bool,#[pyo3(get)] in_utr:Option<u8>,
    #[pyo3(get)] codon_number:Option<i64>,#[pyo3(get)] codon_base:Option<i64>,
    #[pyo3(get)] coding_base_number:Option<i64>,#[pyo3(get)] aa:Option<String>,
    #[pyo3(get)] ref_base_genome:Option<String>,#[pyo3(get)] ref_base_transcript:Option<String>,
}
#[pyclass(frozen)]
pub struct FrameTranscript{
    map:TranscriptMap,sequence:Vec<u8>,amino:Vec<u8>,coding_start:i64,phase:i64,
    stop_end:Option<i64>,status:i32,reverse:bool,translated:String,
}
impl FrameTranscript{
    fn base(&self,index:i64)->Option<FrameBase>{
        let position=self.map.cdna_position(index)?;
        let in_cds=index>=self.coding_start;
        let in_utr=if self.stop_end.map(|end|index>=end).unwrap_or(false){Some(3)}else if !in_cds{Some(5)}else{None};
        let codon_number=if index<self.phase{None}else{Some((index-self.phase)/3+1-self.coding_start/3)};
        let codon_base=codon_number.map(|_|(index-self.phase)%3+1);
        let coding_base_number=if in_cds && in_utr!=Some(3) && index>=self.phase{Some(index-self.coding_start+1)}else{None};
        let aa=if index>=self.phase{self.amino.get(((index-self.phase)/3) as usize).map(|a|(*a as char).to_string())}else{None};
        let raw=if aa.is_some(){Some(self.sequence[index as usize])}else{None};
        Some(FrameBase{ref_base_num:position,exon_number:self.map.exon_number(position).unwrap(),in_cds,in_utr,
            codon_number,codon_base,coding_base_number,aa,
            ref_base_genome:raw.map(|b|(if self.reverse{complement(b)}else{b} as char).to_string()),
            ref_base_transcript:raw.map(|b|(b as char).to_string())})
    }
}
#[pymethods]
impl FrameTranscript{
    #[new]
    #[pyo3(signature=(exons,cds_start,cds_end,strand,sequence,protein=None,mapping_count=1))]
    fn new(exons:Vec<(i64,i64)>,cds_start:i64,cds_end:i64,strand:&str,sequence:&str,protein:Option<&str>,mapping_count:usize)->PyResult<Self>{
        let map=TranscriptMap::new(exons,cds_start,cds_end,strand)?;
        if !sequence.is_ascii() || sequence.len()!=map.length() as usize{return Err(PyValueError::new_err("Oriented transcript sequence must match exon length"));}
        let coding_start=map.cdna_index(if strand=="+"{cds_start+1}else{cds_end}).unwrap_or(map.length());
        let phase=coding_start%3;
        let amino:Vec<u8>=sequence.as_bytes()[phase as usize..].chunks_exact(3).map(codon).collect();
        let first=(coding_start-phase) as usize/3;
        let tail=amino.get(first..).unwrap_or(&[]);
        let stop=tail.iter().position(|a|*a==b'*');
        let translated:String=tail[..stop.unwrap_or(tail.len())].iter().map(|a|*a as char).collect();
        let stop_end=stop.map(|index|coding_start+(index as i64+1)*3);
        let status=if map.cdna_index(cds_start+1).is_none(){-6}else{
            match protein.filter(|p|!p.is_empty()){
                None=>-1,Some(p) if p==translated=>1,
                Some(p) if p.len()==translated.len()=>{
                    let mismatches=p.bytes().zip(translated.bytes()).filter(|(a,b)|a!=b).count();
                    if mismatches as f64/p.len() as f64>=0.04{-3}else{-2}
                },
                Some(p) if p.contains(&translated)=>2,
                Some(_)=>if mapping_count==1{-4}else{-5},
            }
        };
        Ok(Self{map,sequence:sequence.as_bytes().to_vec(),amino,coding_start,phase,stop_end,status,reverse:strand=="-",translated})
    }
    #[getter]fn status(&self)->i32{self.status}
    #[getter]fn length(&self)->i64{self.map.length()}
    #[getter]fn translated(&self)->&str{&self.translated}
    #[getter]fn nbytes(&self)->usize{size_of::<Self>()+self.map.nbytes()+self.sequence.capacity()+self.amino.capacity()+self.translated.capacity()}
    fn entry(&self,index:i64)->Option<FrameBase>{self.base(index)}
    fn entry_at(&self,position:i64)->Option<(i64,FrameBase)>{let i=self.map.cdna_index(position)?;Some((i,self.base(i)?))}
    fn seek(&self,position:i64,direction:i64,maximum_distance:i64)->PyResult<Option<(i64,FrameBase)>>{
        if !matches!(direction,-1|1) || maximum_distance<0{return Err(PyValueError::new_err("Invalid transcript seek direction/distance"));}
        let mut best=None;
        // One comparison per exon, rather than one hash lookup per intronic bp.
        for &(start,end) in &self.map.exons{
            let candidate=if direction>0{position.max(start+1)}else{position.min(end)};
            if candidate<start+1 || candidate>end || candidate.abs_diff(position)>maximum_distance as u64{continue;}
            if best.map(|old:i64|candidate.abs_diff(position)<old.abs_diff(position)).unwrap_or(true){best=Some(candidate);}
        }
        Ok(best.and_then(|p|self.entry_at(p)))
    }
    fn nearest_entry(&self,position:i64,maximum_distance:i64)->PyResult<Option<(i64,FrameBase)>>{
        let plus=self.seek(position,1,maximum_distance)?;
        let minus=self.seek(position,-1,maximum_distance)?;
        Ok(match (plus,minus){(None,m)=>m,(p,None)=>p,(Some(p),Some(m))=>{
            if p.1.ref_base_num.abs_diff(position)<=m.1.ref_base_num.abs_diff(position){Some(p)}else{Some(m)}
        }})
    }
    #[getter]fn last_coding_base_number(&self)->Option<i64>{
        let end=self.stop_end.unwrap_or(self.map.length()).min(self.map.length());
        if end>self.coding_start{Some(end-self.coding_start)}else{None}
    }
    #[pyo3(signature=(index,length,direction,utr_wiggle=3))]
    fn fragment(&self,index:i64,length:usize,direction:i64,utr_wiggle:usize)->PyResult<(String,usize,bool)>{
        if self.base(index).is_none() || length==0 || !matches!(direction,-1|1){return Err(PyValueError::new_err("Invalid fragment position/length/direction"));}
        let(mut i,mut wiggle,mut all_utr3)=(index,utr_wiggle,true);
        let(mut seen,mut utr,mut aa)=(HashSet::new(),HashSet::new(),Vec::new());
        while let Some(base)=self.base(i){
            let number=match base.codon_number{Some(n)=>n,None=>break};
            match base.in_utr{Some(3)=>{utr.insert(number);},Some(5)=>{utr.insert(number);all_utr3=false;},_=>{wiggle=0;all_utr3=false;}}
            if !seen.contains(&number){
                let amino=match base.aa{Some(a)=>a.as_bytes()[0],None=>break};
                if wiggle>0{wiggle-=1;}else{
                    aa.push(amino);
                    if aa.len()==length{break;}
                }
                seen.insert(number);
            }
            i+=direction;
        }
        if direction<0{aa.reverse();}
        Ok((String::from_utf8(aa).unwrap(),utr.len(),all_utr3))
    }
    #[pyo3(signature=(frame,index,length=10,direction=1,utr_wiggle=3))]
    fn exact_anchor(&self,frame:&str,index:i64,mut length:usize,direction:i64,utr_wiggle:usize)->PyResult<(i64,String,Option<String>,usize,bool)>{
        if !frame.is_ascii(){return Err(PyValueError::new_err("Peptide frame must be ASCII"));}
        let mut last=0;
        loop{
            let(fragment,utr,all_utr3)=self.fragment(index,length,direction,utr_wiggle)?;
            if all_utr3{return Ok((-1,fragment,None,utr,true));}
            if fragment.is_empty(){return Ok((-1,fragment,Some(format!("no_{}stream_AA",if direction>0{"down"}else{"up"})),utr,false));}
            if fragment.len()<=last{return Ok((-1,fragment,Some("short_upstream_AA_and_cannot_expand".into()),utr,false));}
            last=fragment.len();
            match frame.find(&fragment){
                None=>return Ok((-1,fragment,None,utr,false)),
                Some(index)=>if frame[index+1..].contains(&fragment){length+=1;}else{return Ok((index as i64,fragment,None,utr,false));}
            }
        }
    }
}
pub fn register(m:&Bound<'_,PyModule>)->PyResult<()>{
    m.add_function(wrap_pyfunction!(translate,m)?)?;
    m.add_class::<SequenceReader>()?;m.add_class::<FrameBase>()?;m.add_class::<FrameTranscript>()?;Ok(())
}
