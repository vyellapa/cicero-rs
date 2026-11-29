//! Immutable read windows and indexed evidence queries. Coordinates are explicit.
use std::mem::size_of;
use std::collections::{HashMap,HashSet};
use std::sync::Arc;
use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;
use rust_htslib::{bam::{self, Read},faidx};
use super::{err, legacy_end};

#[derive(Clone)]
struct Entry { start:i64, end:i64, ordinal:usize, id:usize }

#[pyclass(frozen)]
#[derive(Clone)]
pub struct IntervalIndex { entries:Vec<Entry>, maximum:Vec<i64>, closed:bool }
#[pymethods]
impl IntervalIndex {
    #[new]
    #[pyo3(signature=(intervals, closed=true))]
    fn new(intervals:Vec<(i64,i64,usize)>,closed:bool)->PyResult<Self>{
        if intervals.iter().any(|(s,e,_)|s>e){return Err(PyValueError::new_err("Interval start exceeds end"));}
        let mut entries:Vec<Entry>=intervals.into_iter().enumerate().map(|(ordinal,(start,end,id))|Entry{start,end,ordinal,id}).collect();
        entries.sort_unstable_by_key(|e|(e.start,e.ordinal));
        let(mut maximum,mut running)=(Vec::with_capacity(entries.len()),i64::MIN);
        for e in &entries {running=running.max(e.end);maximum.push(running);}
        Ok(Self{entries,maximum,closed})
    }
    fn query(&self,start:i64,end:i64)->Vec<usize>{
        if start>end || (!self.closed && start==end){return Vec::new();}
        let mut upper=self.entries.partition_point(|e|if self.closed{e.start<=end}else{e.start<end});
        let mut hits=Vec::new();
        while upper>0 {
            upper-=1;
            if if self.closed{self.maximum[upper]<start}else{self.maximum[upper]<=start}{break;}
            let e=&self.entries[upper];
            if if self.closed{e.end>=start}else{e.end>start}{hits.push((e.ordinal,e.id));}
        }
        hits.sort_unstable_by_key(|x|x.0);
        hits.into_iter().map(|x|x.1).collect()
    }
    fn covering(&self,start:i64,end:i64)->Vec<usize>{
        let mut upper=self.entries.partition_point(|e|e.start<=start);
        let mut hits=Vec::new();
        while upper>0 {
            upper-=1;
            if self.maximum[upper]<end {break;}
            let e=&self.entries[upper];
            if e.end>=end{hits.push((e.ordinal,e.id));}
        }
        hits.sort_unstable_by_key(|x|x.0);
        hits.into_iter().map(|x|x.1).collect()
    }
    #[getter]
    fn nbytes(&self)->usize{size_of::<Self>()+self.entries.capacity()*size_of::<Entry>()+self.maximum.capacity()*size_of::<i64>()}
}

fn fetch_end(r:&bam::Record)->i64{
    // HTSlib indexes placed-unmapped and zero-reference-length reads as 1 bp.
    if r.is_unmapped(){r.pos()+1}else{r.cigar().end_pos().max(r.pos()+1)}
}
fn passes(r:&bam::Record,exclude:u16,require:u16,mapq:u8)->bool{
    r.flags()&exclude==0 && r.flags()&require==require && r.mapq()>=mapq
}
fn record_bytes(r:&bam::Record)->usize{
    // Includes the BAM allocation capacity, not just its currently used bytes.
    size_of::<bam::Record>()+r.inner().m_data as usize+2*size_of::<usize>()
}

#[pyclass(frozen)]
#[derive(Clone)]
pub struct EvidenceRead { record:Arc<bam::Record>, chrom:Arc<str> }
#[pymethods]
impl EvidenceRead {
    #[getter] fn name(&self)->String{String::from_utf8_lossy(self.record.qname()).into_owned()}
    #[getter] fn flag(&self)->u16{self.record.flags()}
    #[getter] fn chrom(&self)->String{self.chrom.to_string()}
    #[getter] fn start0(&self)->i64{self.record.pos()}
    #[getter] fn end0(&self)->i64{fetch_end(&self.record)}
    #[getter] fn legacy_end1(&self)->i64{legacy_end(&self.record)}
    #[getter] fn mate_tid(&self)->i32{self.record.mtid()}
    #[getter] fn mate_start0(&self)->i64{self.record.mpos()}
    #[getter] fn template_length(&self)->i64{self.record.insert_size()}
    #[getter] fn mapping_quality(&self)->u8{self.record.mapq()}
    #[getter] fn sequence(&self)->String{String::from_utf8_lossy(&self.record.seq().as_bytes()).into_owned()}
    #[getter] fn qualities(&self)->Vec<u8>{self.record.qual().to_vec()}
    #[getter] fn cigar(&self)->Vec<(String,u32)>{self.record.cigar().iter().map(|c|(c.char().to_string(),c.len())).collect()}
    #[getter] fn nbytes(&self)->usize{size_of::<Self>()+record_bytes(&self.record)}
}

#[pyclass(frozen)]
#[derive(Clone)]
pub struct ReadWindow {
    reads:Vec<Arc<bam::Record>>, index:IntervalIndex, chrom:Arc<str>, start:i64,end:i64,
}
impl ReadWindow {
    fn build(reads:Vec<Arc<bam::Record>>,chrom:Arc<str>,start:i64,end:i64)->PyResult<Self>{
        let intervals=reads.iter().enumerate().map(|(i,r)|(r.pos(),fetch_end(r),i)).collect();
        Ok(Self{reads,index:IntervalIndex::new(intervals,false)?,chrom,start,end})
    }
    fn require_range(&self,start:i64,end:i64)->PyResult<()>{
        if start<self.start || end>self.end || start>end {return Err(PyValueError::new_err("Query lies outside cached read window"));}
        Ok(())
    }
}
#[pymethods]
impl ReadWindow {
    #[getter] fn start0(&self)->i64{self.start}
    #[getter] fn end0(&self)->i64{self.end}
    #[getter] fn count(&self)->usize{self.reads.len()}
    #[getter] fn nbytes(&self)->usize{
        // Shared records are charged in full to every entry: conservative when
        // raw and filtered windows share Arc allocations, safe on eviction.
        size_of::<Self>()+self.reads.capacity()*size_of::<Arc<bam::Record>>()+
            self.reads.iter().map(|r|record_bytes(r)).sum::<usize>()+self.index.nbytes()+self.chrom.len()
    }
    #[pyo3(signature=(start,end,exclude_flags=0,require_flags=0,min_mapq=0))]
    fn filtered(&self,start:i64,end:i64,exclude_flags:u16,require_flags:u16,min_mapq:u8)->PyResult<Self>{
        self.require_range(start,end)?;
        let reads=self.index.query(start,end).into_iter().filter_map(|i|{
            let r=&self.reads[i];
            if passes(r,exclude_flags,require_flags,min_mapq){Some(Arc::clone(r))}else{None}
        }).collect();
        Self::build(reads,Arc::clone(&self.chrom),start,end)
    }
    fn records(&self,start:i64,end:i64)->PyResult<Vec<EvidenceRead>>{
        self.require_range(start,end)?;
        Ok(self.index.query(start,end).into_iter().map(|i|EvidenceRead{record:Arc::clone(&self.reads[i]),chrom:Arc::clone(&self.chrom)}).collect())
    }
    #[pyo3(signature=(exclude_flags=4,require_flags=0,min_mapq=0,legacy=true,drop_empty=true))]
    fn span_index(&self,exclude_flags:u16,require_flags:u16,min_mapq:u8,legacy:bool,drop_empty:bool)->SpanIndex{
        let(mut plus_start,mut plus_end,mut minus_start,mut minus_end)=(Vec::new(),Vec::new(),Vec::new(),Vec::new());
        for r in &self.reads {
            if !passes(r,exclude_flags,require_flags,min_mapq){continue;}
            let start=r.pos()+1;
            let end=if legacy{legacy_end(r)}else{fetch_end(r)};
            if drop_empty && end<start {continue;}
            if r.is_reverse(){minus_start.push(start);minus_end.push(end);}else{plus_start.push(start);plus_end.push(end);}
        }
        plus_start.sort_unstable();plus_end.sort_unstable();minus_start.sort_unstable();minus_end.sort_unstable();
        SpanIndex{plus_start,plus_end,minus_start,minus_end,start:self.start,end:self.end}
    }
}

#[pyclass(frozen)]
pub struct SpanIndex {plus_start:Vec<i64>,plus_end:Vec<i64>,minus_start:Vec<i64>,minus_end:Vec<i64>,start:i64,end:i64}
impl SpanIndex {
    fn count(starts:&[i64],ends:&[i64],start:i64,end:i64)->i64{
        starts.partition_point(|p|*p<=end) as i64-ends.partition_point(|p|*p<start) as i64
    }
}
#[pymethods]
impl SpanIndex {
    fn depths(&self,positions:Vec<i64>)->PyResult<Vec<(i64,i64)>>{
        if positions.iter().any(|p|*p<=self.start || *p>self.end){return Err(PyValueError::new_err("Depth position lies outside indexed window"));}
        Ok(positions.into_iter().map(|p|(Self::count(&self.plus_start,&self.plus_end,p,p),Self::count(&self.minus_start,&self.minus_end,p,p))).collect())
    }
    fn counts(&self,intervals:Vec<(i64,i64)>)->PyResult<Vec<i64>>{
        if intervals.iter().any(|(s,e)|*s<=self.start || *e>self.end || s>e){return Err(PyValueError::new_err("Count interval lies outside indexed window"));}
        Ok(intervals.into_iter().map(|(s,e)|Self::count(&self.plus_start,&self.plus_end,s,e)+Self::count(&self.minus_start,&self.minus_end,s,e)).collect())
    }
    #[getter] fn nbytes(&self)->usize{size_of::<Self>()+(self.plus_start.capacity()+self.plus_end.capacity()+self.minus_start.capacity()+self.minus_end.capacity())*size_of::<i64>()}
}

#[pyclass(unsendable)]
pub struct EvidenceReader { bam:bam::IndexedReader }
#[pymethods]
impl EvidenceReader {
    #[new] fn new(path:&str)->PyResult<Self>{Ok(Self{bam:bam::IndexedReader::from_path(path).map_err(err)?})}
    fn cached_window(&mut self,chrom:&str,start:i64,end:i64,max_bytes:usize)->PyResult<Option<ReadWindow>>{
        if max_bytes==0{return Ok(None);}
        if start<0 || start>end{return Err(PyValueError::new_err("Expected a nonnegative half-open interval"));}
        self.bam.fetch((chrom,start,end)).map_err(err)?;
        let mut reads=Vec::new();let mut r=bam::Record::new();let mut records_bytes=0usize;
        while let Some(result)=self.bam.read(&mut r){
            result.map_err(err)?;let read=Arc::new(r.clone());records_bytes+=record_bytes(&read);reads.push(read);
            let estimate=size_of::<ReadWindow>()+chrom.len()+records_bytes+reads.capacity()*size_of::<Arc<bam::Record>>()+reads.len()*(size_of::<Entry>()+size_of::<i64>());
            if estimate>max_bytes{return Ok(None);}
        }
        Ok(Some(ReadWindow::build(reads,Arc::from(chrom),start,end)?))
    }
    #[pyo3(signature=(chrom,position,maximum_span=None))]
    fn coverage_count(&mut self,chrom:&str,position:i64,maximum_span:Option<i64>)->PyResult<usize>{
        if position<1 || maximum_span.is_some_and(|n|n<0){return Err(PyValueError::new_err("Expected a positive position and nonnegative maximum span"));}
        self.bam.fetch((chrom,position-1,position)).map_err(err)?;
        let mut count=0usize;let mut r=bam::Record::new();
        while let Some(result)=self.bam.read(&mut r){
            result.map_err(err)?;
            let start=r.pos()+1;let end=legacy_end(&r);
            if start==0 || end==0 || maximum_span.is_some_and(|n|(start-end).abs()>n){continue;}
            count+=1;
        }
        Ok(count)
    }
    fn window(&mut self,chrom:&str,start:i64,end:i64)->PyResult<ReadWindow>{
        if start<0 || start>end{return Err(PyValueError::new_err("Expected a nonnegative half-open interval"));}
        self.bam.fetch((chrom,start,end)).map_err(err)?;
        let mut reads=Vec::new();let mut r=bam::Record::new();
        while let Some(result)=self.bam.read(&mut r){result.map_err(err)?;reads.push(Arc::new(r.clone()));}
        ReadWindow::build(reads,Arc::from(chrom),start,end)
    }
}

pub fn register(m:&Bound<'_,PyModule>)->PyResult<()>{
    m.add_class::<IntervalIndex>()?;m.add_class::<EvidenceRead>()?;m.add_class::<ReadWindow>()?;
    m.add_class::<SpanIndex>()?;m.add_class::<EvidenceReader>()?;
    m.add_class::<ReadSet>()?;m.add_class::<SoftClips>()?;m.add_class::<ReadSelector>()?;Ok(())
}


fn garbage(r:&bam::Record)->bool {
    let sequence=r.seq().as_bytes();
    let(mut total,mut run)=(0usize,0usize);
    for base in &sequence {
        if *base==b'N' {total+=1;run+=1;if run>=5{return true;}} else {run=0;}
    }
    total*10>sequence.len()*3
}
fn mate_start(r:&bam::Record)->i64{
    if r.mpos()<0 || r.is_mate_unmapped(){0}else{r.mpos()+1}
}
fn mate_end_legacy(r:&bam::Record)->i64{
    let insert=r.insert_size();if insert==0{return 0;}
    let ops=super::operations(r);
    // Bio::DB::Bam 1.35's /(\w)(\d+)/ regex adjusts I/D by the
    // FOLLOWING operation's length; preserve this historical duplicate key.
    let adjust:i64=ops.windows(2).map(|w|match w[0].0{b'I'=>w[1].1 as i64,b'D'=>-(w[1].1 as i64),_=>0}).sum();
    let mate=mate_start(r);let start=r.pos()+1;
    let length=if insert>0 {adjust+insert+start-mate}else{adjust+mate-(start+insert)};
    if length==0{0}else{mate+length-1}
}
fn whole_read_quality(r:&bam::Record)->bool{
    let q=r.qual();
    q.is_empty() || q.iter().filter(|x|**x>=20).count()*100>(q.len()-1)*80
}

#[pyclass(frozen)]
#[derive(Clone)]
pub struct ReadSet{reads:Vec<EvidenceRead>}
#[pymethods]
impl ReadSet{
    #[new]fn new()->Self{Self{reads:Vec::new()}}
    #[getter]fn count(&self)->usize{self.reads.len()}
    #[getter]fn nbytes(&self)->usize{
        size_of::<Self>()+self.reads.capacity()*size_of::<EvidenceRead>()+
            self.reads.iter().map(|r|record_bytes(&r.record)+r.chrom.len()).sum::<usize>()
    }
    #[getter]fn names(&self)->Vec<(String,u16)>{self.reads.iter().map(|r|(r.name(),r.flag())).collect()}
    fn concat(&self,other:PyRef<'_,ReadSet>)->Self{
        let mut reads=Vec::with_capacity(self.reads.len()+other.reads.len());
        reads.extend(self.reads.iter().cloned());reads.extend(other.reads.iter().cloned());Self{reads}
    }
    fn render(&self)->(String,Vec<(String,u16)>){
        let mut fasta=String::new();let mut selected=Vec::new();let mut seen=HashSet::new();
        let rate=if self.reads.len()>2000{2000.0/self.reads.len() as f64}else{1.0};
        let mut state=(100001u64<<16)|0x330e;
        for read in &self.reads{
            let r=&read.record;
            if r.flags()&0x200!=0{continue;}
            if rate<1.0{
                // Same srand(100001)/drand48 stream as the frozen Perl image.
                state=(0x5deece66du64.wrapping_mul(state)+0xb)&((1u64<<48)-1);
                if state as f64/(1u64<<48) as f64>rate{continue;}
            }
            let first=r.flags()&0x40!=0;let name=read.name();
            if !seen.insert((name.clone(),first)){continue;}
            let mut sequence=r.seq().as_bytes();
            if r.is_reverse(){
                sequence.reverse();
                for b in &mut sequence{*b=match *b{b'A'=>b'T',b'T'=>b'A',b'C'=>b'G',b'G'=>b'C',other=>other};}
            }
            fasta.push('>');fasta.push_str(&name);fasta.push_str(if first{".f\n"}else{".r\n"});
            fasta.push_str(&String::from_utf8_lossy(&sequence));fasta.push('\n');
            selected.push((name,r.flags()));
        }
        (fasta,selected)
    }
}

#[pyclass(frozen)]
pub struct SoftClips{reads:ReadSet,minimum_mate:i64,maximum_mate:i64,mate_strand:i8}
#[pymethods]
impl SoftClips{
    #[getter]fn reads(&self)->ReadSet{self.reads.clone()}
    #[getter]fn minimum_mate(&self)->i64{self.minimum_mate}
    #[getter]fn maximum_mate(&self)->i64{self.maximum_mate}
    #[getter]fn mate_strand(&self)->i8{self.mate_strand}
}

#[pyclass(unsendable)]
pub struct ReadSelector{fasta:faidx::Reader}
#[pymethods]
impl ReadSelector{
    #[new]fn new(fasta:&str)->PyResult<Self>{Ok(Self{fasta:faidx::Reader::from_path(fasta).map_err(err)?})}
    #[pyo3(signature=(window,site,clip,shift=3,minimum_length=5,paired=true,remove_duplicates=false,fix_short_splice=false))]
    fn soft_clips(&self,window:PyRef<'_,ReadWindow>,site:i64,clip:i8,shift:i64,minimum_length:usize,paired:bool,remove_duplicates:bool,fix_short_splice:bool)->PyResult<Option<SoftClips>>{
        if clip!=1 && clip!=-1{return Err(PyValueError::new_err("Clip direction must be -1 or 1"));}
        let shift=if shift==0{3}else{shift};let minimum_length=minimum_length.max(1);
        let(left,right)=(site-shift,site+shift);
        window.require_range((left-1).max(0),right)?;
        let(mut reads,mut pairs)=(Vec::new(),HashSet::new());
        let(mut min_mate,mut max_mate,mut plus,mut minus,mut max_clip)=(i64::MAX,0i64,0usize,0usize,0usize);
        for i in window.index.query((left-1).max(0),right){
            let r=&window.reads[i];
            if r.flags()&0x400!=0 || r.is_unmapped() || r.pos()<0 || legacy_end(r)==0 {continue;}
            let ops=super::operations(r);if ops.is_empty(){continue;}
            let left_clip=clip<0;
            let chosen=if left_clip{ops[0]}else{*ops.last().unwrap()};
            if chosen.0!=b'S' || chosen.1<3 {continue;}
            let mut position=if left_clip{r.pos()+1}else{legacy_end(r)};
            let boundary=position>=left && position<=right;
            if fix_short_splice{
                if legacy_end(r)<left || r.pos()+1>right || (!boundary && ops.len()<4){continue;}
            }else if !boundary || position>legacy_end(r) || position<r.pos()+1{continue;}
            if paired && mate_start(r)!=0 && r.flags()&1!=0 && r.mtid()!=r.tid(){continue;}
            if !super::clipped_quality(r.qual(),chosen.1,left_clip) || !super::valid(r,&self.fasta,&window.chrom,&ops).map_err(err)? || garbage(r){continue;}
            let mut length=chosen.1;
            if !boundary && ops.len()>=4{
                let n=ops.len();
                if left_clip && ops[1].0==b'M' && ops[1].1<=6 && ops[2].0==b'N' && ops[2].1>100{
                    position=r.pos()+1+ops[1].1 as i64-ops[2].1 as i64;length+=ops[1].1;
                }else if !left_clip && ops[n-2].0==b'M' && ops[n-2].1<=6 && ops[n-3].0==b'N' && ops[n-3].1>100{
                    position=legacy_end(r)-(ops[n-2].1+ops[n-3].1) as i64;length+=ops[n-2].1;
                }
                if position<left || position>right{continue;}
            }
            max_clip=max_clip.max(length);
            let key=(r.pos()+1,legacy_end(r),mate_start(r),mate_end_legacy(r),length);
            if remove_duplicates && !pairs.insert(key){continue;}
            if r.flags()&0x20!=0{minus+=1;}else{plus+=1;}
            let mate=mate_start(r);min_mate=min_mate.min(mate);max_mate=max_mate.max(mate);
            reads.push(EvidenceRead{record:Arc::clone(r),chrom:Arc::clone(&window.chrom)});
        }
        if max_clip<minimum_length{return Ok(None);}
        Ok(Some(SoftClips{reads:ReadSet{reads},minimum_mate:min_mate,maximum_mate:max_mate,mate_strand:if plus>minus{1}else{-1}}))
    }
    fn junctions(&self,window:PyRef<'_,ReadWindow>,site:i64,clip:i8,gap_size:i64)->PyResult<ReadSet>{
        let(left,right)=(site-15,site+15);window.require_range((left-1).max(0),right)?;
        let mut reads=Vec::new();
        for i in window.index.query((left-1).max(0),right){
            let r=&window.reads[i];
            if r.flags()&1==0 || r.flags()&(4|8|1024)!=0 {continue;}
            let ops=super::operations(r);if ops.len()<3 || !ops.iter().any(|x|x.0==b'N'){continue;}
            let mut position=r.pos()+1;let mut matched=false;
            for (j,&(op,length)) in ops.iter().enumerate(){
                if op!=b'N' || (j>0 && ops[j-1].1<=3) || ops.get(j+1).map(|x|x.1<=3).unwrap_or(true){position+=length as i64;continue;}
                let previous=if j==0{ops.len()-1}else{j-1};
                if ops[previous].0!=b'M' || ops[previous].1<=10 || ops[j+1].0!=b'M' || ops[j+1].1<=10 || (length as i64-gap_size).abs()>=10 {break;}
                let gap_end=position+length as i64;
                if (clip>0 && position>left && position<right) || (clip<0 && gap_end>left && gap_end<right){matched=true;break;}
                position+=length as i64;
            }
            if matched{reads.push(EvidenceRead{record:Arc::clone(r),chrom:Arc::clone(&window.chrom)});}
        }
        Ok(ReadSet{reads})
    }
    fn unmapped(&self,window:PyRef<'_,ReadWindow>,start0:i64,end0:i64,mate_start1:i64,mate_end1:i64,strand:i8)->PyResult<ReadSet>{
        window.require_range(start0,end0)?;let mut reads=Vec::new();
        for i in window.index.query(start0,end0){
            let r=&window.reads[i];
            if r.flags()&1==0 || r.flags()&4==0 || r.flags()&(8|1024)!=0{continue;}
            if (if r.flags()&32!=0{-1}else{1})!=strand {continue;}
            let mate=mate_start(r);
            if mate<mate_start1 || mate>mate_end1 || !whole_read_quality(r) || garbage(r){continue;}
            reads.push(EvidenceRead{record:Arc::clone(r),chrom:Arc::clone(&window.chrom)});
        }
        Ok(ReadSet{reads})
    }
    fn stream_mates(&self,mut reader:PyRefMut<'_,EvidenceReader>,chrom:&str,start0:i64,end0:i64,source:PyRef<'_,ReadSet>)->PyResult<ReadSet>{
        if start0<0 || start0>end0{return Err(PyValueError::new_err("Expected a nonnegative half-open interval"));}
        let mut wanted=HashMap::new();
        for read in &source.reads{wanted.insert(read.record.qname().to_vec(),read.record.flags()&0x40!=0);}
        reader.bam.fetch((chrom,start0,end0)).map_err(err)?;
        let mut reads=Vec::new();let mut r=bam::Record::new();let chrom:Arc<str>=Arc::from(chrom);
        while let Some(result)=reader.bam.read(&mut r){
            result.map_err(err)?;
            if r.flags()&1==0 || r.flags()&4!=0{continue;}
            if let Some(first)=wanted.get(r.qname()){
                if *first!=(r.flags()&0x40!=0) && !garbage(&r){reads.push(EvidenceRead{record:Arc::new(r.clone()),chrom:Arc::clone(&chrom)});}
            }
        }
        Ok(ReadSet{reads})
    }
    fn mates(&self,window:PyRef<'_,ReadWindow>,start0:i64,end0:i64,source:PyRef<'_,ReadSet>)->PyResult<ReadSet>{
        window.require_range(start0,end0)?;
        let mut wanted=HashMap::new();
        for read in &source.reads{wanted.insert(read.record.qname().to_vec(),read.record.flags()&0x40!=0);}
        let mut reads=Vec::new();
        for i in window.index.query(start0,end0){
            let r=&window.reads[i];
            if r.flags()&1==0 || r.flags()&4!=0 {continue;}
            if let Some(first)=wanted.get(r.qname()){
                if *first!=(r.flags()&0x40!=0) && !garbage(r){reads.push(EvidenceRead{record:Arc::clone(r),chrom:Arc::clone(&window.chrom)});}
            }
        }
        Ok(ReadSet{reads})
    }
}
