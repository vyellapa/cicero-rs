//! CICERO evidence kernel. Retains the legacy evidence rules.
mod evidence;
mod indexes;
mod legacy_order;
mod transcripts;
mod frame_transcripts;
use std::collections::HashMap;
use pyo3::prelude::*;
use pyo3::exceptions::PyRuntimeError;
use rust_htslib::{bam, faidx};
use rust_htslib::bam::{Read, record::{Aux, Cigar}};

type Raw = HashMap<i64, [u64; 5]>;
fn err(e: impl std::fmt::Display) -> PyErr { PyRuntimeError::new_err(e.to_string()) }
fn operations(record: &bam::Record) -> Vec<(u8, usize)> {
    record.cigar().iter().map(|c| (c.char() as u8, c.len() as usize)).collect()
}
fn legacy_end(record: &bam::Record) -> i64 {
    record.pos() + record.cigar().iter().map(|c| match c {
        Cigar::Match(n) | Cigar::Del(n) | Cigar::RefSkip(n) => i64::from(*n), _ => 0,
    }).sum::<i64>()
}
fn clipped_quality(qual: &[u8], len: usize, left: bool) -> bool {
    if len == 0 { return false; }
    let clip = if left { &qual[..len.min(qual.len())] } else { &qual[qual.len().saturating_sub(len)..] };
    clip.iter().filter(|q| **q >= 20).count() * 100 > (len - 1) * 80
}
fn subseq(seq: &[u8], start: usize, length: usize) -> &[u8] {
    &seq[start.min(seq.len())..start.saturating_add(length).min(seq.len())]
}
fn md_base(c: u8) -> bool { matches!(c.to_ascii_uppercase(), b'G'|b'A'|b'T'|b'C'|b'N') }
fn valid(record: &bam::Record, fasta: &faidx::Reader, chrom: &str, ops: &[(u8,usize)]) -> Result<bool, String> {
    let md = match record.aux(b"MD") { Ok(Aux::String(s)) => s, _ => "" };
    if !md.is_empty() && md != "0" && md.bytes().all(|b| b.is_ascii_digit()) &&
        ops.iter().all(|(c,_)| matches!(c,b'M'|b'I'|b'S'|b'H')) &&
        md.parse::<usize>().ok() == Some(ops.iter().filter(|(c,_)| *c == b'M').map(|(_,n)| *n).sum()) {
        return Ok(true);
    }
    let query = record.seq().as_bytes();
    let dna = if md.is_empty() || md == "0" {
        let end = legacy_end(record);
        if end <= record.pos() { Vec::new() }
        else { fasta.fetch_seq(chrom, record.pos() as usize, end as usize - 1).map_err(|e| e.to_string())? }
    } else {
        let mut sequence = Vec::new();
        let mut offset = 0usize;
        for &(op,n) in ops {
            if op == b'M' { sequence.extend_from_slice(subseq(&query,offset,n)); offset += n; }
            else if matches!(op,b'I'|b'S') { offset += n; }
        }
        let bytes = md.as_bytes();
        let mut dna = Vec::new();
        let (mut i,mut offset) = (0usize,0usize);
        while i < bytes.len() {
            if bytes[i].is_ascii_digit() {
                let start = i;
                while i < bytes.len() && bytes[i].is_ascii_digit() { i+=1; }
                let n = std::str::from_utf8(&bytes[start..i]).unwrap().parse::<usize>().map_err(|e|e.to_string())?;
                dna.extend_from_slice(subseq(&sequence,offset,n)); offset=offset.saturating_add(n);
            } else if bytes[i] == b'^' && i+1 < bytes.len() && md_base(bytes[i+1]) {
                i+=1; let start = i;
                while i < bytes.len() && md_base(bytes[i]) { i+=1; }
                dna.extend_from_slice(&bytes[start..i]);
            } else if md_base(bytes[i]) {
                let start = i;
                while i < bytes.len() && md_base(bytes[i]) { i+=1; }
                dna.extend_from_slice(&bytes[start..i]); offset=offset.saturating_add(i-start);
            } else { i+=1; }
        }
        dna
    };
    let dna: Vec<u8> = dna.into_iter().map(|c|c.to_ascii_uppercase()).collect();
    let mut reference = Vec::new();
    let mut ref_offset = 0usize;
    for &(op,n) in ops {
        match op {
            b'I'|b'S' => reference.resize(reference.len()+n,b'-'),
            b'H' => {},
            b'P' => reference.resize(reference.len()+n,b'*'),
            _ => { reference.extend_from_slice(subseq(&dna,ref_offset,n)); ref_offset=ref_offset.saturating_add(n); }
        }
    }
    let first = if ops.first().map(|x|x.0)==Some(b'S') {ops[0].1} else {0};
    let stop = reference.len() as i64 - if ops.last().map(|x|x.0)==Some(b'S') {ops.last().unwrap().1 as i64} else {0};
    let qualities = record.qual();
    let (mut column,mut query_offset,mut quality_offset,mut matches,mut aligned) = (0usize,0usize,0usize,0usize,0usize);
    for &(op,n) in ops {
        if op==b'H' { continue; }
        let lo = first.max(column) as i64;
        let hi = stop.min((column+n) as i64);
        if hi > lo {
            if matches!(op,b'M'|b'='|b'X') {
                for i in lo as usize..hi as usize {
                    if quality_offset < query.len() && qualities.get(quality_offset).copied().unwrap_or(255) >= 20 {
                        let q = query_offset+i-column;
                        aligned+=1;
                        if q<query.len() && reference.get(i)==query.get(q) {matches+=1;}
                    }
                    quality_offset+=1;
                }
            } else if matches!(op,b'I'|b'S'|b'P') { quality_offset+=(hi-lo) as usize; }
        }
        column+=n;
        if matches!(op,b'M'|b'I'|b'S'|b'='|b'X') {query_offset+=n;}
        if column as i64 >= stop {break;}
    }
    Ok(if aligned<20 {aligned-matches<=1} else {matches*100>=aligned*80})
}

#[pyclass(unsendable)]
struct Scanner { bam: bam::IndexedReader, fasta: faidx::Reader }
#[pymethods]
impl Scanner {
    #[new]
    fn new(bam: &str, fasta: &str) -> PyResult<Self> {
        Ok(Self{bam:bam::IndexedReader::from_path(bam).map_err(err)?, fasta:faidx::Reader::from_path(fasta).map_err(err)?})
    }
    fn scan(&mut self, chrom: &str, start: i64, end: i64, first_window: bool, paired: bool, min_clip: usize) -> PyResult<(Raw,Raw)> {
        self.bam.fetch((chrom,(start-1).max(0),end)).map_err(err)?;
        let (mut plus,mut minus)=(Raw::new(),Raw::new());
        let mut r = bam::Record::new();
        while let Some(result)=self.bam.read(&mut r) {
            result.map_err(err)?;
            if (!first_window && r.pos()<start-1) || (paired && r.mpos()==0) || r.is_duplicate() || r.pos()<0 || r.is_unmapped() || r.seq_len()==0 {continue;}
            let cv=r.cigar();
            let (left,right)=(matches!(cv.iter().next(),Some(Cigar::SoftClip(_))),matches!(cv.iter().last(),Some(Cigar::SoftClip(_))));
            if !left && !right {continue;}
            if paired && r.is_proper_pair() && r.mpos()>=0 && !r.is_mate_unmapped() && r.mtid()!=r.tid() {continue;}
            let ops=operations(&r);
            let mut sides = Vec::with_capacity(4);
            if left && clipped_quality(r.qual(),ops[0].1,true) {
                sides.push((false,r.pos()+1,ops[0].1));
                if ops.len()>=4 && ops[0].1 >= min_clip.saturating_sub(3) && ops[1].0==b'M' && ops[1].1<=5 && ops[2].0==b'N' {
                    sides.push((false,r.pos()+1+(ops[1].1+ops[2].1) as i64,ops[0].1+ops[1].1));
                }
            }
            let n=ops.len();
            if right && clipped_quality(r.qual(),ops[n-1].1,false) {
                let stop=legacy_end(&r);
                sides.push((true,stop,ops[n-1].1));
                if n>=4 && ops[n-1].1>=min_clip.saturating_sub(3) && ops[n-2].0==b'M' && ops[n-2].1<=5 && ops[n-3].0==b'N' {
                    sides.push((true,stop-(ops[n-2].1+ops[n-3].1) as i64,ops[n-1].1+ops[n-2].1));
                }
            }
            sides.retain(|(_,_,n)|*n>=min_clip);
            if sides.is_empty() || !valid(&r,&self.fasta,chrom,&ops).map_err(err)? {continue;}
            for (positive,pos,len) in sides {
                let raw=if positive {&mut plus} else {&mut minus};
                let v=raw.entry(pos).or_insert([0;5]);
                v[0]+=1;v[1]+=len as u64;v[if r.is_reverse(){3}else{2}]+=1;
                if len>=20 {v[4]+=len as u64;}
            }
        }
        Ok((plus,minus))
    }
    fn depth(&mut self, chrom: &str, mut positions: Vec<i64>) -> PyResult<HashMap<i64,(i64,i64)>> {
        positions.sort_unstable();positions.dedup();
        let mut output=HashMap::new();
        let mut first=0;
        while first<positions.len() {
            let mut stop=first+1;
            while stop<positions.len() && positions[stop]-positions[stop-1]<=50000 && positions[stop]-positions[first]<=5000000 {stop+=1;}
            let sites=&positions[first..stop];
            self.bam.fetch((chrom,(sites[0]-1).max(0),sites[sites.len()-1])).map_err(err)?;
            let mut plus=vec![0i64;sites.len()+1];let mut minus=plus.clone();
            let mut r=bam::Record::new();
            while let Some(result)=self.bam.read(&mut r) {
                result.map_err(err)?;
                if r.pos()<0 || r.is_unmapped() {continue;}
                let lo=sites.partition_point(|p| *p<r.pos()+1);
                let end=legacy_end(&r);
                let hi=sites.partition_point(|p|*p<=end);
                if lo<hi {let events=if r.is_reverse(){&mut minus}else{&mut plus};events[lo]+=1;events[hi]-=1;}
            }
            let (mut p,mut n)=(0,0);
            for (i,&site) in sites.iter().enumerate() {p+=plus[i];n+=minus[i];output.insert(site,(p,n));}
            first=stop;
        }
        Ok(output)
    }
    fn genes(&mut self,chrom: &str,genes:Vec<(usize,i64,i64)>) -> PyResult<Vec<(usize,i64)>> {
        if genes.is_empty() {return Ok(Vec::new());}
        let lo=genes.iter().map(|g|g.1).min().unwrap();
        let hi=genes.iter().map(|g|g.2).max().unwrap();
        self.bam.fetch((chrom,(lo-1).max(0),hi)).map_err(err)?;
        let(mut starts,mut ends)=(Vec::new(),Vec::new());
        let mut r=bam::Record::new();
        while let Some(result)=self.bam.read(&mut r) {
            result.map_err(err)?;
            if r.flags()&(0x400|0x4)!=0 {continue;}
            starts.push(r.pos()+1);ends.push(legacy_end(&r));
        }
        starts.sort_unstable();ends.sort_unstable();
        Ok(genes.into_iter().map(|(i,start,end)|(i,starts.partition_point(|s|*s<=end) as i64-ends.partition_point(|e|*e<start) as i64)).collect())
    }
}
#[pymodule]
fn cicero_rust_scan(m: &Bound<'_,PyModule>) -> PyResult<()> {
    m.add_class::<Scanner>()?;
    evidence::register(m)?;
    indexes::register(m)?;
    legacy_order::register(m)?;
    transcripts::register(m)?;
    frame_transcripts::register(m)?;
    m.add("RUST_HTSLIB_VERSION","1.0.1")?;
    Ok(())
}
