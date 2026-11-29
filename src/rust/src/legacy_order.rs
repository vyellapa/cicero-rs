//! Reproduce the frozen Perl 5.10 seed-zero hash encounter order for contigs.
//! Mapping deduplication runs before secondary-site rejection, so this order
//! can affect which contig survives. No Perl runtime is used here.
use std::collections::HashSet;
use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

fn hash(bytes:&[u8])->u32 {
    let mut h=0u32;
    for &b in bytes {
        h=h.wrapping_add(u32::from(b));
        h=h.wrapping_add(h<<10);
        h^=h>>6;
    }
    h=h.wrapping_add(h<<3);
    h^=h>>11;
    h.wrapping_add(h<<15)
}

fn pass(keys:&[String],order:Vec<usize>)->PyResult<Vec<usize>> {
    let hashes:Vec<u32>=keys.iter().map(|key|hash(key.as_bytes())).collect();
    let mut buckets:Vec<Vec<usize>>=vec![Vec::new();8];
    let mut seen=HashSet::new();
    for i in order {
        if !seen.insert(keys[i].as_str()){continue;}
        let b=hashes[i] as usize&(buckets.len()-1);
        let old_length=buckets[b].len();
        buckets[b].insert(0,i);
        // Perl grows only when insertion collides. Moving entries into the
        // upper half reverses their chain; lower-half entries retain order.
        if old_length>0 && (seen.len()>buckets.len()-1 || old_length>14) {
            let size=buckets.len();
            let old=std::mem::replace(&mut buckets,vec![Vec::new();size*2]);
            for (b,chain) in old.into_iter().enumerate() {
                for id in chain {
                    if hashes[id] as usize&size==0 {buckets[b].push(id);}
                    else {buckets[b+size].insert(0,id);}
                }
            }
            if buckets.iter().any(|chain|chain.len()>14) {
                return Err(PyValueError::new_err("Pathological legacy hash rehash is not reproducible with seed zero"));
            }
        }
    }
    Ok(buckets.into_iter().flatten().collect())
}

#[pyfunction]
#[pyo3(signature=(keys,copies=1))]
fn legacy_hash_order(keys:Vec<String>,copies:u8)->PyResult<Vec<String>> {
    let mut order=(0..keys.len()).collect();
    for _ in 0..=copies {order=pass(&keys,order)?;}
    Ok(order.into_iter().map(|i|keys[i].clone()).collect())
}

pub fn register(module:&Bound<'_,PyModule>)->PyResult<()> {
    module.add_function(wrap_pyfunction!(legacy_hash_order,module)?)
}
