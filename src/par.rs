//! An ordered parallel map: jobs read on one thread, worked on by several,
//! their results handed on in the order the jobs came, with a bounded
//! number in flight (so memory stays bounded however uneven the jobs).

use anyhow::{Result, anyhow};
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{channel, sync_channel};
use std::sync::{Arc, Condvar, Mutex, PoisonError};

/// Byte buffers handed back to be used again (chunks once written, output
/// buffers once copied out), so a steady stream allocates nothing and
/// touches no fresh pages: freed buffers of a megabyte go back to the
/// system, and each page of a new one costs a fault.
#[derive(Default)]
pub(crate) struct Pool(Mutex<Vec<Vec<u8>>>);

impl Pool {
    /// At most this many buffers are kept.
    const KEEP: usize = 256;

    /// A buffer handed back earlier (its contents left as they were), or a
    /// new one.
    pub(crate) fn get(&self) -> Vec<u8> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner).pop().unwrap_or_default()
    }

    /// An empty buffer (cleared).
    pub(crate) fn get_empty(&self) -> Vec<u8> {
        let mut v = self.get();
        v.clear();
        v
    }

    /// Hands `v` back.
    pub(crate) fn put(&self, v: Vec<u8>) {
        if v.capacity() == 0 {
            return;
        }
        let mut p = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        if p.len() < Self::KEEP {
            p.push(v);
        }
    }
}

/// Runs `work` on each job `next` gives, on one thread per state in
/// `states`, and hands the results to `sink` in job order. The first error
/// (from reading, a job or the sink, in job order) stops it and is
/// returned.
pub fn ordered_map<J, R, W>(
    mut states: Vec<W>,
    mut next: impl FnMut() -> Result<Option<J>> + Send,
    work: impl Fn(&mut W, J) -> Result<R> + Sync,
    mut sink: impl FnMut(R) -> Result<()>,
) -> Result<Vec<W>>
where
    J: Send,
    R: Send,
    W: Send,
{
    if states.len() <= 1 {
        let mut w = states.pop().ok_or_else(|| anyhow!("no worker"))?;
        while let Some(j) = next()? {
            sink(work(&mut w, j)?)?;
        }
        return Ok(vec![w]);
    }
    let n = states.len();
    let in_flight = 4 * n as u64;
    // jobs handed out and results taken, so the reader waits for the sink
    let gate = Arc::new((Mutex::new(0u64), Condvar::new()));
    let stop = Arc::new(AtomicBool::new(false));
    std::thread::scope(|s| {
        let (job_tx, job_rx) = sync_channel::<(u64, J)>(2 * n);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (res_tx, res_rx) = channel::<(u64, Result<R>)>();
        let reader = {
            let (gate, stop) = (Arc::clone(&gate), Arc::clone(&stop));
            s.spawn(move || -> Result<()> {
                let mut seq = 0u64;
                loop {
                    {
                        let (m, cv) = &*gate;
                        let mut taken = m.lock().unwrap_or_else(PoisonError::into_inner);
                        while seq >= *taken + in_flight && !stop.load(Ordering::Relaxed) {
                            taken = cv.wait(taken).unwrap_or_else(PoisonError::into_inner);
                        }
                    }
                    if stop.load(Ordering::Relaxed) {
                        return Ok(());
                    }
                    let Some(j) = next()? else { return Ok(()) };
                    if job_tx.send((seq, j)).is_err() {
                        return Ok(());
                    }
                    seq += 1;
                }
            })
        };
        let workers: Vec<_> = states
            .drain(..)
            .map(|mut w| {
                let (rx, tx, work) = (Arc::clone(&job_rx), res_tx.clone(), &work);
                s.spawn(move || {
                    loop {
                        let job = rx.lock().unwrap_or_else(PoisonError::into_inner).recv();
                        let Ok((seq, j)) = job else { break };
                        if tx.send((seq, work(&mut w, j))).is_err() {
                            break;
                        }
                    }
                    w
                })
            })
            .collect();
        drop(res_tx);
        drop(job_rx);
        let mut pending = BTreeMap::new();
        let mut want = 0u64;
        let mut err = None;
        'recv: for (seq, r) in res_rx.iter() {
            pending.insert(seq, r);
            while let Some(r) = pending.remove(&want) {
                want += 1;
                {
                    let (m, cv) = &*gate;
                    *m.lock().unwrap_or_else(PoisonError::into_inner) = want;
                    cv.notify_all();
                }
                if let Err(e) = r.and_then(&mut sink) {
                    err = Some(e);
                    break 'recv;
                }
            }
        }
        if err.is_some() {
            stop.store(true, Ordering::Relaxed);
            gate.1.notify_all();
        }
        // dropping the receiver makes the workers' sends fail, so they stop
        drop(res_rx);
        let states: Vec<W> = workers.into_iter().map(|h| h.join().expect("worker panicked")).collect();
        let read = reader.join().expect("reader panicked");
        match err {
            Some(e) => Err(e),
            None => read.map(|_| states),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn results_come_in_order() {
        for threads in [1, 2, 7] {
            let mut i = 0;
            let mut got = Vec::new();
            ordered_map(
                vec![(); threads],
                || {
                    i += 1;
                    Ok((i <= 500).then_some(i))
                },
                |_, j: i32| {
                    // uneven work
                    std::thread::sleep(std::time::Duration::from_micros((j % 7) as u64 * 50));
                    Ok(j * 2)
                },
                |r| {
                    got.push(r);
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(got, (1..=500).map(|j| j * 2).collect::<Vec<_>>(), "{threads} threads");
        }
    }

    #[test]
    fn the_first_error_in_order_stops_it() {
        let mut i = 0;
        let mut got = Vec::new();
        let e = ordered_map(
            vec![(); 4],
            || {
                i += 1;
                Ok((i <= 1000).then_some(i))
            },
            |_, j: i32| if j == 300 { Err(anyhow!("job 300")) } else { Ok(j) },
            |r| {
                got.push(r);
                Ok(())
            },
        )
        .unwrap_err();
        assert_eq!(e.to_string(), "job 300");
        assert_eq!(got, (1..300).collect::<Vec<_>>());
    }
}
