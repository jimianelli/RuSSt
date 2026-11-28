//! Central differences of native reverse gradients in feasible coordinates.
use crate::cod_gradient;
use std::{slice, thread};

const SLOTS: usize = 207;

fn columns(
    data: &[f64],
    p: &[f64],
    controls: &[f64],
    basis: &[f64],
    steps: &[f64],
    workers: usize,
    out: &mut [f64],
) -> Result<(), &'static str> {
    let n = steps.len();
    let active: Vec<_> = (0..SLOTS)
        .filter(|&i| basis.chunks_exact(SLOTS).any(|v| v[i] != 0.0))
        .collect();
    let fill = |first: usize, block: &mut [f64]| -> Result<(), &'static str> {
        let mut probe = p.to_vec();
        for (offset, column) in block.chunks_exact_mut(n).enumerate() {
            let j = first + offset;
            let h = steps[j];
            let direction = &basis[j * SLOTS..(j + 1) * SLOTS];
            for &i in &active {
                probe[i] = p[i] + h * direction[i];
            }
            let (_, above, _) = cod_gradient::gradient_active(data, &probe, controls, &active)?;
            for &i in &active {
                probe[i] = p[i] - h * direction[i];
            }
            let (_, below, _) = cod_gradient::gradient_active(data, &probe, controls, &active)?;
            for (row, v) in basis.chunks_exact(SLOTS).enumerate() {
                column[row] = active.iter().map(|&i| v[i] * (above[i] - below[i]))
                    .sum::<f64>() / (2.0 * h);
            }
        }
        Ok(())
    };

    if workers == 1 || n == 1 {
        return fill(0, out);
    }
    let chunk_columns = (n + workers - 1) / workers;
    thread::scope(|scope| {
        let mut blocks = out.chunks_mut(chunk_columns * n).enumerate();
        let (_, first) = blocks.next().expect("at least one Hessian column");
        let handles: Vec<_> = blocks.map(|(block, values)| {
            let fill = &fill;
            scope.spawn(move || fill(block * chunk_columns, values))
        }).collect();
        let first_result = fill(0, first);
        for handle in handles {
            handle.join().map_err(|_| "Hessian worker failed")??;
        }
        first_result
    })
}

/// # Safety
/// R supplies n packet values, 207 parameters, 9 controls, k*207
/// column-major basis values, k positive steps and k*k output values.
#[no_mangle]
pub unsafe extern "C" fn russt_cod_hessian(
    n: *const i32, data: *const f64, p: *const f64, controls: *const f64,
    k: *const i32, basis: *const f64, steps: *const f64, workers: *mut i32,
    out: *mut f64, status: *mut i32,
) {
    *status = 1;
    if *n < 3 || !(1..=SLOTS as i32).contains(&*k) || !(1..=16).contains(&*workers) {
        return;
    }
    let result = std::panic::catch_unwind(|| {
        let k = *k as usize;
        let basis = slice::from_raw_parts(basis, k * SLOTS);
        let steps = slice::from_raw_parts(steps, k);
        if basis.iter().any(|v| !v.is_finite()) || steps.iter().any(|h| !h.is_finite() || *h <= 0.0) {
            return Err("Hessian basis or steps");
        }
        let available = thread::available_parallelism().map_or(1, |count| count.get());
        let limit = (*workers as usize).min(available).min(k);
        let out = slice::from_raw_parts_mut(out, k * k);
        columns(
            slice::from_raw_parts(data, *n as usize), slice::from_raw_parts(p, SLOTS),
            slice::from_raw_parts(controls, 9), basis, steps, limit, out,
        )?;
        if out.iter().any(|v| !v.is_finite()) {
            return Err("nonfinite Hessian");
        }
        *workers = limit as i32;
        Ok(())
    });
    *status = match result {
        Ok(Ok(())) => 0,
        Ok(Err(_)) => 1,
        Err(_) => 2,
    };
}
