//! The inputs from R other than attributes: specs, controls and calibration
//! settings as JSON, seeds, and edgelists of 1-based nodes.

use crate::error;
use crate::levels::{number_text, numbers};
use ergmkit::rand::SeedableRng;
use ergmkit::{Calibration, Control, Dyad, ModelSpec};
use extendr_api::Result;
use extendr_api::prelude::*;
use rand_xoshiro::Xoshiro256StarStar;
use std::collections::HashSet;

/// The spec of a JSON text, checked.
pub(crate) fn parse_spec(json: &str) -> Result<ModelSpec> {
    let spec: ModelSpec =
        serde_json::from_str(json).map_err(|e| error(format!("model spec: {e}")))?;
    spec.validate().map_err(error)?;
    Ok(spec)
}

/// The step's control of a JSON text; the model that takes it checks it.
pub(crate) fn parse_control(json: &str) -> Result<Control> {
    serde_json::from_str(json).map_err(|e| error(format!("control: {e}")))
}

/// A calibration's settings of a JSON text; the calibration checks them.
pub(crate) fn parse_calibration(json: &str) -> Result<Calibration> {
    serde_json::from_str(json).map_err(|e| error(format!("calibration: {e}")))
}

/// Whether an R value holds numbers: an integer or double vector without a
/// class, not a logical, a factor, a date or a string.
fn is_number(value: &Robj) -> bool {
    (value.is_integer() || value.is_real()) && value.class().is_none()
}

/// One whole number from R in `min..=max`, `name` in errors, not cast into
/// range.
fn whole_number(value: &Robj, name: &str, min: f64, max: f64) -> Result<f64> {
    let is_number = is_number(value);
    let given = match numbers(value).as_deref() {
        Some(&[n]) if is_number && n.fract() == 0.0 && (min..=max).contains(&n) => return Ok(n),
        Some(&[n]) if is_number => number_text(n),
        _ if value.len() == 1 => "a value that is not a number".to_owned(),
        _ => format!("{} values", value.len()),
    };
    Err(error(format!(
        "{name}: one whole number from {min} to {max} expected, got {given}"
    )))
}

/// Coefficients from R, `name` (the model's) in errors: numbers (an integer or double
/// vector without a class), NA as NaN; the model checks their values.
pub(crate) fn coefficients(value: &Robj, name: &str) -> Result<Vec<f64>> {
    numbers(value).filter(|_| is_number(value)).ok_or_else(|| {
        error(format!(
            "{name}: numbers expected (an integer or double vector without a class)"
        ))
    })
}

/// The generator of a seed: one whole number from 0 to 4294967295 (a u32).
pub(crate) fn seeded_generator(seed: &Robj) -> Result<Xoshiro256StarStar> {
    let seed = whole_number(seed, "seed", 0.0, f64::from(u32::MAX))?;
    Ok(Xoshiro256StarStar::seed_from_u64(seed as u64))
}

/// A count from R, `name` in errors: one whole number from `min` to
/// 2147483647 (R's integers).
pub(crate) fn count(value: &Robj, name: &str, min: i32) -> Result<i32> {
    whole_number(value, name, f64::from(min), f64::from(i32::MAX)).map(|n| n as i32)
}

/// The dyads of a two-column matrix of 1-based nodes, its columns one after
/// the other: numbers, each row two distinct whole numbers in `1..=n_nodes`.
/// `what` names a row in errors.
pub(crate) fn dyads(n_nodes: i32, pairs: &Robj, what: &str) -> Result<Vec<Dyad>> {
    let values = numbers(pairs)
        .filter(|_| is_number(pairs))
        .ok_or_else(|| error(format!("the {what}s: a matrix of numbers expected")))?;
    if values.len() % 2 != 0 {
        return Err(error(format!("the {what}s: two columns of equal length")));
    }
    let (tails, heads) = values.split_at(values.len() / 2);
    let is_node = |v: f64| v.fract() == 0.0 && (1.0..=f64::from(n_nodes)).contains(&v);
    tails
        .iter()
        .zip(heads)
        .enumerate()
        .map(|(row, (&i, &j))| {
            if is_node(i) && is_node(j) && i != j {
                Ok(Dyad::new(i as u32 - 1, j as u32 - 1))
            } else {
                Err(error(format!(
                    "{what} {}: ({}, {}) is not two distinct nodes from 1 to {n_nodes}",
                    row + 1,
                    number_text(i),
                    number_text(j)
                )))
            }
        })
        .collect()
}

/// The edges of an edgelist (as [`dyads`]), none twice. The crate refuses a
/// duplicate too, with 0-based ids: here the error names R's row and nodes.
pub(crate) fn edges(n_nodes: i32, edgelist: &Robj) -> Result<Vec<Dyad>> {
    let edges = dyads(n_nodes, edgelist, "edge")?;
    let mut seen = HashSet::with_capacity(edges.len());
    match edges.iter().position(|&edge| !seen.insert(edge)) {
        Some(row) => {
            // the row as given, not as the dyad orders it
            let values = numbers(edgelist).expect("numbers, read by dyads");
            Err(error(format!(
                "edge {}: ({}, {}) given twice",
                row + 1,
                number_text(values[row]),
                number_text(values[edges.len() + row])
            )))
        }
        None => Ok(edges),
    }
}
