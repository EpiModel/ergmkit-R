//! The inputs from R other than attributes: specs, controls and calibration
//! settings as JSON, seeds, and edgelists of 1-based nodes.

use crate::error;
use crate::levels::numbers;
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

/// The generator of a seed: one whole number in 0..=u32::MAX. Anything else
/// (NA, a fraction, a negative or larger number, several numbers) is an error
/// rather than a seed cast into range.
pub(crate) fn seeded_generator(seed: &[f64]) -> Result<Xoshiro256StarStar> {
    match *seed {
        [s] if s.fract() == 0.0 && (0.0..=f64::from(u32::MAX)).contains(&s) => {
            Ok(Xoshiro256StarStar::seed_from_u64(u64::from(s as u32)))
        }
        _ => Err(error(format!(
            "seed: {seed:?}, not one whole number from 0 to 4294967295 (a u32)"
        ))),
    }
}

/// A count from R, `name` in errors: one whole number from `min` to
/// 2147483647 (R's integers), not cast into range. A number is an integer or
/// double without a class: not a logical, a factor, a date or a string.
pub(crate) fn count(value: &Robj, name: &str, min: i32) -> Result<i32> {
    let is_number = (value.is_integer() || value.is_real()) && value.class().is_none();
    let range = f64::from(min)..=f64::from(i32::MAX);
    let given = match numbers(value).as_deref() {
        Some(&[n]) if is_number && n.fract() == 0.0 && range.contains(&n) => return Ok(n as i32),
        Some(&[n]) if is_number && n.is_nan() => "NA".to_owned(),
        Some(&[n]) if is_number => n.to_string(),
        _ if value.len() == 1 => "a value that is not a number".to_owned(),
        _ => format!("{} values", value.len()),
    };
    Err(error(format!(
        "{name}: one whole number from {min} to {} expected, got {given}",
        i32::MAX
    )))
}

/// The dyads of a two-column matrix of 1-based nodes, its columns one after
/// the other: nodes in `1..=n_nodes`, no loops. `what` names a row in errors.
pub(crate) fn dyads(n_nodes: i32, pairs: &[i32], what: &str) -> Result<Vec<Dyad>> {
    if pairs.len() % 2 != 0 {
        return Err(error(format!("the {what}s: two columns of equal length")));
    }
    let (tails, heads) = pairs.split_at(pairs.len() / 2);
    tails
        .iter()
        .zip(heads)
        .enumerate()
        .map(|(row, (&i, &j))| {
            if (1..=n_nodes).contains(&i) && (1..=n_nodes).contains(&j) && i != j {
                Ok(Dyad::new(i as u32 - 1, j as u32 - 1))
            } else {
                Err(error(format!(
                    "{what} {}: ({i}, {j}) on {n_nodes} nodes",
                    row + 1
                )))
            }
        })
        .collect()
}

/// The edges of an edgelist (as [`dyads`]), none twice. The crate refuses a
/// duplicate too, with 0-based ids: here the error names R's row and nodes.
pub(crate) fn edges(n_nodes: i32, edgelist: &[i32]) -> Result<Vec<Dyad>> {
    let edges = dyads(n_nodes, edgelist, "edge")?;
    let mut seen = HashSet::with_capacity(edges.len());
    match edges.iter().position(|&edge| !seen.insert(edge)) {
        Some(row) => Err(error(format!(
            "edge {}: ({}, {}) given twice",
            row + 1,
            edgelist[row],
            edgelist[edges.len() + row]
        ))),
        None => Ok(edges),
    }
}
