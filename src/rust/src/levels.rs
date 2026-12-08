//! The coding of attributes: R numbers (integers, doubles, or logicals as 0
//! and 1) to the codes of a categorical attribute's levels, by value, or to
//! the values of a numeric one. Strings and factors are refused, as in the
//! crate, which takes numbers only.

use crate::error;
use ergmkit::{AttributeColumn, Columns, ModelSpec};
use extendr_api::Result;
use extendr_api::prelude::*;
use std::collections::HashMap;

/// An R integer as a number: NA as NaN.
fn integer_number(v: i32) -> f64 {
    if v == i32::MIN {
        f64::NAN
    } else {
        f64::from(v)
    }
}

/// A number as an error message shows it: NA for NaN.
fn number_text(v: f64) -> String {
    if v.is_nan() {
        "NA".to_owned()
    } else {
        v.to_string()
    }
}

/// The numbers of an R vector: doubles, integers or logicals (NA as NaN); not
/// a factor, whose integers are codes of its labels.
pub(crate) fn numbers(x: &Robj) -> Option<Vec<f64>> {
    if x.inherits("factor") {
        return None;
    }
    if let Some(values) = x.as_real_slice() {
        return Some(values.to_vec());
    }
    if let Some(values) = x.as_integer_slice() {
        return Some(values.iter().map(|&v| integer_number(v)).collect());
    }
    x.as_logical_slice().map(|values| {
        values
            .iter()
            .map(|v| {
                if v.is_na() {
                    f64::NAN
                } else if v.is_true() {
                    1.0
                } else {
                    0.0
                }
            })
            .collect()
    })
}

/// The error of an attribute given as something other than numbers.
fn not_numbers(name: &str) -> extendr_api::Error {
    error(format!(
        "attribute `{name}`: not numbers; attributes are integer, double or logical vectors (recode strings and factors as integers)"
    ))
}

/// The levels of a categorical attribute, to code numbers by value.
#[derive(Debug)]
pub(crate) enum Levels {
    /// Integer levels in `min..min + table.len()`: the code of `v` is
    /// `table[v - min]` (`u32::MAX` for no level).
    Dense { min: i64, table: Vec<u32> },
    /// Other levels, by value.
    Numbers(HashMap<u64, u32>),
}

/// A number as a key: its bits, with -0 as 0.
fn number_key(v: f64) -> u64 {
    if v == 0.0 { 0 } else { v.to_bits() }
}

/// The code of the integer `v` in dense levels (`Levels::Dense`), `u32::MAX`
/// for no level.
fn dense_code(min: i64, table: &[u32], v: i64) -> u32 {
    match v
        .checked_sub(min)
        .and_then(|offset| usize::try_from(offset).ok())
    {
        Some(offset) if offset < table.len() => table[offset],
        _ => u32::MAX,
    }
}

/// The code of the number `v` in dense levels (`Levels::Dense`), `u32::MAX`
/// for no level.
fn dense_code_of_number(min: i64, table: &[u32], v: f64) -> u32 {
    if v.fract() == 0.0 {
        dense_code(min, table, v as i64)
    } else {
        u32::MAX
    }
}

/// The codes of `values` by `code_of` (`u32::MAX` for no level), or the first
/// node whose value is not a level: one allocation, one pass.
fn dense_codes<T: Copy>(
    values: &[T],
    code_of: impl Fn(T) -> u32,
) -> std::result::Result<Vec<u32>, usize> {
    let mut codes = Vec::with_capacity(values.len());
    for (node, &value) in values.iter().enumerate() {
        let code = code_of(value);
        if code == u32::MAX {
            return Err(node);
        }
        codes.push(code);
    }
    Ok(codes)
}

impl Levels {
    /// The levels of a vector of R numbers, in code order.
    pub(crate) fn new(name: &str, levels: &Robj) -> Result<Levels> {
        let values = numbers(levels).ok_or_else(|| {
            error(format!(
                "attribute `{name}`: the spec's levels are not numbers"
            ))
        })?;
        let is_integral = values.iter().all(|x| x.is_finite() && x.fract() == 0.0);
        let (min, max) = values
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), &x| {
                (low.min(x), high.max(x))
            });
        if is_integral && !values.is_empty() && max - min < 65536.0 {
            let mut table = vec![u32::MAX; (max - min) as usize + 1];
            for (code, &x) in values.iter().enumerate() {
                table[(x - min) as usize] = code as u32;
            }
            return Ok(Levels::Dense {
                min: min as i64,
                table,
            });
        }
        Ok(Levels::Numbers(
            values
                .iter()
                .enumerate()
                .map(|(code, &x)| (number_key(x), code as u32))
                .collect(),
        ))
    }

    /// The code of a number, if it is a level.
    fn code_of_number(&self, v: f64) -> Option<u32> {
        match self {
            Levels::Dense { min, table } => {
                Some(dense_code_of_number(*min, table, v)).filter(|&code| code != u32::MAX)
            }
            Levels::Numbers(codes) => codes.get(&number_key(v)).copied(),
        }
    }

    /// The codes of an R vector of numbers.
    fn encode(&self, name: &str, x: &Robj) -> Result<Vec<u32>> {
        let outside = |node: usize, value: &str| {
            error(format!(
                "attribute `{name}`: node {} has the value {value}, not one of the levels the model was compiled with (it has no coefficient)",
                node + 1
            ))
        };
        // a factor's integers are codes of its labels, not the values
        if x.inherits("factor") {
            return Err(not_numbers(name));
        }
        // integers and doubles against integer levels: a table lookup per
        // value, without the general path's conversions
        if let Levels::Dense { min, table } = self {
            if let Some(values) = x.as_integer_slice() {
                return dense_codes(values, |v| {
                    if v == i32::MIN {
                        u32::MAX
                    } else {
                        dense_code(*min, table, i64::from(v))
                    }
                })
                .map_err(|node| outside(node, &number_text(integer_number(values[node]))));
            }
            if let Some(values) = x.as_real_slice() {
                return dense_codes(values, |v| dense_code_of_number(*min, table, v))
                    .map_err(|node| outside(node, &number_text(values[node])));
            }
        }
        let values = numbers(x).ok_or_else(|| not_numbers(name))?;
        values
            .iter()
            .enumerate()
            .map(|(node, &v)| {
                self.code_of_number(v)
                    .ok_or_else(|| outside(node, &number_text(v)))
            })
            .collect()
    }
}

/// A column of R numbers: coded with `levels` if categorical, as values if
/// numeric.
pub(crate) fn column(name: &str, levels: Option<&Levels>, x: &Robj) -> Result<AttributeColumn> {
    if x.is_null() {
        return Err(error(format!("attribute `{name}` is missing")));
    }
    match levels {
        Some(levels) => Ok(AttributeColumn::Codes(levels.encode(name, x)?)),
        None => numbers(x)
            .map(AttributeColumn::Values)
            .ok_or_else(|| not_numbers(name)),
    }
}

/// The levels of each attribute of `spec` (`None` for a numeric one), from R's
/// list of level vectors in the spec's order (`NULL` for a numeric one).
pub(crate) fn spec_levels(spec: &ModelSpec, levels: &List) -> Result<Vec<Option<Levels>>> {
    if levels.len() != spec.attributes.len() {
        return Err(error(format!(
            "{} level vectors for the spec's {} attributes",
            levels.len(),
            spec.attributes.len()
        )));
    }
    spec.attributes
        .iter()
        .zip(levels.values())
        .map(|(attribute, given)| {
            if attribute.numeric {
                return Ok(None);
            }
            if given.len() != attribute.levels.len() {
                return Err(error(format!(
                    "attribute `{}`: {} levels where the spec has {}",
                    attribute.name,
                    given.len(),
                    attribute.levels.len()
                )));
            }
            Levels::new(&attribute.name, &given).map(Some)
        })
        .collect()
}

/// A spec's attribute columns by name, from R's number vectors and levels, both
/// in the spec's order.
pub(crate) fn spec_columns(spec: &ModelSpec, values: &List, levels: &List) -> Result<Columns> {
    if values.len() != spec.attributes.len() {
        return Err(error(format!(
            "{} attribute vectors for the spec's {} attributes",
            values.len(),
            spec.attributes.len()
        )));
    }
    let levels = spec_levels(spec, levels)?;
    spec.attributes
        .iter()
        .zip(values.values())
        .zip(&levels)
        .map(|((attribute, x), attribute_levels)| {
            let column = column(&attribute.name, attribute_levels.as_ref(), &x)?;
            Ok((attribute.name.clone(), column))
        })
        .collect()
}
