//! The coding of attributes: raw R values to the codes of a categorical
//! attribute's levels, as R's `match()` would, or to the values of a numeric
//! one.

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

/// A number as an error message shows it, in R's notation: NA for NaN, Inf,
/// and very large or small magnitudes as `1e+300`.
pub(crate) fn number_text(v: f64) -> String {
    if v.is_nan() {
        "NA".to_owned()
    } else if v.is_infinite() {
        if v > 0.0 { "Inf" } else { "-Inf" }.to_owned()
    } else if v != 0.0 && !(1e-4..1e15).contains(&v.abs()) {
        let scientific = format!("{v:e}");
        let (mantissa, exponent) = scientific
            .split_once('e')
            .expect("scientific notation has an exponent");
        let exponent: i32 = exponent.parse().expect("an integer exponent");
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{mantissa}e{sign}{:02}", exponent.abs())
    } else {
        v.to_string()
    }
}

/// The numbers of an R vector: doubles, integers or logicals (NA as NaN).
pub(crate) fn numbers(x: &Robj) -> Option<Vec<f64>> {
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

/// The levels of a categorical attribute as R values, to code raw values as
/// R's `match()` would.
#[derive(Debug)]
pub(crate) enum Levels {
    /// Integer levels in `min..min + table.len()`: the code of `v` is
    /// `table[v - min]` (`u32::MAX` for no level).
    Dense { min: i64, table: Vec<u32> },
    /// Other numeric levels, by value.
    Numbers(HashMap<u64, u32>),
    /// String levels, by label, and by the number a label reads as (a
    /// numeric level as R writes it, `0.1` or `1e+05`); `None` for a number
    /// that several labels read as.
    Strings {
        labels: HashMap<String, u32>,
        label_numbers: HashMap<u64, Option<u32>>,
    },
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

/// The number `v` as an `i64`, if it is whole and in the signed 64-bit range
/// (a cast would saturate outside it).
fn whole_i64(v: f64) -> Option<i64> {
    const BOUND: f64 = 9_223_372_036_854_775_808.0; // 2^63
    (v.fract() == 0.0 && (-BOUND..BOUND).contains(&v)).then_some(v as i64)
}

/// The code of the number `v` in dense levels (`Levels::Dense`), `u32::MAX`
/// for no level.
fn dense_code_of_number(min: i64, table: &[u32], v: f64) -> u32 {
    whole_i64(v).map_or(u32::MAX, |v| dense_code(min, table, v))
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
    /// The levels of a vector of R values (numbers or strings), in code order.
    pub(crate) fn new(name: &str, levels: &Robj) -> Result<Levels> {
        if let Some(strings) = levels.as_str_iter() {
            let mut labels = HashMap::new();
            let mut label_numbers = HashMap::new();
            for (code, label) in strings.enumerate() {
                labels.insert(label.to_owned(), code as u32);
                if let Some(v) = label.parse::<f64>().ok().filter(|v| v.is_finite()) {
                    label_numbers
                        .entry(number_key(v))
                        .and_modify(|shared: &mut Option<u32>| *shared = None)
                        .or_insert(Some(code as u32));
                }
            }
            return Ok(Levels::Strings {
                labels,
                label_numbers,
            });
        }
        let values = numbers(levels).ok_or_else(|| {
            error(format!(
                "attribute `{name}`: levels neither numbers nor strings"
            ))
        })?;
        let is_integral = values.iter().all(|&x| whole_i64(x).is_some());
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
            // as R's match(), a number against strings is its text: a whole
            // number's digits, or a label that reads as the same number
            Levels::Strings {
                labels,
                label_numbers,
            } => whole_i64(v)
                .and_then(|whole| labels.get(&whole.to_string()).copied())
                .or_else(|| label_numbers.get(&number_key(v)).copied().flatten()),
        }
    }

    /// The code of a string, if it is a level.
    fn code_of_string(&self, s: &str) -> Option<u32> {
        match self {
            Levels::Strings { labels, .. } => labels.get(s).copied(),
            _ => s.parse::<f64>().ok().and_then(|v| self.code_of_number(v)),
        }
    }

    /// The codes of an R vector of values (numbers, strings, logicals or a
    /// factor).
    fn encode(&self, name: &str, x: &Robj) -> Result<Vec<u32>> {
        let outside = |node: usize, value: &str| {
            error(format!(
                "attribute `{name}`: node {} has the value {value}, not one of the levels the model was compiled with (it has no coefficient)",
                node + 1
            ))
        };
        if x.inherits("factor") {
            let label_codes: Vec<Option<u32>> = x
                .get_attrib("levels")
                .and_then(|labels| {
                    labels
                        .as_str_iter()
                        .map(|labels| labels.map(|s| self.code_of_string(s)).collect())
                })
                .ok_or_else(|| error(format!("attribute `{name}`: a factor without levels")))?;
            return x
                .as_integer_slice()
                .unwrap_or(&[])
                .iter()
                .enumerate()
                .map(|(node, &f)| {
                    usize::try_from(f - 1)
                        .ok()
                        .and_then(|f| label_codes.get(f).copied().flatten())
                        .ok_or_else(|| outside(node, &factor_label(x, f)))
                })
                .collect();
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
        // as R's match(), a logical against strings is its text
        if let (Levels::Strings { .. }, Some(values)) = (self, x.as_logical_slice()) {
            return values
                .iter()
                .enumerate()
                .map(|(node, v)| {
                    let text = if v.is_na() {
                        None
                    } else if v.is_true() {
                        Some("TRUE")
                    } else {
                        Some("FALSE")
                    };
                    text.and_then(|text| self.code_of_string(text))
                        .ok_or_else(|| outside(node, text.unwrap_or("NA")))
                })
                .collect();
        }
        if let Some(strings) = x.as_str_iter() {
            return strings
                .enumerate()
                .map(|(node, s)| {
                    self.code_of_string(s)
                        .ok_or_else(|| outside(node, &format!("\"{s}\"")))
                })
                .collect();
        }
        let values = numbers(x).ok_or_else(|| {
            error(format!(
                "attribute `{name}`: neither numbers, strings, logicals nor a factor"
            ))
        })?;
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

/// The label of a factor's code `f` (1-based), as R prints it: `NA` for none.
fn factor_label(x: &Robj, f: i32) -> String {
    x.get_attrib("levels")
        .and_then(|labels| {
            labels
                .as_str_iter()
                .and_then(|mut labels| labels.nth(usize::try_from(f - 1).ok()?))
        })
        .map_or_else(|| "NA".to_owned(), |s| format!("\"{s}\""))
}

/// A column of R values: coded with `levels` if categorical, as numbers if
/// numeric.
pub(crate) fn column(name: &str, levels: Option<&Levels>, x: &Robj) -> Result<AttributeColumn> {
    if x.is_null() {
        return Err(error(format!("attribute `{name}` is missing")));
    }
    match levels {
        Some(levels) => Ok(AttributeColumn::Codes(levels.encode(name, x)?)),
        None if x.inherits("factor") => Err(error(format!(
            "attribute `{name}`: a factor, where the term reads numbers (not the factor's codes)"
        ))),
        None => numbers(x)
            .map(AttributeColumn::Values)
            .ok_or_else(|| error(format!("attribute `{name}`: not a numeric vector"))),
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

/// A spec's attribute columns by name, from R's raw vectors and levels, both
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
