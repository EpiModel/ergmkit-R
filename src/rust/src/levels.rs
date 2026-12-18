//! The coding of attributes: raw R values to the codes of a categorical
//! attribute's levels, or to the values of a numeric one. The rule is the
//! package's (`spec_json()`'s help), not R's `match()`. Numbers and logicals
//! match numeric or logical levels by value. Against labels only (string
//! levels, or any spec read back): a string or a factor's label matches the
//! level with that label; a number, the label R writes for it, or for 0 and 1
//! the label `FALSE` or `TRUE` if none writes it; a logical, its text, else
//! its number's label. Strings come in UTF-8, as the labels: the R side
//! converts them.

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

/// The levels of a categorical attribute, to code raw values: numbers and
/// logicals by value against numeric or logical levels, every other value by
/// the spec's labels.
#[derive(Debug)]
pub(crate) struct Levels {
    /// The code of each of the spec's labels.
    labels: HashMap<String, u32>,
    /// Numeric or logical levels by value; `None` for strings or a factor.
    values: Option<NumericLevels>,
}

/// Numeric or logical levels (`TRUE` as 1), to code numbers and logicals by
/// value.
#[derive(Debug)]
enum NumericLevels {
    /// Integer levels in `min..min + table.len()`: the code of `v` is
    /// `table[v - min]` (`u32::MAX` for no level).
    Dense { min: i64, table: Vec<u32> },
    /// Other numeric levels, by value.
    Sparse(HashMap<u64, u32>),
}

/// A number as a key: its bits, with -0 as 0.
fn number_key(v: f64) -> u64 {
    if v == 0.0 { 0 } else { v.to_bits() }
}

/// The code of the integer `v` in dense levels (`NumericLevels::Dense`),
/// `u32::MAX` for no level.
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

/// The two texts R writes for the double `v` (`as.character()`, which
/// `scipen` sends to one or the other): 15 significant digits, in fixed and in
/// scientific notation.
fn r_texts(v: f64) -> [String; 2] {
    if v == 0.0 {
        return ["0".to_owned(), "0e+00".to_owned()];
    }
    if v.is_infinite() {
        let text = if v > 0.0 { "Inf" } else { "-Inf" };
        return [text.to_owned(), text.to_owned()];
    }
    let scientific = format!("{v:.14e}");
    let (mantissa, exponent) = scientific
        .split_once('e')
        .expect("scientific notation has an exponent");
    let exponent: i32 = exponent.parse().expect("an integer exponent");
    let mantissa = if mantissa.contains('.') {
        mantissa.trim_end_matches('0').trim_end_matches('.')
    } else {
        mantissa
    };
    let n_significant = mantissa.chars().filter(char::is_ascii_digit).count();
    let decimals = usize::try_from(n_significant as i32 - 1 - exponent).unwrap_or(0);
    let sign = if exponent < 0 { '-' } else { '+' };
    [
        format!("{v:.decimals$}"),
        format!("{mantissa}e{sign}{:02}", exponent.abs()),
    ]
}

/// The two texts R writes for the numbers of a vector, to match them against
/// labels: on Windows, R's own, which the R side writes before the call
/// (`number_labels_for()`), as R's printf there (trio) writes large numbers
/// with other digits than the exact ones; elsewhere `r_texts()`.
enum NumberTexts {
    /// R's texts, by number key.
    FromR(HashMap<u64, [String; 2]>),
    /// `r_texts()`.
    Computed,
}

impl NumberTexts {
    /// The texts R gave: `NULL`, or a list of `numbers`, `fixed` and
    /// `scientific` (`number_labels()`). On Windows, a number R gave no text
    /// for is an error, not one of `r_texts()`.
    fn new(number_labels: &Robj) -> Result<NumberTexts> {
        if number_labels.is_null() {
            return Ok(if cfg!(windows) {
                NumberTexts::FromR(HashMap::new())
            } else {
                NumberTexts::Computed
            });
        }
        let malformed = || error("number labels: not a list of numbers and their two texts");
        let parts: HashMap<&str, Robj> = List::try_from(number_labels)
            .map_err(|_| malformed())?
            .iter()
            .collect();
        let part = |name: &str| parts.get(name).ok_or_else(malformed);
        let numbers = numbers(part("numbers")?).ok_or_else(malformed)?;
        let fixed = part("fixed")?.as_str_iter().ok_or_else(malformed)?;
        let scientific = part("scientific")?.as_str_iter().ok_or_else(malformed)?;
        if fixed.len() != numbers.len() || scientific.len() != numbers.len() {
            return Err(malformed());
        }
        Ok(NumberTexts::FromR(
            numbers
                .iter()
                .zip(fixed.zip(scientific))
                .map(|(&v, (fixed, scientific))| {
                    (number_key(v), [fixed.to_owned(), scientific.to_owned()])
                })
                .collect(),
        ))
    }

    /// The texts R writes for `v`, in fixed and in scientific notation.
    fn of(&self, v: f64) -> Result<[String; 2]> {
        match self {
            NumberTexts::FromR(texts) => texts
                .get(&number_key(v))
                .cloned()
                .ok_or_else(|| error(format!("no label from R for the number {}", number_text(v)))),
            NumberTexts::Computed => Ok(r_texts(v)),
        }
    }
}

/// The codes of the string levels written as R writes a number, in either
/// notation (`texts`): none, one, or two when two labels are its two texts.
fn codes_of_texts(codes: &HashMap<String, u32>, texts: &[String; 2]) -> Vec<u32> {
    let mut found: Vec<u32> = texts
        .iter()
        .filter_map(|text| codes.get(text).copied())
        .collect();
    found.dedup();
    found
}

/// The code of the number `v` in dense levels (`NumericLevels::Dense`),
/// `u32::MAX` for no level.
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

impl NumericLevels {
    /// The levels of `values`, in code order.
    fn new(values: &[f64]) -> NumericLevels {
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
            return NumericLevels::Dense {
                min: min as i64,
                table,
            };
        }
        NumericLevels::Sparse(
            values
                .iter()
                .enumerate()
                .map(|(code, &x)| (number_key(x), code as u32))
                .collect(),
        )
    }

    /// The code of the number `v`, if it is a level.
    fn code_of(&self, v: f64) -> Option<u32> {
        match self {
            NumericLevels::Dense { min, table } => {
                Some(dense_code_of_number(*min, table, v)).filter(|&code| code != u32::MAX)
            }
            NumericLevels::Sparse(codes) => codes.get(&number_key(v)).copied(),
        }
    }
}

/// The text of the logical equal to `v`, as R's `TRUE == 1`: `FALSE` for 0,
/// `TRUE` for 1, none otherwise.
fn logical_text(v: f64) -> Option<&'static str> {
    if v == 0.0 {
        Some("FALSE")
    } else if v == 1.0 {
        Some("TRUE")
    } else {
        None
    }
}

/// A string as an error message shows it: quoted, or `NA` for a missing one.
fn string_text(s: &str) -> String {
    if s.is_na() {
        "NA".to_owned()
    } else {
        format!("\"{s}\"")
    }
}

impl Levels {
    /// The levels of an attribute: the spec's labels, and R's levels
    /// (numbers, strings, logicals or a factor), both in code order.
    pub(crate) fn new(name: &str, labels: &[String], levels: &Robj) -> Result<Levels> {
        let values = if levels.as_str_iter().is_some() {
            None
        } else {
            let values = numbers(levels).ok_or_else(|| {
                error(format!(
                    "attribute `{name}`: levels neither numbers nor strings"
                ))
            })?;
            Some(NumericLevels::new(&values))
        };
        Ok(Levels {
            labels: labels
                .iter()
                .enumerate()
                .map(|(code, label)| (label.clone(), code as u32))
                .collect(),
            values,
        })
    }

    /// The code of a number, if it is a level.
    fn code_of_number(&self, v: f64, texts: &NumberTexts) -> Result<Option<u32>> {
        Ok(match &self.values {
            Some(values) => values.code_of(v),
            // NA and NaN have no digits: they are no level
            None if v.is_nan() => None,
            // a number against labels: the one R writes for it, in either
            // notation; two labels for its two texts match neither
            None => match codes_of_texts(&self.labels, &texts.of(v)?)[..] {
                [code] => Some(code),
                // 0 and 1 as `FALSE` and `TRUE`, when no label writes them
                [] => logical_text(v).and_then(|text| self.labels.get(text).copied()),
                _ => None,
            },
        })
    }

    /// The code of a string (a value, a factor's label or a logical's text),
    /// if it is a label: a missing one is none, even with a label `"NA"`.
    fn code_of_string(&self, s: &str) -> Option<u32> {
        if s.is_na() {
            None
        } else {
            self.labels.get(s).copied()
        }
    }

    /// The codes of an R vector of values (numbers, strings, logicals or a
    /// factor), with the texts R gave for its numbers (`NumberTexts::new()`).
    fn encode(&self, name: &str, x: &Robj, number_labels: &Robj) -> Result<Vec<u32>> {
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
                    // a missing code (`i32::MIN`) is no level
                    f.checked_sub(1)
                        .and_then(|f| usize::try_from(f).ok())
                        .and_then(|f| label_codes.get(f).copied().flatten())
                        .ok_or_else(|| outside(node, &factor_label(x, f)))
                })
                .collect();
        }
        // integers and doubles against integer levels: a table lookup per
        // value, without the general path's conversions
        if let Some(NumericLevels::Dense { min, table }) = &self.values {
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
        // a logical against labels: its text, or, as `TRUE == 1`, its
        // number's label
        if let (None, Some(values)) = (&self.values, x.as_logical_slice()) {
            let texts = NumberTexts::new(number_labels)?;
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
                    let code = match text.map(|text| self.code_of_string(text)) {
                        Some(None) => {
                            self.code_of_number(f64::from(u8::from(v.is_true())), &texts)?
                        }
                        code => code.flatten(),
                    };
                    code.ok_or_else(|| outside(node, text.unwrap_or("NA")))
                })
                .collect();
        }
        if let Some(strings) = x.as_str_iter() {
            return strings
                .enumerate()
                .map(|(node, s)| {
                    self.code_of_string(s)
                        .ok_or_else(|| outside(node, &string_text(s)))
                })
                .collect();
        }
        let values = numbers(x).ok_or_else(|| {
            error(format!(
                "attribute `{name}`: neither numbers, strings, logicals nor a factor"
            ))
        })?;
        let texts = NumberTexts::new(number_labels)?;
        values
            .iter()
            .enumerate()
            .map(|(node, &v)| {
                if let Some(code) = self.code_of_number(v, &texts)? {
                    return Ok(code);
                }
                if self.values.is_none() && !v.is_nan() {
                    let written = texts.of(v)?;
                    if codes_of_texts(&self.labels, &written).len() > 1 {
                        let [fixed, scientific] = written;
                        return Err(error(format!(
                            "attribute `{name}`: node {} has the value {}, which the levels \"{fixed}\" and \"{scientific}\" both write: give the value as one of these strings",
                            node + 1,
                            number_text(v)
                        )));
                    }
                }
                Err(outside(node, &number_text(v)))
            })
            .collect()
    }
}

/// The label of a factor's code `f` (1-based), as R prints it: `NA` for none.
fn factor_label(x: &Robj, f: i32) -> String {
    x.get_attrib("levels")
        .and_then(|labels| {
            let index = usize::try_from(f.checked_sub(1)?).ok()?;
            labels.as_str_iter()?.nth(index)
        })
        .map_or_else(|| "NA".to_owned(), string_text)
}

/// A column of R values: coded with `levels` if categorical, with the texts R
/// gave for its numbers (`NumberTexts::new()`), as numbers if numeric.
pub(crate) fn column(
    name: &str,
    levels: Option<&Levels>,
    x: &Robj,
    number_labels: &Robj,
) -> Result<AttributeColumn> {
    if x.is_null() {
        return Err(error(format!("attribute `{name}` is missing")));
    }
    match levels {
        Some(levels) => Ok(AttributeColumn::Codes(levels.encode(
            name,
            x,
            number_labels,
        )?)),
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
            Levels::new(&attribute.name, &attribute.levels, &given).map(Some)
        })
        .collect()
}

/// A spec's attribute columns by name, from R's raw vectors, levels and texts
/// of numbers (`NumberTexts::new()`), all in the spec's order.
pub(crate) fn spec_columns(
    spec: &ModelSpec,
    values: &List,
    levels: &List,
    number_labels: &List,
) -> Result<Columns> {
    if values.len() != spec.attributes.len() {
        return Err(error(format!(
            "{} attribute vectors for the spec's {} attributes",
            values.len(),
            spec.attributes.len()
        )));
    }
    if number_labels.len() != values.len() {
        return Err(error(format!(
            "{} lists of number labels for the spec's {} attributes",
            number_labels.len(),
            spec.attributes.len()
        )));
    }
    let levels = spec_levels(spec, levels)?;
    spec.attributes
        .iter()
        .zip(values.values().zip(number_labels.values()))
        .zip(&levels)
        .map(|((attribute, (x, labels)), attribute_levels)| {
            let column = column(&attribute.name, attribute_levels.as_ref(), &x, &labels)?;
            Ok((attribute.name.clone(), column))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::r_texts;

    #[test]
    fn numbers_as_r_writes_them() {
        for (v, fixed, scientific) in [
            (0.1, "0.1", "1e-01"),
            (1.0 / 3.0, "0.333333333333333", "3.33333333333333e-01"),
            (0.1 + 0.2, "0.3", "3e-01"),
            (100_000.0, "100000", "1e+05"),
            (1e-4, "0.0001", "1e-04"),
            (-2.5, "-2.5", "-2.5e+00"),
            (
                123_456_789.123_456_79,
                "123456789.123457",
                "1.23456789123457e+08",
            ),
            (
                -9_223_372_036_854_775_808.0,
                "-9223372036854775808",
                "-9.22337203685478e+18",
            ),
            (0.0, "0", "0e+00"),
        ] {
            assert_eq!(r_texts(v), [fixed, scientific], "{v}");
        }
    }
}
