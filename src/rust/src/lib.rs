//! R binding of ergmkit, through extendr.
//!
//! A model is its spec as JSON (`ergmkit::ModelSpec`, built by the R side from
//! an ergm formula). Networks come as 1-based edgelists and go back sorted.
//! Attributes come as R vectors, raw, with each categorical attribute's levels
//! as R values: they are coded here, as R's `match()` would, so that no call
//! allocates codes on the R side.
//!
//! A model runs as a compiled STERGM (`rs_compile` and the `rs_compiled_*`
//! calls), kept behind an external pointer and updated between steps; the R
//! side's one-call simulations compile and step. `rs_change_stats` evaluates a
//! spec's statistics on a network.

use ergmkit::rand::SeedableRng;
use ergmkit::{
    AttributeColumn, Calibration, Candidate, Columns, CompiledStergm, Control, Draw, Dyad,
    ModelInput, ModelSpec, Network, Sampler, StopControl, TergmControl,
};
use extendr_api::prelude::*;
use extendr_api::{Error, Result};
use rand_xoshiro::Xoshiro256StarStar;
use std::collections::{HashMap, HashSet};

fn engine_error(e: impl std::fmt::Display) -> Error {
    Error::Other(e.to_string())
}

fn error(message: impl Into<String>) -> Error {
    Error::Other(message.into())
}

/// A result for R: the value, or an `ergmkit_error` condition that the R side
/// raises (`rs()` in R/ergmkit-package.R). Errors are returned, not unwound:
/// extendr turns a returned `Err` into a panic, which the process's panic hook
/// would report. No hook is installed: the hook belongs to the process, which
/// may host other languages' runtimes too. A panic is then a bug, and it is
/// reported as Rust reports it.
fn to_r<T: Into<Robj>>(result: Result<T>) -> Robj {
    match result {
        Ok(x) => x.into(),
        Err(e) => {
            let mut condition = list!(message = e.to_string(), call = ());
            condition
                .set_class(["ergmkit_error", "error", "condition"])
                .expect("a new list takes a class");
            condition.into()
        }
    }
}

/// The spec of a JSON text, checked.
fn parse(json: &str) -> Result<ModelSpec> {
    let spec: ModelSpec =
        serde_json::from_str(json).map_err(|e| error(format!("model spec: {e}")))?;
    spec.validate().map_err(engine_error)?;
    Ok(spec)
}

/// The step's control, from `c(min_proposals, max_proposals, pval, add,
/// discordance_fraction, per_node, mode)`: `per_node` 0 means tergm's rule;
/// `mode` 0 tergm's chain, 1 the separable step, 2 an exact draw by thinning,
/// 3 by types.
fn control(v: &[f64]) -> Result<Control> {
    let &[min, max, pval, add, discordance_fraction, per_node, sampler] = v else {
        return Err(error(
            "control: c(min_proposals, max_proposals, pval, add, discordance_fraction, per_node, mode)",
        ));
    };
    // 0 is tergm's rule; anything else must be a number of proposals per
    // node: a NaN (an NA from a calibration that found none) or a negative
    // number is an error, not tergm's rule
    let stop = if per_node == 0.0 {
        StopControl::Tergm(TergmControl {
            min_proposals: min as u32,
            max_proposals: max as u32,
            pval,
            add,
        })
    } else if per_node.is_finite() && per_node > 0.0 {
        StopControl::PerNode(per_node)
    } else {
        return Err(error(format!(
            "control: per_node {per_node}, not a positive number (0 for tergm's rule)"
        )));
    };
    let sampler = match sampler as i32 {
        0 => Sampler::Chain,
        1 => Sampler::Separable,
        2 => Sampler::Exact(Draw::Thinning),
        3 => Sampler::Exact(Draw::Types),
        _ => {
            return Err(error(
                "control: mode 0 (chain), 1 (separable), 2 or 3 (exact draw)",
            ));
        }
    };
    Ok(Control {
        stop,
        discordance_fraction,
        sampler,
    })
}

/// The generator of a seed: one whole number in 0..=u32::MAX. Anything else
/// (NA, a fraction, a negative or larger number, several numbers) is an error
/// rather than a seed cast into range.
fn rng(seed: &[f64]) -> Result<Xoshiro256StarStar> {
    match *seed {
        [s] if s.fract() == 0.0 && (0.0..=f64::from(u32::MAX)).contains(&s) => {
            Ok(Xoshiro256StarStar::seed_from_u64(u64::from(s as u32)))
        }
        _ => Err(error(format!(
            "seed: {seed:?}, not one whole number from 0 to 4294967295 (a u32)"
        ))),
    }
}

/// The dyads of a 1-based edgelist, checked: nodes in `1..=n_nodes`, no
/// loops, no edge twice.
fn edges(n_nodes: i32, tails: &[i32], heads: &[i32]) -> Result<Vec<Dyad>> {
    if tails.len() != heads.len() {
        return Err(error("the edgelist's columns differ in length"));
    }
    let mut seen = HashSet::with_capacity(tails.len());
    let mut out = Vec::with_capacity(tails.len());
    for (k, (&i, &j)) in tails.iter().zip(heads).enumerate() {
        if !(1..=n_nodes).contains(&i) || !(1..=n_nodes).contains(&j) || i == j {
            return Err(error(format!(
                "edge {}: ({i}, {j}) on {n_nodes} nodes",
                k + 1
            )));
        }
        let d = Dyad::new(i as u32 - 1, j as u32 - 1);
        if !seen.insert(d) {
            return Err(error(format!("edge {}: ({i}, {j}) given twice", k + 1)));
        }
        out.push(d);
    }
    Ok(out)
}

/// Dyads to query, 1-based: nodes in `1..=n_nodes`, no loops.
fn dyads(n_nodes: i32, tails: &[i32], heads: &[i32]) -> Result<Vec<Dyad>> {
    if tails.len() != heads.len() {
        return Err(error("the dyads' columns differ in length"));
    }
    tails
        .iter()
        .zip(heads)
        .map(|(&i, &j)| {
            if (1..=n_nodes).contains(&i) && (1..=n_nodes).contains(&j) && i != j {
                Ok(Dyad::new(i as u32 - 1, j as u32 - 1))
            } else {
                Err(error(format!("dyad ({i}, {j}) on {n_nodes} nodes")))
            }
        })
        .collect()
}

/// The edges of `nw`, 1-based and sorted: tails, heads.
fn edgelist(nw: &Network) -> (Vec<i32>, Vec<i32>) {
    let mut e: Vec<(u32, u32)> = nw.edges().iter().map(|d| d.nodes()).collect();
    e.sort_unstable();
    (
        e.iter().map(|&(i, _)| i as i32 + 1).collect(),
        e.iter().map(|&(_, j)| j as i32 + 1).collect(),
    )
}

/// The numbers of an R vector: doubles, integers or logicals (NA as NaN).
fn numbers(x: &Robj) -> Option<Vec<f64>> {
    if let Some(v) = x.as_real_slice() {
        return Some(v.to_vec());
    }
    if let Some(v) = x.as_integer_slice() {
        return Some(
            v.iter()
                .map(|&c| {
                    if c == i32::MIN {
                        f64::NAN
                    } else {
                        f64::from(c)
                    }
                })
                .collect(),
        );
    }
    x.as_logical_slice().map(|v| {
        v.iter()
            .map(|b| {
                if b.is_na() {
                    f64::NAN
                } else if b.is_true() {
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
enum Levels {
    /// Integer levels in `min..min + table.len()`: the code of `v` is
    /// `table[v - min]` (`u32::MAX` for no level).
    Dense { min: i64, table: Vec<u32> },
    /// Other numeric levels, by value.
    Numbers(HashMap<u64, u32>),
    /// String levels.
    Strings(HashMap<String, u32>),
}

/// A number as a key: its bits, with -0 as 0.
fn number_key(v: f64) -> u64 {
    if v == 0.0 { 0 } else { v.to_bits() }
}

impl Levels {
    /// The levels of a vector of R values (numbers or strings), in code order.
    fn new(name: &str, values: &Robj) -> Result<Levels> {
        if let Some(s) = values.as_str_iter() {
            return Ok(Levels::Strings(
                s.enumerate()
                    .map(|(k, v)| (v.to_owned(), k as u32))
                    .collect(),
            ));
        }
        let v = numbers(values).ok_or_else(|| {
            error(format!(
                "attribute `{name}`: levels neither numbers nor strings"
            ))
        })?;
        let integral = v.iter().all(|x| x.is_finite() && x.fract() == 0.0);
        let (min, max) = v
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
                (a.min(x), b.max(x))
            });
        if integral && !v.is_empty() && max - min < 65536.0 {
            let mut table = vec![u32::MAX; (max - min) as usize + 1];
            for (k, &x) in v.iter().enumerate() {
                table[(x - min) as usize] = k as u32;
            }
            return Ok(Levels::Dense {
                min: min as i64,
                table,
            });
        }
        Ok(Levels::Numbers(
            v.iter()
                .enumerate()
                .map(|(k, &x)| (number_key(x), k as u32))
                .collect(),
        ))
    }

    /// The code of a number, if it is a level.
    fn number(&self, v: f64) -> Option<u32> {
        match self {
            Levels::Dense { min, table } if v.fract() == 0.0 => {
                let k = (v as i64).checked_sub(*min)?;
                usize::try_from(k)
                    .ok()
                    .and_then(|k| table.get(k))
                    .copied()
                    .filter(|&c| c != u32::MAX)
            }
            Levels::Numbers(m) => m.get(&number_key(v)).copied(),
            // as R's match(), a number against strings is its text
            Levels::Strings(m) if v.fract() == 0.0 => m.get(&format!("{}", v as i64)).copied(),
            _ => None,
        }
    }

    /// The code of a string, if it is a level.
    fn string(&self, s: &str) -> Option<u32> {
        match self {
            Levels::Strings(m) => m.get(s).copied(),
            _ => s.parse::<f64>().ok().and_then(|v| self.number(v)),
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
            let labels: Vec<Option<u32>> = x
                .get_attrib("levels")
                .and_then(|l| l.as_str_iter().map(|s| s.map(|s| self.string(s)).collect()))
                .ok_or_else(|| error(format!("attribute `{name}`: a factor without levels")))?;
            return x
                .as_integer_slice()
                .unwrap_or(&[])
                .iter()
                .enumerate()
                .map(|(node, &f)| {
                    usize::try_from(f - 1)
                        .ok()
                        .and_then(|f| labels.get(f).copied().flatten())
                        .ok_or_else(|| outside(node, &factor_label(x, f)))
                })
                .collect();
        }
        if let Some(s) = x.as_str_iter() {
            return s
                .enumerate()
                .map(|(node, v)| {
                    self.string(v)
                        .ok_or_else(|| outside(node, &format!("\"{v}\"")))
                })
                .collect();
        }
        let v = numbers(x).ok_or_else(|| {
            error(format!(
                "attribute `{name}`: neither numbers, strings, logicals nor a factor"
            ))
        })?;
        v.iter()
            .enumerate()
            .map(|(node, &c)| {
                self.number(c).ok_or_else(|| {
                    let value = if c.is_nan() {
                        "NA".to_owned()
                    } else {
                        c.to_string()
                    };
                    outside(node, &value)
                })
            })
            .collect()
    }
}

/// The label of a factor's code `f` (1-based), as R prints it: `NA` for none.
fn factor_label(x: &Robj, f: i32) -> String {
    x.get_attrib("levels")
        .and_then(|l| {
            l.as_str_iter()
                .and_then(|mut s| s.nth(usize::try_from(f - 1).ok()?))
        })
        .map_or_else(|| "NA".to_owned(), |s| format!("\"{s}\""))
}

/// A column of R values: coded with `levels` if categorical, as numbers if
/// numeric.
fn column(name: &str, levels: Option<&Levels>, x: &Robj) -> Result<AttributeColumn> {
    if x.is_null() {
        return Err(error(format!("attribute `{name}` is missing")));
    }
    match levels {
        Some(l) => Ok(AttributeColumn::Codes(l.encode(name, x)?)),
        None => numbers(x)
            .map(AttributeColumn::Values)
            .ok_or_else(|| error(format!("attribute `{name}`: not a numeric vector"))),
    }
}

/// The levels of each attribute of `spec` (`None` for a numeric one), from R's
/// list of level vectors in the spec's order (`NULL` for a numeric one).
fn spec_levels(spec: &ModelSpec, levels: &List) -> Result<Vec<Option<Levels>>> {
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
        .map(|(a, v)| {
            if a.numeric {
                return Ok(None);
            }
            if v.len() != a.levels.len() {
                return Err(error(format!(
                    "attribute `{}`: {} levels where the spec has {}",
                    a.name,
                    v.len(),
                    a.levels.len()
                )));
            }
            Levels::new(&a.name, &v).map(Some)
        })
        .collect()
}

/// A spec's attribute columns by name, from R's raw vectors and levels, both
/// in the spec's order.
fn columns(spec: &ModelSpec, attrs: &List, levels: &List) -> Result<Columns> {
    if attrs.len() != spec.attributes.len() {
        return Err(error(format!(
            "{} attribute vectors for the spec's {} attributes",
            attrs.len(),
            spec.attributes.len()
        )));
    }
    let levels = spec_levels(spec, levels)?;
    spec.attributes
        .iter()
        .zip(attrs.values())
        .zip(&levels)
        .map(|((a, x), l)| Ok((a.name.clone(), column(&a.name, l.as_ref(), &x)?)))
        .collect()
}

/// ergm's names of a spec's statistics.
#[extendr]
fn rs_spec_names(json: &str) -> Robj {
    to_r((|| -> Result<Vec<String>> {
        parse(json)?.names().map_err(engine_error)
    })())
}

/// The 1-based positions among the spec's statistics of a fit's coefficient
/// names.
#[extendr]
fn rs_coef_index(json: &str, names: Vec<String>) -> Robj {
    to_r((|| -> Result<Vec<i32>> {
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        let index = parse(json)?.coef_index(&names).map_err(engine_error)?;
        Ok(index.into_iter().map(|i| i as i32 + 1).collect())
    })())
}

/// The change statistics (with the dyad as an edge minus without) of a spec's
/// statistics for `dyads` of the network of an edgelist: one row of n_stats
/// values per dyad, rows one after the other.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_change_stats(
    n_nodes: i32,
    tails: &[i32],
    heads: &[i32],
    json: &str,
    attrs: List,
    levels: List,
    dyad_tails: &[i32],
    dyad_heads: &[i32],
) -> Robj {
    to_r((|| -> Result<Vec<f64>> {
        let spec = parse(json)?;
        let columns = columns(&spec, &attrs, &levels)?;
        let edges = edges(n_nodes, tails, heads)?;
        let dyads = dyads(n_nodes, dyad_tails, dyad_heads)?;
        spec.change_stats(n_nodes as u32, columns, &edges, &dyads)
            .map_err(engine_error)
    })())
}

/// A compiled STERGM kept from step to step: its nodes' ids, and the
/// attributes its specs read by name, with each categorical one's levels (to
/// code raw values).
#[derive(Debug)]
struct Compiled {
    model: CompiledStergm,
    ids: Vec<f64>,
    names: Vec<String>,
    levels: HashMap<String, Levels>,
}

impl Compiled {
    /// The column of attribute `name` from raw values: coded if categorical.
    fn column(&self, name: &str, x: &Robj) -> Result<AttributeColumn> {
        if !self.names.iter().any(|n| n == name) {
            return Err(error(format!(
                "attribute `{name}` is not read by the model"
            )));
        }
        column(name, self.levels.get(name), x)
    }

    /// Every attribute of the model from a named list of raw vectors of `len`
    /// values.
    fn columns(&self, attrs: &List, len: usize) -> Result<Columns> {
        let given: HashMap<&str, Robj> = attrs.iter().collect();
        self.names
            .iter()
            .map(|name| {
                let x = given
                    .get(name.as_str())
                    .ok_or_else(|| error(format!("no attribute `{name}`")))?;
                if x.len() != len {
                    return Err(error(format!(
                        "attribute `{name}`: {} values for {len} nodes",
                        x.len()
                    )));
                }
                Ok((name.clone(), self.column(name, x)?))
            })
            .collect()
    }
}

/// Compiles a STERGM on the network of an edgelist, for the nodes of `ids`.
/// `pers` "" means no persistence model.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_compile(
    n_nodes: i32,
    tails: &[i32],
    heads: &[i32],
    form: &str,
    form_coefs: &[f64],
    form_attrs: List,
    form_levels: List,
    pers: &str,
    pers_coefs: &[f64],
    pers_attrs: List,
    pers_levels: List,
    control_v: &[f64],
    ids: Robj,
) -> Robj {
    to_r((|| -> Result<ExternalPtr<Compiled>> {
        let control = control(control_v)?;
        let ids = numbers(&ids).ok_or_else(|| error("ids: not a numeric vector"))?;
        if ids.len() != n_nodes as usize {
            return Err(error(format!("{} ids for {n_nodes} nodes", ids.len())));
        }
        let form = parse(form)?;
        let pers = if pers.is_empty() {
            None
        } else {
            Some(parse(pers)?)
        };
        let mut all = columns(&form, &form_attrs, &form_levels)?;
        if let Some(p) = &pers {
            for (name, column) in columns(p, &pers_attrs, &pers_levels)? {
                if !all.iter().any(|(n, _)| *n == name) {
                    all.push((name, column));
                }
            }
        }
        let mut names = Vec::new();
        let mut levels = HashMap::new();
        for (spec, given) in
            std::iter::once((&form, &form_levels)).chain(pers.as_ref().map(|p| (p, &pers_levels)))
        {
            for (a, l) in spec.attributes.iter().zip(spec_levels(spec, given)?) {
                if !names.contains(&a.name) {
                    names.push(a.name.clone());
                }
                if let Some(l) = l {
                    levels.insert(a.name.clone(), l);
                }
            }
        }
        let model = CompiledStergm::new(
            ModelInput::new(&form, form_coefs),
            pers.as_ref().map(|p| ModelInput::new(p, pers_coefs)),
            n_nodes as u32,
            all,
            edges(n_nodes, tails, heads)?,
            control,
        )
        .map_err(engine_error)?;
        Ok(ExternalPtr::new(Compiled {
            model,
            ids,
            names,
            levels,
        }))
    })())
}

/// The population and network of a compiled STERGM now: the nodes' ids (the
/// kept ones matched in order to the last ones: the others departed, the new
/// ones after the last match arrived), every attribute's raw values (a named
/// list), and the network of an edgelist on these nodes. One rebuild, then the
/// kept nodes whose codes or values changed.
#[extendr]
fn rs_compiled_sync(
    mut c: ExternalPtr<Compiled>,
    ids: Robj,
    attrs: List,
    tails: &[i32],
    heads: &[i32],
) -> Robj {
    to_r((|| -> Result<()> {
        let c = &mut *c;
        let new = numbers(&ids).ok_or_else(|| error("ids: not a numeric vector"))?;
        // departures and arrivals: each id matched to the next equal old one
        let (mut deleted, mut j, mut n_kept) = (Vec::new(), 0, new.len());
        for (i, &id) in new.iter().enumerate() {
            while j < c.ids.len() && c.ids[j] != id {
                deleted.push(j as u32);
                j += 1;
            }
            if j == c.ids.len() {
                n_kept = i;
                break;
            }
            j += 1;
        }
        deleted.extend(j as u32..c.ids.len() as u32);
        let columns = c.columns(&attrs, new.len())?;
        let added = columns
            .iter()
            .map(|(name, col)| {
                let tail = match col {
                    AttributeColumn::Codes(v) => AttributeColumn::Codes(v[n_kept..].to_vec()),
                    AttributeColumn::Values(v) => AttributeColumn::Values(v[n_kept..].to_vec()),
                };
                (name.clone(), tail)
            })
            .collect();
        let edges = edges(new.len() as i32, tails, heads)?;
        c.model
            .rebuild(&deleted, (new.len() - n_kept) as u32, added, edges)
            .map_err(engine_error)?;
        // the crate updates only the nodes whose codes or values changed
        for (name, col) in columns {
            match col {
                AttributeColumn::Codes(v) => c.model.set_codes(&name, v),
                AttributeColumn::Values(v) => c.model.set_values(&name, v),
            }
            .map_err(engine_error)?;
        }
        c.ids = new;
        Ok(())
    })())
}

/// New coefficients for a compiled STERGM.
#[extendr]
fn rs_compiled_set_coefs(
    mut c: ExternalPtr<Compiled>,
    form_coefs: &[f64],
    pers_coefs: &[f64],
) -> Robj {
    to_r((|| -> Result<()> {
        let pers = c.model.persistence().map(|_| pers_coefs);
        c.model.set_coefs(form_coefs, pers).map_err(engine_error)
    })())
}

/// New raw values of an attribute: of some nodes (1-based) of a categorical
/// one, or of every node (`nodes` NULL; always for a numeric one).
#[extendr]
fn rs_compiled_set_attr(
    mut c: ExternalPtr<Compiled>,
    name: &str,
    values: Robj,
    nodes: Robj,
) -> Robj {
    to_r((|| -> Result<()> {
        match (c.column(name, &values)?, nodes.as_integer_slice()) {
            (AttributeColumn::Codes(codes), Some(nodes)) => {
                let nodes: Vec<u32> = nodes.iter().map(|&v| (v - 1) as u32).collect();
                c.model
                    .update_codes(name, &nodes, &codes)
                    .map_err(engine_error)
            }
            (AttributeColumn::Codes(codes), None) => {
                c.model.set_codes(name, codes).map_err(engine_error)
            }
            (AttributeColumn::Values(v), None) => c.model.set_values(name, v).map_err(engine_error),
            (AttributeColumn::Values(_), Some(_)) => Err(error(format!(
                "attribute `{name}`: a numeric attribute takes every node's values"
            ))),
        }
    })())
}

/// Departures (1-based ids), arrivals (a named list of their raw attributes:
/// every attribute of the specs), the new population's size and the network of
/// an edgelist on it, in one rebuild.
#[extendr]
fn rs_compiled_rebuild(
    mut c: ExternalPtr<Compiled>,
    deleted: &[i32],
    added: List,
    n_nodes: i32,
    tails: &[i32],
    heads: &[i32],
) -> Robj {
    to_r((|| -> Result<()> {
        let deleted: Vec<u32> = deleted.iter().map(|&v| (v - 1) as u32).collect();
        let n_added = u32::try_from(n_nodes - (c.model.n_nodes() as i32 - deleted.len() as i32))
            .map_err(|_| {
                error(format!(
                    "{n_nodes} nodes after {} departures",
                    deleted.len()
                ))
            })?;
        let columns = c.columns(&added, n_added as usize)?;
        let edges = edges(n_nodes, tails, heads)?;
        c.model
            .rebuild(&deleted, n_added, columns, edges)
            .map_err(engine_error)
    })())
}

/// `n_steps` time steps of a compiled STERGM; `list(tails, heads, n_mh)`.
#[extendr]
fn rs_compiled_step(mut c: ExternalPtr<Compiled>, n_steps: i32, seed: &[f64]) -> Robj {
    to_r((|| -> Result<List> {
        let mut rng = rng(seed)?;
        // a failed step changes nothing; the steps before it are kept
        let n_mh = (1..=n_steps)
            .map(|k| {
                c.model
                    .step(&mut rng)
                    .map(|n| n as i32)
                    .map_err(|e| error(format!("step {k} of {n_steps}: {e}")))
            })
            .collect::<Result<Vec<i32>>>()?;
        let (tails, heads) = edgelist(c.model.network());
        Ok(list!(tails = tails, heads = heads, n_mh = n_mh))
    })())
}

/// New controls for a compiled STERGM (as `rs_compile`'s).
#[extendr]
fn rs_compiled_set_control(mut c: ExternalPtr<Compiled>, control_v: &[f64]) -> Robj {
    to_r((|| -> Result<()> {
        let control = control(control_v)?;
        let sampler = c.model.control().sampler;
        if control.sampler != sampler {
            return Err(error(format!(
                "the sampler is fixed when the model is compiled: this model is {}, the control asks for {}; compile it again to change it",
                sampler_name(sampler),
                sampler_name(control.sampler)
            )));
        }
        c.model.set_control(control).map_err(engine_error)
    })())
}

/// A sampler in words, as `compiled_info()` gives it.
fn sampler_name(sampler: Sampler) -> &'static str {
    match sampler {
        Sampler::Chain => "chain",
        Sampler::Separable => "separable",
        Sampler::Exact(Draw::Thinning) => "exact: thinning",
        Sampler::Exact(Draw::Types) => "exact: types",
        // a sampler added to ergmkit after this binding
        _ => "unknown",
    }
}

/// Calibrates the number of proposals per node of a compiled STERGM's steps:
/// `list(flows, per_node, passes, mean, lower, upper, equivalent, threshold,
/// recommended)`, `flows` a list of the flows' `name`, `mean`, `sd`, `tested`
/// and `needed` (NA if none), the candidates' values flow by flow within each
/// candidate.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_compiled_calibrate(
    c: ExternalPtr<Compiled>,
    ladder: &[f64],
    reference: f64,
    replicates: i32,
    margin: f64,
    alpha: f64,
    safety: f64,
    seed: &[f64],
) -> Robj {
    to_r((|| -> Result<List> {
        let mut rng = rng(seed)?;
        let replicates = u32::try_from(replicates).map_err(|_| error("replicates: at least 2"))?;
        let calibration = Calibration {
            ladder: ladder.to_vec(),
            reference,
            replicates,
            margin,
            alpha,
            safety,
        };
        let report = c
            .model
            .calibrate(&calibration, &mut rng)
            .map_err(engine_error)?;
        let flows = &report.flows;
        let flows = list!(
            name = flows.iter().map(|f| f.name.clone()).collect::<Vec<_>>(),
            mean = flows.iter().map(|f| f.mean).collect::<Vec<_>>(),
            sd = flows.iter().map(|f| f.sd).collect::<Vec<_>>(),
            tested = flows.iter().map(|f| f.tested).collect::<Vec<_>>(),
            needed = flows
                .iter()
                .map(|f| f.needed.map_or(Rfloat::na(), |n| Rfloat::from(n as f64)))
                .collect::<Vec<_>>()
        );
        let candidates = &report.candidates;
        let flat =
            |f: &dyn Fn(&Candidate) -> Vec<f64>| candidates.iter().flat_map(f).collect::<Vec<_>>();
        let na = |x: Option<f64>| x.map_or(Rfloat::na(), Rfloat::from);
        Ok(list!(
            flows = flows,
            per_node = candidates.iter().map(|r| r.per_node).collect::<Vec<_>>(),
            passes = candidates.iter().map(|r| r.passes).collect::<Vec<_>>(),
            mean = flat(&|r| r.mean.clone()),
            lower = flat(&|r| r.lower.clone()),
            upper = flat(&|r| r.upper.clone()),
            equivalent = candidates
                .iter()
                .flat_map(|r| r.equivalent.clone())
                .collect::<Vec<_>>(),
            threshold = na(report.threshold),
            recommended = na(report.per_node)
        ))
    })())
}

/// The number of nodes and edges of a compiled STERGM, and its tables' numbers
/// of node types.
#[extendr]
fn rs_compiled_info(c: ExternalPtr<Compiled>) -> List {
    let (f, p) = c.model.n_types();
    let control = c.model.control();
    let (stop, per_node) = match control.stop {
        StopControl::Tergm(_) => ("tergm", f64::NAN),
        StopControl::PerNode(x) => ("per_node", x),
        StopControl::Fixed(_) => ("fixed", f64::NAN),
        // a stopping rule added to ergmkit after this binding
        _ => ("unknown", f64::NAN),
    };
    list!(
        n_nodes = c.model.n_nodes() as i32,
        n_edges = c.model.network().n_edges() as i32,
        types_formation = f as i32,
        types_persistence = p as i32,
        mode = sampler_name(control.sampler),
        stop = stop,
        per_node = Rfloat::from(per_node),
        discordance_fraction = control.discordance_fraction
    )
}

extendr_module! {
    mod ergmkit;
    fn rs_spec_names;
    fn rs_coef_index;
    fn rs_change_stats;
    fn rs_compile;
    fn rs_compiled_sync;
    fn rs_compiled_set_coefs;
    fn rs_compiled_set_attr;
    fn rs_compiled_rebuild;
    fn rs_compiled_step;
    fn rs_compiled_set_control;
    fn rs_compiled_calibrate;
    fn rs_compiled_info;
}
