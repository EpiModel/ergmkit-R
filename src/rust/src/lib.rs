//! R binding of ergmkit, through extendr.
//!
//! A model is its spec as JSON (`ergmkit::ModelSpec`, built by the R side from
//! an ergm formula). Networks come as 1-based edgelists and go back sorted.
//! Attributes come as R vectors, raw, with each categorical attribute's levels
//! as R values: they are coded here, as R's `match()` would, so that no call
//! allocates codes on the R side.
//!
//! Two ways to run:
//! - stateless calls (`rs_stergm`, `rs_draw`, `rs_change_stats`): nothing
//!   lives between calls, so R objects holding specs can be saved, restored
//!   and sent to other processes;
//! - a compiled STERGM (`rs_compile` and the `rs_compiled_*` calls), kept
//!   behind an external pointer and updated between steps.

use ergmkit::term::Context;
use ergmkit::{
    AnyStop, AttrColumn, Attributes, Coefs, CompiledStergm, DiscordTnt, Dyad, DynNet, Model, ModelSpec,
    Network, Rng, StergmModel, StopControl, TergmControl,
};
use extendr_api::prelude::*;
use extendr_api::{Attributes as _, Error, Result};
use std::collections::HashMap;

fn engine_error(e: impl std::fmt::Display) -> Error {
    Error::Other(e.to_string())
}

fn error(message: impl Into<String>) -> Error {
    Error::Other(message.into())
}

/// extendr raises R errors by unwinding: keep Rust's panic messages off
/// stderr (R gets the error's message).
fn quiet() {
    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| std::panic::set_hook(Box::new(|_| {})));
}

/// The spec of a JSON text, checked.
fn parse(json: &str) -> Result<ModelSpec> {
    let spec: ModelSpec = serde_json::from_str(json).map_err(|e| error(format!("model spec: {e}")))?;
    spec.validate().map_err(engine_error)?;
    Ok(spec)
}

/// The step's control, from `c(min_steps, max_steps, pval, add,
/// discordance_fraction, per_node, separable)`: `per_node` 0 means tergm's
/// rule, `separable` 1 the separable step.
struct Control {
    stop: StopControl,
    discordance_fraction: f64,
    separable: bool,
}

fn control(v: &[f64]) -> Result<Control> {
    let &[min, max, pval, add, discordance_fraction, per_node, separable] = v else {
        return Err(error(
            "control: c(min_steps, max_steps, pval, add, discordance_fraction, per_node, separable)",
        ));
    };
    let stop = if per_node > 0.0 {
        StopControl::PerNode(per_node)
    } else {
        StopControl::Tergm(TergmControl { min_steps: min as u32, max_steps: max as u32, pval, add })
    };
    Ok(Control { stop, discordance_fraction, separable: separable != 0.0 })
}

/// The generator of a seed: one number (as `libergmrs::set_seed()`), or two
/// (from R's generator).
fn rng(seed: &[f64]) -> Result<Rng> {
    match *seed {
        [s] => Ok(Rng::seed_from(u64::from(s as i64 as u32))),
        [a, b] => Ok(Rng::seed_from(((a as u64) << 31) ^ (b as u64))),
        _ => Err(error("seed: one or two numbers")),
    }
}

/// The dyads of a 1-based edgelist, checked: nodes in `1..=n_nodes`, no
/// loops, no edge twice.
fn edges(n_nodes: i32, tails: &[i32], heads: &[i32]) -> Result<Vec<Dyad>> {
    if tails.len() != heads.len() {
        return Err(error("the edgelist's columns differ in length"));
    }
    let mut seen = Network::new(n_nodes.max(0) as u32);
    let mut out = Vec::with_capacity(tails.len());
    for (k, (&i, &j)) in tails.iter().zip(heads).enumerate() {
        if !(1..=n_nodes).contains(&i) || !(1..=n_nodes).contains(&j) || i == j {
            return Err(error(format!("edge {}: ({i}, {j}) on {n_nodes} nodes", k + 1)));
        }
        let d = Dyad::new(i as u32 - 1, j as u32 - 1);
        if seen.contains(d) {
            return Err(error(format!("edge {}: ({i}, {j}) given twice", k + 1)));
        }
        seen.insert(d);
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
    (e.iter().map(|&(i, _)| i as i32 + 1).collect(), e.iter().map(|&(_, j)| j as i32 + 1).collect())
}

/// The numbers of an R vector: doubles, integers or logicals (NA as NaN).
fn numbers(x: &Robj) -> Option<Vec<f64>> {
    if let Some(v) = x.as_real_slice() {
        return Some(v.to_vec());
    }
    if let Some(v) = x.as_integer_slice() {
        return Some(v.iter().map(|&c| if c == i32::MIN { f64::NAN } else { f64::from(c) }).collect());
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
            return Ok(Levels::Strings(s.enumerate().map(|(k, v)| (v.to_owned(), k as u32)).collect()));
        }
        let v = numbers(values)
            .ok_or_else(|| error(format!("attribute `{name}`: levels neither numbers nor strings")))?;
        let integral = v.iter().all(|x| x.is_finite() && x.fract() == 0.0);
        let (min, max) = v.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
        if integral && !v.is_empty() && max - min < 65536.0 {
            let mut table = vec![u32::MAX; (max - min) as usize + 1];
            for (k, &x) in v.iter().enumerate() {
                table[(x - min) as usize] = k as u32;
            }
            return Ok(Levels::Dense { min: min as i64, table });
        }
        Ok(Levels::Numbers(v.iter().enumerate().map(|(k, &x)| (number_key(x), k as u32)).collect()))
    }

    /// The code of a number, if it is a level.
    fn number(&self, v: f64) -> Option<u32> {
        match self {
            Levels::Dense { min, table } if v.fract() == 0.0 => {
                let k = (v as i64).checked_sub(*min)?;
                usize::try_from(k).ok().and_then(|k| table.get(k)).copied().filter(|&c| c != u32::MAX)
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
        let outside = |node: usize| {
            error(format!("attribute `{name}`: node {} has a value outside its levels", node + 1))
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
                        .ok_or_else(|| outside(node))
                })
                .collect();
        }
        if let Some(s) = x.as_str_iter() {
            return s.enumerate().map(|(node, v)| self.string(v).ok_or_else(|| outside(node))).collect();
        }
        let v = numbers(x).ok_or_else(|| {
            error(format!("attribute `{name}`: neither numbers, strings, logicals nor a factor"))
        })?;
        v.iter().enumerate().map(|(node, &c)| self.number(c).ok_or_else(|| outside(node))).collect()
    }
}

/// A column of R values: coded with `levels` if categorical, as numbers if
/// numeric.
fn column(name: &str, levels: Option<&Levels>, x: &Robj) -> Result<AttrColumn> {
    if x.is_null() {
        return Err(error(format!("attribute `{name}` is missing")));
    }
    match levels {
        Some(l) => Ok(AttrColumn::Codes(l.encode(name, x)?)),
        None => numbers(x)
            .map(AttrColumn::Values)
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

/// A spec's attribute columns from R's raw vectors and levels, both in the
/// spec's order.
fn columns(spec: &ModelSpec, attrs: &List, levels: &List) -> Result<Vec<AttrColumn>> {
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
        .map(|((a, x), l)| column(&a.name, l.as_ref(), &x))
        .collect()
}

/// A spec's model on `n_nodes` nodes with its attributes, and its coefficients.
fn model(
    spec: &ModelSpec,
    n_nodes: i32,
    attrs: &List,
    levels: &List,
    coefs: &[f64],
) -> Result<(Model, Attributes, Coefs)> {
    let table = spec.attributes(n_nodes as usize, columns(spec, attrs, levels)?).map_err(engine_error)?;
    let model = spec.build(&table).map_err(engine_error)?;
    let coefs = spec.coefs(&model, coefs).map_err(engine_error)?;
    Ok((model, table, coefs))
}

/// A STERGM's specs as given by R: JSON, coefficients, raw attributes and
/// levels; `pers` "" for none.
struct StergmArgs<'a> {
    form: &'a str,
    form_coefs: &'a [f64],
    form_attrs: &'a List,
    form_levels: &'a List,
    pers: &'a str,
    pers_coefs: &'a [f64],
    pers_attrs: &'a List,
    pers_levels: &'a List,
}

/// A STERGM built from its specs: the specs, the model, the shared attribute
/// table and the full coefficients (blocks appended).
struct Stergm {
    form: ModelSpec,
    pers: Option<ModelSpec>,
    model: StergmModel,
    attrs: Attributes,
    form_coefs: Vec<f64>,
    pers_coefs: Option<Vec<f64>>,
}

impl StergmArgs<'_> {
    fn build(&self, n_nodes: i32) -> Result<Stergm> {
        let form = parse(self.form)?;
        let pers = if self.pers.is_empty() { None } else { Some(parse(self.pers)?) };
        let mut attrs = form
            .attributes(n_nodes as usize, columns(&form, self.form_attrs, self.form_levels)?)
            .map_err(engine_error)?;
        if let Some(p) = &pers {
            p.insert_attributes(&mut attrs, columns(p, self.pers_attrs, self.pers_levels)?)
                .map_err(engine_error)?;
        }
        let model = StergmModel {
            formation: form.build(&attrs).map_err(engine_error)?,
            persistence: pers.as_ref().map(|p| p.build(&attrs)).transpose().map_err(engine_error)?,
        };
        let form_coefs = form.model_coefs(self.form_coefs).map_err(engine_error)?;
        let pers_coefs =
            pers.as_ref().map(|p| p.model_coefs(self.pers_coefs)).transpose().map_err(engine_error)?;
        Ok(Stergm { form, pers, model, attrs, form_coefs, pers_coefs })
    }
}

/// ergm's names of a spec's statistics.
#[extendr]
fn rs_spec_names(json: &str) -> Result<Vec<String>> {
    quiet();
    parse(json)?.names().map_err(engine_error)
}

/// The 1-based positions among the spec's statistics of a fit's coefficient
/// names.
#[extendr]
fn rs_coef_index(json: &str, names: Vec<String>) -> Result<Vec<i32>> {
    quiet();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let index = parse(json)?.coef_index(&names).map_err(engine_error)?;
    Ok(index.into_iter().map(|i| i as i32 + 1).collect())
}

/// `n_steps` STERGM time steps from an edgelist; `list(tails, heads, n_mh)`.
/// `pers` "" means no persistence model (formation only).
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_stergm(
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
    n_steps: i32,
    seed: &[f64],
) -> Result<List> {
    quiet();
    let control = control(control_v)?;
    let s = StergmArgs {
        form,
        form_coefs,
        form_attrs: &form_attrs,
        form_levels: &form_levels,
        pers,
        pers_coefs,
        pers_attrs: &pers_attrs,
        pers_levels: &pers_levels,
    }
    .build(n_nodes)?;
    let coefs = s.model.coefs(&s.form_coefs, s.pers_coefs.as_deref()).map_err(engine_error)?;
    let proposal = DiscordTnt::new(control.discordance_fraction).map_err(engine_error)?;
    let mut stop = AnyStop::new(control.stop).map_err(engine_error)?;
    let mut dn = DynNet::new(n_nodes as u32, edges(n_nodes, tails, heads)?);
    let mut rng = rng(seed)?;
    let n_mh = (0..n_steps)
        .map(|_| {
            if control.separable {
                dn.step_separable(&s.model, &coefs, &s.attrs, &mut stop, &mut rng).map_err(engine_error)
            } else {
                Ok(dn.step(&s.model, &coefs, &s.attrs, &proposal, &mut stop, &mut rng))
            }
            .map(|k| k as i32)
        })
        .collect::<Result<Vec<i32>>>()?;
    let (tails, heads) = edgelist(dn.network());
    Ok(list!(tails = tails, heads = heads, n_mh = n_mh))
}

/// An exact draw from a dyad-independent model on `n_nodes` nodes, by Poisson
/// thinning (`method` "thinning") or by node types ("types");
/// `list(tails, heads)`.
#[extendr]
fn rs_draw(
    n_nodes: i32,
    json: &str,
    coefs: &[f64],
    attrs: List,
    levels: List,
    method: &str,
    seed: &[f64],
) -> Result<List> {
    quiet();
    let spec = parse(json)?;
    let (model, table, coefs) = model(&spec, n_nodes, &attrs, &levels, coefs)?;
    let mut rng = rng(seed)?;
    let mut dn = DynNet::new(n_nodes as u32, []);
    match method {
        "thinning" => dn.draw_dyadindep_thinned(&model, &coefs, &table, &mut rng).map(|_| ()),
        "types" => dn.draw_dyadindep(&model, &coefs, &table, &mut rng).map(|_| ()),
        _ => return Err(error(format!("method `{method}`: \"thinning\" or \"types\""))),
    }
    .map_err(engine_error)?;
    let (tails, heads) = edgelist(dn.network());
    Ok(list!(tails = tails, heads = heads))
}

/// The change statistics (with the dyad as an edge minus without) of a spec's
/// statistics for `dyads` of the network of an edgelist: n_dyads x n_stats,
/// by column.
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
) -> Result<Vec<f64>> {
    quiet();
    let spec = parse(json)?;
    let n_stats = spec.n_stats().map_err(engine_error)?;
    let (model, table, _) = model(&spec, n_nodes, &attrs, &levels, &vec![0.0; n_stats])?;
    let mut nw = Network::from_edges(n_nodes as u32, edges(n_nodes, tails, heads)?);
    nw.track_degrees();
    let degrees = nw.degrees().unwrap_or(&[]);
    let ctx = Context { degrees, attrs: &table };
    let dyads = dyads(n_nodes, dyad_tails, dyad_heads)?;
    let n = dyads.len();
    let mut out = vec![0.0; n * n_stats];
    let mut row = vec![0.0; model.len()];
    for (k, &d) in dyads.iter().enumerate() {
        row.fill(0.0);
        model.add_change(&ctx, d, nw.contains(d), &mut row);
        for (s, &x) in row[..n_stats].iter().enumerate() {
            out[s * n + k] = x;
        }
    }
    Ok(out)
}

/// A compiled STERGM kept from step to step: its specs (to map coefficients),
/// its nodes' ids, and each categorical attribute's levels by name (to code
/// raw values).
#[derive(Debug)]
struct Compiled {
    model: CompiledStergm,
    form: ModelSpec,
    pers: Option<ModelSpec>,
    ids: Vec<f64>,
    levels: HashMap<String, Levels>,
}

impl Compiled {
    /// The column of attribute `name` from raw values: coded if categorical.
    fn column(&self, name: &str, x: &Robj) -> Result<AttrColumn> {
        if !self.levels.contains_key(name) && !self.model.attributes().numeric_names().contains(&name) {
            return Err(error(format!("attribute `{name}` is not read by the model")));
        }
        column(name, self.levels.get(name), x)
    }

    /// Every attribute of the model, in its table's order (the categorical ones,
    /// then the numeric ones), from a named list of raw vectors of `len` values.
    fn columns(&self, attrs: &List, len: usize) -> Result<Vec<(String, AttrColumn)>> {
        let given: HashMap<&str, Robj> = attrs.iter().collect();
        let table = self.model.attributes();
        let names = table.categorical_names().into_iter().chain(table.numeric_names());
        names
            .map(|name| {
                let x = given.get(name).ok_or_else(|| error(format!("no attribute `{name}`")))?;
                if x.len() != len {
                    return Err(error(format!("attribute `{name}`: {} values for {len} nodes", x.len())));
                }
                Ok((name.to_owned(), self.column(name, x)?))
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
) -> Result<ExternalPtr<Compiled>> {
    quiet();
    let control = control(control_v)?;
    let ids = numbers(&ids).ok_or_else(|| error("ids: not a numeric vector"))?;
    if ids.len() != n_nodes as usize {
        return Err(error(format!("{} ids for {n_nodes} nodes", ids.len())));
    }
    let s = StergmArgs {
        form,
        form_coefs,
        form_attrs: &form_attrs,
        form_levels: &form_levels,
        pers,
        pers_coefs,
        pers_attrs: &pers_attrs,
        pers_levels: &pers_levels,
    }
    .build(n_nodes)?;
    let mut levels = HashMap::new();
    for (spec, given) in
        std::iter::once((&s.form, &form_levels)).chain(s.pers.as_ref().map(|p| (p, &pers_levels)))
    {
        for (a, l) in spec.attributes.iter().zip(spec_levels(spec, given)?) {
            if let Some(l) = l {
                levels.insert(a.name.clone(), l);
            }
        }
    }
    let mut model = CompiledStergm::new(
        s.model,
        s.attrs,
        &s.form_coefs,
        s.pers_coefs.as_deref(),
        control.stop,
        control.discordance_fraction,
        edges(n_nodes, tails, heads)?,
    )
    .map_err(engine_error)?;
    model.set_separable(control.separable).map_err(engine_error)?;
    Ok(ExternalPtr::new(Compiled { model, form: s.form, pers: s.pers, ids, levels }))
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
) -> Result<()> {
    quiet();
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
        .map(|(_, col)| match col {
            AttrColumn::Codes(v) => AttrColumn::Codes(v[n_kept..].to_vec()),
            AttrColumn::Values(v) => AttrColumn::Values(v[n_kept..].to_vec()),
        })
        .collect();
    let edges = edges(new.len() as i32, tails, heads)?;
    c.model.rebuild(&deleted, new.len() - n_kept, added, edges).map_err(engine_error)?;
    for (name, col) in columns {
        let table = c.model.attributes();
        match col {
            AttrColumn::Codes(v) => {
                let old = table.codes(table.get(&name).map_err(engine_error)?.id);
                let (nodes, codes): (Vec<u32>, Vec<u32>) =
                    (0..n_kept).filter(|&k| old[k] != v[k]).map(|k| (k as u32, v[k])).unzip();
                if !nodes.is_empty() {
                    c.model.update_codes(&name, &nodes, &codes).map_err(engine_error)?;
                }
            }
            AttrColumn::Values(v) => {
                if table.values(table.get_numeric(&name).map_err(engine_error)?.id) != v.as_slice() {
                    c.model.set_values(&name, v).map_err(engine_error)?;
                }
            }
        }
    }
    c.ids = new;
    Ok(())
}

/// New coefficients for a compiled STERGM.
#[extendr]
fn rs_compiled_set_coefs(mut c: ExternalPtr<Compiled>, form_coefs: &[f64], pers_coefs: &[f64]) -> Result<()> {
    quiet();
    let form = c.form.model_coefs(form_coefs).map_err(engine_error)?;
    let pers = c.pers.as_ref().map(|p| p.model_coefs(pers_coefs)).transpose().map_err(engine_error)?;
    c.model.set_coefs(&form, pers.as_deref()).map_err(engine_error)
}

/// New raw values of an attribute: of some nodes (1-based) of a categorical
/// one, or of every node (`nodes` NULL; always for a numeric one).
#[extendr]
fn rs_compiled_set_attr(mut c: ExternalPtr<Compiled>, name: &str, values: Robj, nodes: Robj) -> Result<()> {
    quiet();
    match (c.column(name, &values)?, nodes.as_integer_slice()) {
        (AttrColumn::Codes(codes), Some(nodes)) => {
            let nodes: Vec<u32> = nodes.iter().map(|&v| (v - 1) as u32).collect();
            c.model.update_codes(name, &nodes, &codes).map_err(engine_error)
        }
        (AttrColumn::Codes(codes), None) => c.model.set_codes(name, codes).map_err(engine_error),
        (AttrColumn::Values(v), None) => c.model.set_values(name, v).map_err(engine_error),
        (AttrColumn::Values(_), Some(_)) => {
            Err(error(format!("attribute `{name}`: a numeric attribute takes every node's values")))
        }
    }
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
) -> Result<()> {
    quiet();
    let deleted: Vec<u32> = deleted.iter().map(|&v| (v - 1) as u32).collect();
    let n_added = usize::try_from(n_nodes - (c.model.attributes().n_nodes() as i32 - deleted.len() as i32))
        .map_err(|_| error(format!("{n_nodes} nodes after {} departures", deleted.len())))?;
    let columns = c.columns(&added, n_added)?.into_iter().map(|(_, col)| col).collect();
    let edges = edges(n_nodes, tails, heads)?;
    c.model.rebuild(&deleted, n_added, columns, edges).map_err(engine_error)
}

/// `n_steps` time steps of a compiled STERGM; `list(tails, heads, n_mh)`.
#[extendr]
fn rs_compiled_step(mut c: ExternalPtr<Compiled>, n_steps: i32, seed: &[f64]) -> Result<List> {
    quiet();
    let mut rng = rng(seed)?;
    let n_mh: Vec<i32> = (0..n_steps).map(|_| c.model.step(&mut rng) as i32).collect();
    let (tails, heads) = edgelist(c.model.network());
    Ok(list!(tails = tails, heads = heads, n_mh = n_mh))
}

/// The number of nodes and edges of a compiled STERGM, and its tables' numbers
/// of node types.
#[extendr]
fn rs_compiled_info(c: ExternalPtr<Compiled>) -> List {
    let (f, p) = c.model.n_types();
    list!(
        n_nodes = c.model.attributes().n_nodes() as i32,
        n_edges = c.model.network().n_edges() as i32,
        types_formation = f as i32,
        types_persistence = p as i32
    )
}

extendr_module! {
    mod ergmkit;
    fn rs_spec_names;
    fn rs_coef_index;
    fn rs_stergm;
    fn rs_draw;
    fn rs_change_stats;
    fn rs_compile;
    fn rs_compiled_sync;
    fn rs_compiled_set_coefs;
    fn rs_compiled_set_attr;
    fn rs_compiled_rebuild;
    fn rs_compiled_step;
    fn rs_compiled_info;
}
