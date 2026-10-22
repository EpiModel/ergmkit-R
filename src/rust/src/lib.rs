//! R binding of ergmkit, through extendr.
//!
//! Stateless: a model is its spec as JSON (`ergmkit::ModelSpec`, built by the
//! R side from an ergm formula), and every call takes the network as a
//! 1-based edgelist and returns one, sorted. Nothing lives between calls, so
//! R objects holding specs can be saved, restored and sent to other processes.
//! Attributes come as a list in the spec's order: 0-based integer codes for a
//! categorical attribute, numbers for a numeric one.

use ergmkit::term::Context;
use ergmkit::{
    AttrColumn, Attributes, Coefs, CompiledStergm, DiscordTnt, Dyad, DynNet, Model, ModelSpec, Network, Rng,
    StergmModel, TergmControl, TergmStop,
};
use extendr_api::prelude::*;
use extendr_api::{Attributes as _, Error, Result};
use std::collections::HashMap;

fn engine_error(e: impl std::fmt::Display) -> Error {
    Error::Other(e.to_string())
}

/// extendr raises R errors by unwinding: keep Rust's panic messages off
/// stderr (R gets the error's message).
fn quiet() {
    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| std::panic::set_hook(Box::new(|_| {})));
}

/// The spec of a JSON text, checked.
fn parse(json: &str) -> Result<ModelSpec> {
    let spec: ModelSpec = serde_json::from_str(json).map_err(|e| Error::Other(format!("model spec: {e}")))?;
    spec.validate().map_err(engine_error)?;
    Ok(spec)
}

/// The attribute columns of `spec` from `attrs`, in the spec's order.
fn columns(spec: &ModelSpec, attrs: &List) -> Result<Vec<AttrColumn>> {
    if attrs.len() != spec.attributes.len() {
        return Err(Error::Other(format!(
            "{} attribute vectors for the spec's {} attributes",
            attrs.len(),
            spec.attributes.len()
        )));
    }
    spec.attributes
        .iter()
        .zip(attrs.values())
        .map(|(a, value)| {
            if a.numeric {
                let x = value
                    .as_real_vector()
                    .or_else(|| value.as_integer_slice().map(|v| v.iter().map(|&c| f64::from(c)).collect()))
                    .ok_or_else(|| Error::Other(format!("attribute `{}`: not a numeric vector", a.name)))?;
                return Ok(AttrColumn::Values(x));
            }
            let codes = value
                .as_integer_slice()
                .ok_or_else(|| Error::Other(format!("attribute `{}`: not integer codes", a.name)))?;
            let codes = codes
                .iter()
                .enumerate()
                .map(|(node, &c)| {
                    u32::try_from(c).map_err(|_| {
                        Error::Other(format!(
                            "attribute `{}`: node {} has a value outside its levels",
                            a.name,
                            node + 1
                        ))
                    })
                })
                .collect::<Result<Vec<u32>>>()?;
            Ok(AttrColumn::Codes(codes))
        })
        .collect()
}

/// The generator of a seed: one number (as `libergmrs::set_seed()`), or two
/// (from R's generator).
fn rng(seed: &[f64]) -> Result<Rng> {
    match *seed {
        [s] => Ok(Rng::seed_from(u64::from(s as i64 as u32))),
        [a, b] => Ok(Rng::seed_from(((a as u64) << 31) ^ (b as u64))),
        _ => Err(Error::Other("seed: one or two numbers".into())),
    }
}

/// The dyads of a 1-based edgelist, checked: nodes in `1..=n_nodes`, no
/// loops, no edge twice.
fn edges(n_nodes: i32, tails: &[i32], heads: &[i32]) -> Result<Vec<Dyad>> {
    if tails.len() != heads.len() {
        return Err(Error::Other("the edgelist's columns differ in length".into()));
    }
    let mut seen = Network::new(n_nodes.max(0) as u32);
    let mut out = Vec::with_capacity(tails.len());
    for (k, (&i, &j)) in tails.iter().zip(heads).enumerate() {
        if !(1..=n_nodes).contains(&i) || !(1..=n_nodes).contains(&j) || i == j {
            return Err(Error::Other(format!("edge {}: ({i}, {j}) on {n_nodes} nodes", k + 1)));
        }
        let d = Dyad::new(i as u32 - 1, j as u32 - 1);
        if seen.contains(d) {
            return Err(Error::Other(format!("edge {}: ({i}, {j}) given twice", k + 1)));
        }
        seen.insert(d);
        out.push(d);
    }
    Ok(out)
}

/// Dyads to query, 1-based: nodes in `1..=n_nodes`, no loops.
fn dyads(n_nodes: i32, tails: &[i32], heads: &[i32]) -> Result<Vec<Dyad>> {
    if tails.len() != heads.len() {
        return Err(Error::Other("the dyads' columns differ in length".into()));
    }
    tails
        .iter()
        .zip(heads)
        .map(|(&i, &j)| {
            if (1..=n_nodes).contains(&i) && (1..=n_nodes).contains(&j) && i != j {
                Ok(Dyad::new(i as u32 - 1, j as u32 - 1))
            } else {
                Err(Error::Other(format!("dyad ({i}, {j}) on {n_nodes} nodes")))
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

/// A spec's model on `n` nodes with its attributes, and its full coefficients.
fn model(
    spec: &ModelSpec,
    n_nodes: i32,
    attrs: &List,
    coefs: &[f64],
) -> Result<(Model, Attributes, Vec<f64>)> {
    let table = spec.attributes(n_nodes as usize, columns(spec, attrs)?).map_err(engine_error)?;
    let model = spec.build(&table).map_err(engine_error)?;
    let coefs = spec.model_coefs(coefs).map_err(engine_error)?;
    Ok((model, table, coefs))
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
/// `pers` "" means no persistence model (formation only). `control`:
/// `c(min_steps, max_steps, pval, add, discordance_fraction)`.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_stergm(
    n_nodes: i32,
    tails: &[i32],
    heads: &[i32],
    form: &str,
    form_coefs: &[f64],
    form_attrs: List,
    pers: &str,
    pers_coefs: &[f64],
    pers_attrs: List,
    control: &[f64],
    n_steps: i32,
    seed: &[f64],
) -> Result<List> {
    quiet();
    let &[min, max, pval, add, df] = control else {
        return Err(Error::Other("control: c(min_steps, max_steps, pval, add, discordance_fraction)".into()));
    };
    let form = parse(form)?;
    let pers = if pers.is_empty() { None } else { Some(parse(pers)?) };
    let mut attrs = form.attributes(n_nodes as usize, columns(&form, &form_attrs)?).map_err(engine_error)?;
    if let Some(p) = &pers {
        p.insert_attributes(&mut attrs, columns(p, &pers_attrs)?).map_err(engine_error)?;
    }
    let model = StergmModel {
        formation: form.build(&attrs).map_err(engine_error)?,
        persistence: pers.as_ref().map(|p| p.build(&attrs)).transpose().map_err(engine_error)?,
    };
    let pers_coefs = pers.as_ref().map(|p| p.model_coefs(pers_coefs)).transpose().map_err(engine_error)?;
    let coefs = model
        .coefs(&form.model_coefs(form_coefs).map_err(engine_error)?, pers_coefs.as_deref())
        .map_err(engine_error)?;
    let proposal = DiscordTnt::new(df).map_err(engine_error)?;
    let mut stop = TergmStop::new(TergmControl { min_steps: min as u32, max_steps: max as u32, pval, add })
        .map_err(engine_error)?;
    let mut dn = DynNet::new(n_nodes as u32, edges(n_nodes, tails, heads)?);
    let mut rng = rng(seed)?;
    let n_mh: Vec<i32> = (0..n_steps)
        .map(|_| dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng) as i32)
        .collect();
    let (tails, heads) = edgelist(dn.network());
    Ok(list!(tails = tails, heads = heads, n_mh = n_mh))
}

/// An exact draw from a dyad-independent model on `n_nodes` nodes, by Poisson
/// thinning (`method` "thinning") or by node types ("types");
/// `list(tails, heads)`.
#[extendr]
fn rs_draw(n_nodes: i32, json: &str, coefs: &[f64], attrs: List, method: &str, seed: &[f64]) -> Result<List> {
    quiet();
    let spec = parse(json)?;
    let (model, table, coefs) = model(&spec, n_nodes, &attrs, coefs)?;
    let coefs = Coefs::new(&model, &coefs).map_err(engine_error)?;
    let mut rng = rng(seed)?;
    let mut dn = DynNet::new(n_nodes as u32, []);
    match method {
        "thinning" => dn.draw_dyadindep_thinned(&model, &coefs, &table, &mut rng).map(|_| ()),
        "types" => dn.draw_dyadindep(&model, &coefs, &table, &mut rng).map(|_| ()),
        _ => return Err(Error::Other(format!("method `{method}`: \"thinning\" or \"types\""))),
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
    dyad_tails: &[i32],
    dyad_heads: &[i32],
) -> Result<Vec<f64>> {
    quiet();
    let spec = parse(json)?;
    let n_stats = spec.n_stats().map_err(engine_error)?;
    let (model, table, _) = model(&spec, n_nodes, &attrs, &vec![0.0; n_stats])?;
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

/// A compiled STERGM kept from step to step, with the specs its attributes
/// are coded by and, once tracked (`rs_compiled_track`), its nodes' ids and
/// each categorical attribute's levels as R values, for `rs_compiled_sync`.
#[derive(Debug)]
struct Compiled {
    model: CompiledStergm,
    form: ModelSpec,
    pers: Option<ModelSpec>,
    ids: Vec<f64>,
    levels: HashMap<String, Levels>,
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

/// The numbers of an integer or double R vector.
fn numbers(x: &Robj) -> Option<Vec<f64>> {
    x.as_real_vector().or_else(|| x.as_integer_slice().map(|v| v.iter().map(|&c| f64::from(c)).collect()))
}

impl Levels {
    /// The levels of a vector of R values (numbers or strings), in code order.
    fn new(name: &str, values: &Robj) -> Result<Levels> {
        if let Some(s) = values.as_str_iter() {
            return Ok(Levels::Strings(s.enumerate().map(|(k, v)| (v.to_owned(), k as u32)).collect()));
        }
        let v = numbers(values)
            .ok_or_else(|| Error::Other(format!("attribute `{name}`: levels neither numbers nor strings")))?;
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

    /// The codes of an R vector of values (numbers, strings or a factor).
    fn encode(&self, name: &str, x: &Robj) -> Result<Vec<u32>> {
        let outside = |node: usize| {
            Error::Other(format!("attribute `{name}`: node {} has a value outside its levels", node + 1))
        };
        if x.inherits("factor") {
            let labels: Vec<Option<u32>> = x
                .get_attrib("levels")
                .and_then(|l| l.as_str_iter().map(|s| s.map(|s| self.string(s)).collect()))
                .ok_or_else(|| Error::Other(format!("attribute `{name}`: a factor without levels")))?;
            let codes = x.as_integer_slice().unwrap_or(&[]);
            return codes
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
        if let Some(v) = x.as_integer_slice() {
            return v
                .iter()
                .enumerate()
                .map(|(node, &c)| {
                    if c == i32::MIN { None } else { self.number(f64::from(c)) }.ok_or_else(|| outside(node))
                })
                .collect();
        }
        if let Some(v) = x.as_real_slice() {
            return v
                .iter()
                .enumerate()
                .map(|(node, &c)| self.number(c).ok_or_else(|| outside(node)))
                .collect();
        }
        if let Some(s) = x.as_str_iter() {
            return s.enumerate().map(|(node, v)| self.string(v).ok_or_else(|| outside(node))).collect();
        }
        Err(Error::Other(format!("attribute `{name}`: neither numbers, strings nor a factor")))
    }
}

/// The models and the shared attribute table of a STERGM's specs.
fn stergm_parts(
    n_nodes: i32,
    form: &ModelSpec,
    form_attrs: &List,
    pers: Option<&ModelSpec>,
    pers_attrs: &List,
) -> Result<(StergmModel, Attributes)> {
    let mut attrs = form.attributes(n_nodes as usize, columns(form, form_attrs)?).map_err(engine_error)?;
    if let Some(p) = pers {
        p.insert_attributes(&mut attrs, columns(p, pers_attrs)?).map_err(engine_error)?;
    }
    let model = StergmModel {
        formation: form.build(&attrs).map_err(engine_error)?,
        persistence: pers.map(|p| p.build(&attrs)).transpose().map_err(engine_error)?,
    };
    Ok((model, attrs))
}

/// The full coefficients of both specs (the blocks appended).
fn model_coefs(c: &Compiled, form_coefs: &[f64], pers_coefs: &[f64]) -> Result<(Vec<f64>, Option<Vec<f64>>)> {
    let form = c.form.model_coefs(form_coefs).map_err(engine_error)?;
    let pers = c.pers.as_ref().map(|p| p.model_coefs(pers_coefs)).transpose().map_err(engine_error)?;
    Ok((form, pers))
}

/// Compiles a STERGM on the network of an edgelist. `pers` "" means no
/// persistence model. `control`: `c(min_steps, max_steps, pval, add,
/// discordance_fraction)`.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_compile(
    n_nodes: i32,
    tails: &[i32],
    heads: &[i32],
    form: &str,
    form_coefs: &[f64],
    form_attrs: List,
    pers: &str,
    pers_coefs: &[f64],
    pers_attrs: List,
    control: &[f64],
) -> Result<ExternalPtr<Compiled>> {
    quiet();
    let &[min, max, pval, add, df] = control else {
        return Err(Error::Other("control: c(min_steps, max_steps, pval, add, discordance_fraction)".into()));
    };
    let form = parse(form)?;
    let pers = if pers.is_empty() { None } else { Some(parse(pers)?) };
    let (model, attrs) = stergm_parts(n_nodes, &form, &form_attrs, pers.as_ref(), &pers_attrs)?;
    let form_full = form.model_coefs(form_coefs).map_err(engine_error)?;
    let pers_full = pers.as_ref().map(|p| p.model_coefs(pers_coefs)).transpose().map_err(engine_error)?;
    let control = TergmControl { min_steps: min as u32, max_steps: max as u32, pval, add };
    let model = CompiledStergm::new(
        model,
        attrs,
        &form_full,
        pers_full.as_deref(),
        control,
        df,
        edges(n_nodes, tails, heads)?,
    )
    .map_err(engine_error)?;
    Ok(ExternalPtr::new(Compiled { model, form, pers, ids: Vec::new(), levels: HashMap::new() }))
}

/// Tracks a compiled STERGM's nodes for `rs_compiled_sync`: their ids (numbers,
/// one per node) and each categorical attribute's levels as R values (a named
/// list, in code order).
#[extendr]
fn rs_compiled_track(mut c: ExternalPtr<Compiled>, ids: Robj, levels: List) -> Result<()> {
    quiet();
    let ids = numbers(&ids).ok_or_else(|| Error::Other("ids: not a numeric vector".into()))?;
    if ids.len() != c.model.attributes().n_nodes() {
        return Err(Error::Other(format!("{} ids for {} nodes", ids.len(), c.model.attributes().n_nodes())));
    }
    let given: HashMap<&str, Robj> = levels.iter().collect();
    let mut out = HashMap::new();
    for name in c.model.attributes().categorical_names() {
        let v = given.get(name).ok_or_else(|| Error::Other(format!("no levels for attribute `{name}`")))?;
        let n_levels = c.model.attributes().get(name).map_err(engine_error)?.levels;
        if v.len() != n_levels as usize {
            return Err(Error::Other(format!(
                "attribute `{name}`: {} levels where the model has {n_levels}",
                v.len()
            )));
        }
        out.insert(name.to_owned(), Levels::new(name, v)?);
    }
    c.ids = ids;
    c.levels = out;
    Ok(())
}

/// The population and network of a tracked compiled STERGM now: the nodes' ids
/// (the kept ones matched in order to the last ones: the others departed, the
/// new ones after the last match arrived), every attribute's raw values (a
/// named list), and the network of an edgelist on these nodes. One rebuild,
/// then the kept nodes whose codes or values changed.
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
    let new = numbers(&ids).ok_or_else(|| Error::Other("ids: not a numeric vector".into()))?;
    let (cat, num): (Vec<String>, Vec<String>) = {
        let table = c.model.attributes();
        (
            table.categorical_names().into_iter().map(str::to_owned).collect(),
            table.numeric_names().into_iter().map(str::to_owned).collect(),
        )
    };
    if c.levels.len() != cat.len() {
        return Err(Error::Other("the model's nodes are not tracked (rs_compiled_track)".into()));
    }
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
    let given: HashMap<&str, Robj> = attrs.iter().collect();
    let column = |name: &str| -> Result<&Robj> {
        let x = given.get(name).ok_or_else(|| Error::Other(format!("no attribute `{name}`")))?;
        if x.len() != new.len() {
            return Err(Error::Other(format!(
                "attribute `{name}`: {} values for {} ids",
                x.len(),
                new.len()
            )));
        }
        Ok(x)
    };
    let codes =
        cat.iter().map(|name| c.levels[name].encode(name, column(name)?)).collect::<Result<Vec<_>>>()?;
    let values = num
        .iter()
        .map(|name| {
            numbers(column(name)?)
                .ok_or_else(|| Error::Other(format!("attribute `{name}`: not a numeric vector")))
        })
        .collect::<Result<Vec<_>>>()?;
    let added = codes
        .iter()
        .map(|v| AttrColumn::Codes(v[n_kept..].to_vec()))
        .chain(values.iter().map(|v| AttrColumn::Values(v[n_kept..].to_vec())))
        .collect();
    let edges = edges(new.len() as i32, tails, heads)?;
    c.model.rebuild(&deleted, new.len() - n_kept, added, edges).map_err(engine_error)?;
    for (name, v) in cat.iter().zip(&codes) {
        let (nodes, changed): (Vec<u32>, Vec<u32>) = {
            let table = c.model.attributes();
            let old = table.codes(table.get(name).map_err(engine_error)?.id);
            (0..n_kept).filter(|&k| old[k] != v[k]).map(|k| (k as u32, v[k])).unzip()
        };
        if !nodes.is_empty() {
            c.model.update_codes(name, &nodes, &changed).map_err(engine_error)?;
        }
    }
    for (name, v) in num.iter().zip(values) {
        let table = c.model.attributes();
        if table.values(table.get_numeric(name).map_err(engine_error)?.id) != v.as_slice() {
            c.model.set_values(name, v).map_err(engine_error)?;
        }
    }
    c.ids = new;
    Ok(())
}

/// New coefficients for a compiled STERGM.
#[extendr]
fn rs_compiled_set_coefs(mut c: ExternalPtr<Compiled>, form_coefs: &[f64], pers_coefs: &[f64]) -> Result<()> {
    quiet();
    let (form, pers) = model_coefs(&c, form_coefs, pers_coefs)?;
    c.model.set_coefs(&form, pers.as_deref()).map_err(engine_error)
}

/// New codes (0-based) of a categorical attribute for some nodes (1-based).
#[extendr]
fn rs_compiled_set_codes(
    mut c: ExternalPtr<Compiled>,
    name: &str,
    nodes: &[i32],
    codes: &[i32],
) -> Result<()> {
    quiet();
    let nodes: Vec<u32> = nodes.iter().map(|&v| (v - 1) as u32).collect();
    let codes = codes
        .iter()
        .map(|&x| {
            u32::try_from(x)
                .map_err(|_| Error::Other(format!("attribute `{name}`: a value outside its levels")))
        })
        .collect::<Result<Vec<u32>>>()?;
    c.model.update_codes(name, &nodes, &codes).map_err(engine_error)
}

/// New values of a numeric attribute, for every node.
#[extendr]
fn rs_compiled_set_values(mut c: ExternalPtr<Compiled>, name: &str, values: &[f64]) -> Result<()> {
    quiet();
    c.model.set_values(name, values.to_vec()).map_err(engine_error)
}

/// Departures (1-based ids), arrivals (a named list of their coded
/// attributes: every attribute of the specs), the new population's size and
/// the network of an edgelist on it, in one rebuild.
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
    let mut by_name: std::collections::HashMap<String, Robj> =
        added.iter().map(|(name, value)| (name.to_owned(), value)).collect();
    let attrs = c.model.attributes();
    let (cat, num): (Vec<String>, Vec<String>) = (
        attrs.categorical_names().into_iter().map(str::to_owned).collect(),
        attrs.numeric_names().into_iter().map(str::to_owned).collect(),
    );
    let mut columns = Vec::new();
    for name in &cat {
        let v =
            by_name.remove(name).ok_or_else(|| Error::Other(format!("arrivals: no attribute `{name}`")))?;
        let codes = v
            .as_integer_slice()
            .ok_or_else(|| Error::Other(format!("arrivals: attribute `{name}`: not integer codes")))?
            .iter()
            .map(|&x| {
                u32::try_from(x).map_err(|_| {
                    Error::Other(format!("arrivals: attribute `{name}`: a value outside its levels"))
                })
            })
            .collect::<Result<Vec<u32>>>()?;
        columns.push(AttrColumn::Codes(codes));
    }
    for name in &num {
        let v =
            by_name.remove(name).ok_or_else(|| Error::Other(format!("arrivals: no attribute `{name}`")))?;
        let x = v
            .as_real_vector()
            .ok_or_else(|| Error::Other(format!("arrivals: attribute `{name}`: not a numeric vector")))?;
        columns.push(AttrColumn::Values(x));
    }
    let n_added = usize::try_from(n_nodes - (c.model.attributes().n_nodes() as i32 - deleted.len() as i32))
        .map_err(|_| Error::Other(format!("{n_nodes} nodes after {} departures", deleted.len())))?;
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
    fn rs_compiled_set_coefs;
    fn rs_compiled_set_codes;
    fn rs_compiled_set_values;
    fn rs_compiled_rebuild;
    fn rs_compiled_step;
    fn rs_compiled_info;
    fn rs_compiled_track;
    fn rs_compiled_sync;
}
