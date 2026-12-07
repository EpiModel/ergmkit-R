//! A compiled STERGM kept from step to step, behind an external pointer:
//! compiled once (`rs_compile`), then brought to the population and network
//! of each step (`rs_compiled_sync`), given new coefficients or controls, and
//! stepped.

use crate::input::{edges, parse_calibration, parse_control, parse_spec, seeded_generator};
use crate::levels::{Levels, column, numbers, spec_columns, spec_levels};
use crate::{error, to_r};
use ergmkit::{AttributeColumn, Columns, CompiledStergm, ModelInput, Network};
use extendr_api::Result;
use extendr_api::prelude::*;
use std::collections::HashMap;

/// A compiled STERGM kept from step to step: its nodes' ids, and the
/// attributes its specs read by name, with each categorical one's levels (to
/// code raw values).
#[derive(Debug)]
struct Compiled {
    model: CompiledStergm,
    node_ids: Vec<f64>,
    attribute_names: Vec<String>,
    attribute_levels: HashMap<String, Levels>,
}

impl Compiled {
    /// Every attribute of the model from a named list of raw vectors of
    /// `n_nodes` values.
    fn columns(&self, node_attributes: &List, n_nodes: usize) -> Result<Columns> {
        let given: HashMap<&str, Robj> = node_attributes.iter().collect();
        self.attribute_names
            .iter()
            .map(|name| {
                let values = given
                    .get(name.as_str())
                    .ok_or_else(|| error(format!("no attribute `{name}`")))?;
                if values.len() != n_nodes {
                    return Err(error(format!(
                        "attribute `{name}`: {} values for {n_nodes} nodes",
                        values.len()
                    )));
                }
                let column = column(name, self.attribute_levels.get(name), values)?;
                Ok((name.clone(), column))
            })
            .collect()
    }
}

/// The compiled model behind an external pointer: an error, not a panic, for
/// an invalid pointer (a model saved and restored).
fn compiled_model(pointer: &Robj) -> Result<ExternalPtr<Compiled>> {
    ExternalPtr::try_from(pointer).map_err(|_| {
        error("the compiled model's pointer is invalid (a model saved and restored?): compile it again")
    })
}

/// The edges of `network`, 1-based and sorted: tails, heads.
fn sorted_edgelist(network: &Network) -> (Vec<i32>, Vec<i32>) {
    let mut edges: Vec<(u32, u32)> = network.edges().iter().map(|d| d.nodes()).collect();
    edges.sort_unstable();
    (
        edges.iter().map(|&(i, _)| i as i32 + 1).collect(),
        edges.iter().map(|&(_, j)| j as i32 + 1).collect(),
    )
}

/// Compiles a STERGM on the network of an edgelist (a two-column matrix of
/// 1-based nodes), for the nodes of `node_ids`. Each model comes as its spec
/// (JSON), its coefficients, and the raw values and levels of its attributes
/// in the spec's order; the persistence model's spec and coefficients are
/// `NULL` for none. The control is the crate's, as JSON.
#[extendr]
#[allow(
    clippy::too_many_arguments,
    reason = "R passes each input of the two models as its own vector"
)]
fn rs_compile(
    n_nodes: i32,
    edgelist: &[i32],
    formation_json: &str,
    formation_coefs: &[f64],
    formation_values: List,
    formation_levels: List,
    persistence_json: Nullable<&str>,
    persistence_coefs: Nullable<&[f64]>,
    persistence_values: List,
    persistence_levels: List,
    control_json: &str,
    node_ids: Robj,
) -> Robj {
    to_r((|| -> Result<ExternalPtr<Compiled>> {
        let control = parse_control(control_json)?;
        let node_ids = numbers(&node_ids).ok_or_else(|| error("ids: not a numeric vector"))?;
        if node_ids.len() != n_nodes as usize {
            return Err(error(format!("{} ids for {n_nodes} nodes", node_ids.len())));
        }
        let formation = parse_spec(formation_json)?;
        let persistence = match (persistence_json, persistence_coefs) {
            (Nullable::NotNull(json), Nullable::NotNull(coefs)) => Some((parse_spec(json)?, coefs)),
            (Nullable::Null, Nullable::Null) => None,
            _ => {
                return Err(error(
                    "a persistence model has a spec and coefficients: both, or neither",
                ));
            }
        };
        let mut columns = spec_columns(&formation, &formation_values, &formation_levels)?;
        if let Some((spec, _)) = &persistence {
            for (name, column) in spec_columns(spec, &persistence_values, &persistence_levels)? {
                if !columns.iter().any(|(known, _)| *known == name) {
                    columns.push((name, column));
                }
            }
        }
        let mut attribute_names = Vec::new();
        let mut attribute_levels = HashMap::new();
        let specs = std::iter::once((&formation, &formation_levels)).chain(
            persistence
                .as_ref()
                .map(|(spec, _)| (spec, &persistence_levels)),
        );
        for (spec, levels) in specs {
            for (attribute, levels) in spec.attributes.iter().zip(spec_levels(spec, levels)?) {
                if !attribute_names.contains(&attribute.name) {
                    attribute_names.push(attribute.name.clone());
                }
                if let Some(levels) = levels {
                    attribute_levels.insert(attribute.name.clone(), levels);
                }
            }
        }
        let model = CompiledStergm::new(
            ModelInput::new(&formation, formation_coefs),
            persistence
                .as_ref()
                .map(|(spec, coefs)| ModelInput::new(spec, coefs)),
            n_nodes as u32,
            columns,
            edges(n_nodes, edgelist)?,
            control,
        )
        .map_err(error)?;
        Ok(ExternalPtr::new(Compiled {
            model,
            node_ids,
            attribute_names,
            attribute_levels,
        }))
    })())
}

/// The population and network of a compiled STERGM now: the nodes' ids (the
/// kept ones matched in order to the last ones: the others departed, the new
/// ones after the last match arrived), every attribute's raw values (a named
/// list), and the network of an edgelist on these nodes. One rebuild, then the
/// kept nodes whose codes or values changed.
#[extendr]
fn rs_compiled_sync(pointer: Robj, ids: Robj, node_attributes: List, edgelist: &[i32]) -> Robj {
    to_r((|| -> Result<()> {
        let mut compiled = compiled_model(&pointer)?;
        let compiled = &mut *compiled;
        let new_ids = numbers(&ids).ok_or_else(|| error("ids: not a numeric vector"))?;
        let old_ids = &compiled.node_ids;
        // each id matched to the next equal old one; the old ones skipped departed
        let (mut departures, mut old_position, mut n_kept) = (Vec::new(), 0, new_ids.len());
        for (position, &id) in new_ids.iter().enumerate() {
            while old_position < old_ids.len() && old_ids[old_position] != id {
                departures.push(old_position as u32);
                old_position += 1;
            }
            if old_position == old_ids.len() {
                n_kept = position;
                break;
            }
            old_position += 1;
        }
        departures.extend(old_position as u32..old_ids.len() as u32);
        let columns = compiled.columns(&node_attributes, new_ids.len())?;
        let arrivals = columns
            .iter()
            .map(|(name, column)| {
                let arrived = match column {
                    AttributeColumn::Codes(codes) => {
                        AttributeColumn::Codes(codes[n_kept..].to_vec())
                    }
                    AttributeColumn::Values(values) => {
                        AttributeColumn::Values(values[n_kept..].to_vec())
                    }
                };
                (name.clone(), arrived)
            })
            .collect();
        let edges = edges(new_ids.len() as i32, edgelist)?;
        let n_arrivals = (new_ids.len() - n_kept) as u32;
        compiled
            .model
            .rebuild(&departures, n_arrivals, arrivals, edges)
            .map_err(error)?;
        // the crate updates only the nodes whose codes or values changed
        for (name, column) in columns {
            match column {
                AttributeColumn::Codes(codes) => compiled.model.set_codes(&name, codes),
                AttributeColumn::Values(values) => compiled.model.set_values(&name, values),
            }
            .map_err(error)?;
        }
        compiled.node_ids = new_ids;
        Ok(())
    })())
}

/// New coefficients for a compiled STERGM; the persistence ones `NULL` for a
/// model without persistence.
#[extendr]
fn rs_compiled_set_coefs(
    pointer: Robj,
    formation_coefs: &[f64],
    persistence_coefs: Nullable<&[f64]>,
) -> Robj {
    to_r((|| -> Result<()> {
        let mut compiled = compiled_model(&pointer)?;
        let persistence_coefs = match persistence_coefs {
            Nullable::NotNull(coefs) => Some(coefs),
            Nullable::Null => None,
        };
        compiled
            .model
            .set_coefs(formation_coefs, persistence_coefs)
            .map_err(error)
    })())
}

/// `n_steps` time steps of a compiled STERGM: `list(tails, heads,
/// n_proposals)`, the number of proposals of each step.
#[extendr]
fn rs_compiled_step(pointer: Robj, n_steps: i32, seed: &[f64]) -> Robj {
    to_r((|| -> Result<List> {
        let mut compiled = compiled_model(&pointer)?;
        let mut generator = seeded_generator(seed)?;
        // a failed step changes nothing; the steps before it are kept
        let n_proposals = (1..=n_steps)
            .map(|step| {
                compiled
                    .model
                    .step(&mut generator)
                    .map(|n| n as i32)
                    .map_err(|e| error(format!("step {step} of {n_steps}: {e}")))
            })
            .collect::<Result<Vec<i32>>>()?;
        let (tails, heads) = sorted_edgelist(compiled.model.network());
        Ok(list!(
            tails = tails,
            heads = heads,
            n_proposals = n_proposals
        ))
    })())
}

/// New controls for a compiled STERGM (the crate's, as JSON), with the
/// sampler it was compiled with.
#[extendr]
fn rs_compiled_set_control(pointer: Robj, control_json: &str) -> Robj {
    to_r((|| -> Result<()> {
        let mut compiled = compiled_model(&pointer)?;
        let control = parse_control(control_json)?;
        let sampler = compiled.model.control().sampler;
        if control.sampler != sampler {
            let as_json = |s| serde_json::to_string(&s).map_err(error);
            return Err(error(format!(
                "the sampler is fixed when the model is compiled: this model's is {}, the control asks for {}; compile it again to change it",
                as_json(sampler)?,
                as_json(control.sampler)?
            )));
        }
        compiled.model.set_control(control).map_err(error)
    })())
}

/// Calibrates the number of proposals per node of a compiled STERGM's steps,
/// with the crate's settings as JSON: the crate's report, as JSON.
#[extendr]
fn rs_compiled_calibrate(pointer: Robj, calibration_json: &str, seed: &[f64]) -> Robj {
    to_r((|| -> Result<String> {
        let compiled = compiled_model(&pointer)?;
        let calibration = parse_calibration(calibration_json)?;
        let mut generator = seeded_generator(seed)?;
        let report = compiled
            .model
            .calibrate(&calibration, &mut generator)
            .map_err(error)?;
        serde_json::to_string(&report).map_err(error)
    })())
}

/// The number of nodes and edges of a compiled STERGM, its tables' numbers of
/// node types, and its control (the crate's, as JSON).
#[extendr]
fn rs_compiled_summary(pointer: Robj) -> Robj {
    to_r((|| -> Result<List> {
        let compiled = compiled_model(&pointer)?;
        let (n_types_formation, n_types_persistence) = compiled.model.n_types();
        let control = serde_json::to_string(&compiled.model.control()).map_err(error)?;
        Ok(list!(
            n_nodes = compiled.model.n_nodes() as i32,
            n_edges = compiled.model.network().n_edges() as i32,
            n_types_formation = n_types_formation as i32,
            n_types_persistence = n_types_persistence as i32,
            control = control
        ))
    })())
}

extendr_module! {
    mod compiled;
    fn rs_compile;
    fn rs_compiled_sync;
    fn rs_compiled_set_coefs;
    fn rs_compiled_step;
    fn rs_compiled_set_control;
    fn rs_compiled_calibrate;
    fn rs_compiled_summary;
}
