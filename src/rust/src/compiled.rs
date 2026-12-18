//! A compiled STERGM kept from step to step, behind an external pointer:
//! compiled once (`rs_compile`), then brought to the population and network
//! of each step (`rs_compiled_sync`), given new coefficients or controls, and
//! stepped.

use crate::counts::Counts;
use crate::input::{
    coefficients, count, edges, parse_calibration, parse_control, parse_spec, seeded_generator,
};
use crate::levels::{Levels, column, spec_columns, spec_levels};
use crate::{error, to_r};
use ergmkit::{Columns, CompiledStergm, ModelInput, Network};
use extendr_api::Result;
use extendr_api::prelude::*;
use std::collections::HashMap;

/// A compiled STERGM kept from step to step, and the attributes its specs
/// read by name, with each categorical one's levels (to code raw values).
#[derive(Debug)]
struct Compiled {
    model: CompiledStergm,
    attribute_names: Vec<String>,
    attribute_levels: HashMap<String, Levels>,
}

impl Compiled {
    /// Every attribute of the model from a named list of raw vectors of
    /// `n_nodes` values, and one of the texts R gave for their numbers
    /// (`NumberTexts`), by the same names, or `NULL`.
    fn columns(
        &self,
        node_attributes: &List,
        number_labels: &Robj,
        n_nodes: usize,
    ) -> Result<Columns> {
        let given: HashMap<&str, Robj> = node_attributes.iter().collect();
        let number_labels = if number_labels.is_null() {
            List::new(0)
        } else {
            List::try_from(number_labels)
                .map_err(|_| error("number labels: not a list by attribute"))?
        };
        let labels_by_name: HashMap<&str, Robj> = number_labels.iter().collect();
        let no_labels = Robj::from(());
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
                let labels = labels_by_name.get(name.as_str()).unwrap_or(&no_labels);
                let column = column(name, self.attribute_levels.get(name), values, labels)?;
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
/// 1-based nodes) on `n_nodes` nodes. Each model comes as its spec (JSON), its
/// coefficients, and the raw values, levels and texts of numbers
/// (`NumberTexts`) of its attributes in the spec's order; the persistence
/// model's spec and coefficients are `NULL` for none. The control is the
/// crate's, as JSON.
#[extendr]
#[allow(
    clippy::too_many_arguments,
    reason = "R passes each input of the two models as its own vector"
)]
fn rs_compile(
    n_nodes: Robj,
    edgelist: Robj,
    formation_json: &str,
    formation_coefs: Robj,
    formation_values: List,
    formation_levels: List,
    formation_number_labels: List,
    persistence_json: Nullable<&str>,
    persistence_coefs: Robj,
    persistence_values: List,
    persistence_levels: List,
    persistence_number_labels: List,
    control_json: &str,
) -> Robj {
    to_r((|| -> Result<ExternalPtr<Compiled>> {
        // fewer than 2 nodes: the crate's error
        let n_nodes = count(&n_nodes, "n_nodes", 0)?;
        let control = parse_control(control_json)?;
        let formation = parse_spec(formation_json)?;
        let formation_coefs = coefficients(&formation_coefs, "the formation model's coefficients")?;
        let persistence_coefs = (!persistence_coefs.is_null())
            .then(|| coefficients(&persistence_coefs, "the persistence model's coefficients"))
            .transpose()?;
        let persistence = match (persistence_json, persistence_coefs) {
            (Nullable::NotNull(json), Some(coefs)) => Some((parse_spec(json)?, coefs)),
            (Nullable::Null, None) => None,
            _ => {
                return Err(error(
                    "a persistence model has a spec and coefficients: both, or neither",
                ));
            }
        };
        let mut columns = spec_columns(
            &formation,
            &formation_values,
            &formation_levels,
            &formation_number_labels,
        )?;
        if let Some((spec, _)) = &persistence {
            let persistence_columns = spec_columns(
                spec,
                &persistence_values,
                &persistence_levels,
                &persistence_number_labels,
            )?;
            for (name, column) in persistence_columns {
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
            ModelInput::new(&formation, &formation_coefs),
            persistence
                .as_ref()
                .map(|(spec, coefs)| ModelInput::new(spec, coefs)),
            n_nodes as u32,
            columns,
            edges(n_nodes, &edgelist)?,
            control,
        )
        .map_err(error)?;
        Ok(ExternalPtr::new(Compiled {
            model,
            attribute_names,
            attribute_levels,
        }))
    })())
}

/// The population and network of a compiled STERGM now: `n_nodes` nodes,
/// every attribute's raw values (a named list) with the texts R gave for their
/// numbers (`NumberTexts`, by the same names, or `NULL`), and the network of
/// an edgelist on these nodes, given to the crate's `replace_population`.
#[extendr]
fn rs_compiled_sync(
    pointer: Robj,
    n_nodes: Robj,
    node_attributes: List,
    number_labels: Robj,
    edgelist: Robj,
) -> Robj {
    to_r((|| -> Result<()> {
        let mut compiled = compiled_model(&pointer)?;
        let compiled = &mut *compiled;
        let n_nodes = count(&n_nodes, "n_nodes", 0)?;
        let edges = edges(n_nodes, &edgelist)?;
        let columns = compiled.columns(&node_attributes, &number_labels, n_nodes as usize)?;
        compiled
            .model
            .replace_population(n_nodes as u32, columns, edges)
            .map_err(error)
    })())
}

/// New coefficients for a compiled STERGM; the persistence ones `NULL` for a
/// model without persistence.
#[extendr]
fn rs_compiled_set_coefs(pointer: Robj, formation_coefs: Robj, persistence_coefs: Robj) -> Robj {
    to_r((|| -> Result<()> {
        let mut compiled = compiled_model(&pointer)?;
        let formation_coefs = coefficients(&formation_coefs, "the formation model's coefficients")?;
        let persistence_coefs = (!persistence_coefs.is_null())
            .then(|| coefficients(&persistence_coefs, "the persistence model's coefficients"))
            .transpose()?;
        compiled
            .model
            .set_coefs(&formation_coefs, persistence_coefs.as_deref())
            .map_err(error)
    })())
}

/// `n_steps` time steps of a compiled STERGM: `list(tails, heads,
/// n_proposals)`, the number of proposals of each step (integers, or doubles
/// if one is above R's largest integer).
#[extendr]
fn rs_compiled_step(pointer: Robj, n_steps: Robj, seed: Robj) -> Robj {
    to_r((|| -> Result<List> {
        let n_steps = count(&n_steps, "n_steps", 1)?;
        let mut compiled = compiled_model(&pointer)?;
        let mut generator = seeded_generator(&seed)?;
        // a failed step changes nothing; the steps before it are kept
        let n_proposals = (1..=n_steps)
            .map(|step| {
                compiled
                    .model
                    .step(&mut generator)
                    .map(u64::from)
                    .map_err(|e| error(format!("step {step} of {n_steps}: {e}")))
            })
            .collect::<Result<Vec<u64>>>()?;
        let (tails, heads) = sorted_edgelist(compiled.model.network());
        Ok(list!(
            tails = tails,
            heads = heads,
            n_proposals = Counts::new(&n_proposals)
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
fn rs_compiled_calibrate(pointer: Robj, calibration_json: &str, seed: Robj) -> Robj {
    to_r((|| -> Result<String> {
        let compiled = compiled_model(&pointer)?;
        let calibration = parse_calibration(calibration_json)?;
        let mut generator = seeded_generator(&seed)?;
        let report = compiled
            .model
            .calibrate(&calibration, &mut generator)
            .map_err(error)?;
        serde_json::to_string(&report).map_err(error)
    })())
}

/// The number of nodes and edges of a compiled STERGM (a double if above R's
/// largest integer), its tables' numbers of node types, and its control (the
/// crate's, as JSON).
#[extendr]
fn rs_compiled_summary(pointer: Robj) -> Robj {
    to_r((|| -> Result<List> {
        let compiled = compiled_model(&pointer)?;
        let (n_types_formation, n_types_persistence) = compiled.model.n_types();
        let control = serde_json::to_string(&compiled.model.control()).map_err(error)?;
        Ok(list!(
            n_nodes = Counts::new(&[u64::from(compiled.model.n_nodes())]),
            n_edges = Counts::new(&[compiled.model.network().n_edges() as u64]),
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
