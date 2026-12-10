//! A spec's statistics: their names, the positions of a fit's coefficients
//! among them, and their change statistics on a network.

use crate::input::{count, dyads, edges, parse_spec};
use crate::levels::spec_columns;
use crate::{error, to_r};
use extendr_api::Result;
use extendr_api::prelude::*;

/// ergm's names of a spec's statistics.
#[extendr]
fn rs_spec_names(spec_json: &str) -> Robj {
    to_r((|| -> Result<Vec<String>> {
        parse_spec(spec_json)?.names().map_err(error)
    })())
}

/// The 1-based positions among the spec's statistics of a fit's coefficient
/// names.
#[extendr]
fn rs_coef_index(spec_json: &str, names: Vec<String>) -> Robj {
    to_r((|| -> Result<Vec<i32>> {
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        let index = parse_spec(spec_json)?.coef_index(&names).map_err(error)?;
        Ok(index.into_iter().map(|i| i as i32 + 1).collect())
    })())
}

/// The change statistics (with the dyad as an edge minus without) of a spec's
/// statistics for the `dyads` of the network of `edgelist` (both two-column
/// matrices of 1-based nodes): one row of n_stats values per dyad, rows one
/// after the other. `values` and `levels` are the spec's attributes, in its
/// order: raw values, and each categorical one's levels.
#[extendr]
fn rs_change_stats(
    n_nodes: Robj,
    edgelist: &[i32],
    spec_json: &str,
    values: List,
    levels: List,
    dyad_pairs: &[i32],
) -> Robj {
    to_r((|| -> Result<Vec<f64>> {
        let n_nodes = count(&n_nodes, "n_nodes", 0)?;
        let spec = parse_spec(spec_json)?;
        let columns = spec_columns(&spec, &values, &levels)?;
        let edges = edges(n_nodes, edgelist)?;
        let dyads = dyads(n_nodes, dyad_pairs, "dyad")?;
        spec.change_stats(n_nodes as u32, columns, &edges, &dyads)
            .map_err(error)
    })())
}

extendr_module! {
    mod spec;
    fn rs_spec_names;
    fn rs_coef_index;
    fn rs_change_stats;
}
