//! A spec's statistics: their number, and their change statistics on a
//! network. The R side names them and maps a fit's coefficients onto them.

use crate::input::{count, dyads, edges, parse_spec};
use crate::levels::spec_columns;
use crate::{error, to_r};
use extendr_api::Result;
use extendr_api::prelude::*;

/// The number of a spec's statistics, the spec checked.
#[extendr]
fn rs_spec_n_stats(spec_json: &str) -> Robj {
    to_r((|| -> Result<i32> {
        let n_stats = parse_spec(spec_json)?.n_stats().map_err(error)?;
        i32::try_from(n_stats).map_err(error)
    })())
}

/// The change statistics (with the dyad as an edge minus without) of a spec's
/// statistics for the `dyads` of the network of `edgelist` (both two-column
/// matrices of 1-based nodes): one row of n_stats values per dyad, rows one
/// after the other. `values`, `levels` and `number_labels` are the spec's
/// attributes, in its order: raw values, each categorical one's levels, and
/// the texts R gave for their numbers (`NumberTexts`).
#[extendr]
fn rs_change_stats(
    n_nodes: Robj,
    edgelist: Robj,
    spec_json: &str,
    values: List,
    levels: List,
    number_labels: List,
    dyad_pairs: Robj,
) -> Robj {
    to_r((|| -> Result<Vec<f64>> {
        let n_nodes = count(&n_nodes, "n_nodes", 0)?;
        let spec = parse_spec(spec_json)?;
        let columns = spec_columns(&spec, &values, &levels, &number_labels)?;
        let edges = edges(n_nodes, &edgelist)?;
        let dyads = dyads(n_nodes, &dyad_pairs, "dyad")?;
        spec.change_stats(n_nodes as u32, columns, &edges, &dyads)
            .map_err(error)
    })())
}

extendr_module! {
    mod spec;
    fn rs_spec_n_stats;
    fn rs_change_stats;
}
