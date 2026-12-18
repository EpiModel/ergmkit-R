//! R binding of ergmkit, through extendr.
//!
//! A model is its spec as JSON (`ergmkit::ModelSpec`, built by the R side from
//! an ergm formula). The step's control and a calibration's settings come as
//! JSON too, and a calibration's report goes back as JSON: the crate's own
//! formats, read and checked by the crate. Networks come as 1-based edgelists
//! and go back sorted. Attributes come as R vectors, raw but for strings in
//! UTF-8, with each categorical attribute's levels as R values: they are coded
//! here (`levels`), so that no call allocates codes on the R side.
//!
//! - `levels`: the coding of attributes;
//! - `input`: the other inputs (specs, controls, seeds, edgelists);
//! - `spec`: a spec's number of statistics and its change statistics;
//! - `compiled`: a compiled STERGM, kept behind an external pointer and
//!   updated between steps; the R side's one-call simulations compile and
//!   step;
//! - `counts`: the engine's counts, as R integers or, above their range,
//!   doubles.

mod compiled;
mod counts;
mod input;
mod levels;
mod spec;

use extendr_api::prelude::*;
use extendr_api::{Error, Result};

/// An error for R, from the binding's message or the engine's error.
fn error(message: impl std::fmt::Display) -> Error {
    Error::Other(message.to_string())
}

/// A result for R: the value, or an `ergmkit_error` condition that the R side
/// raises (`engine_value()` in R/engine.R). Errors are returned, not unwound:
/// extendr turns a returned `Err` into a panic, which the process's panic hook
/// would report. No hook is installed: the hook belongs to the process, which
/// may host other languages' runtimes too. A panic is then a bug, and it is
/// reported as Rust reports it.
fn to_r<T: Into<Robj>>(result: Result<T>) -> Robj {
    match result {
        Ok(value) => value.into(),
        Err(e) => {
            let mut condition = list!(message = e.to_string(), call = ());
            condition
                .set_class(["ergmkit_error", "error", "condition"])
                .expect("a new list takes a class");
            condition.into()
        }
    }
}

extendr_module! {
    mod ergmkit;
    use spec;
    use compiled;
}
