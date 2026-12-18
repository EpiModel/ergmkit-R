#' The value of a Rust call, or its error raised
#'
#' The Rust side returns an `ergmkit_error` condition instead of unwinding (no
#' panic, so no panic hook, which is the R process's, to install).
#'
#' @param value What the call returned.
#' @noRd
engine_value <- function(value) {
  if (inherits(value, "ergmkit_error")) stop(value)
  value
}

#' An `ergmkit_error` condition: the class of every input error, the R side's
#' as the engine's
#'
#' @param ... Pasted into the message.
#' @noRd
ergmkit_error <- function(...) {
  structure(
    class = c("ergmkit_error", "error", "condition"),
    list(message = paste0(...), call = NULL)
  )
}

#' Whether `x` is one finite number: JSON has no NA, NaN or Inf
#' @noRd
is_finite_number <- function(x) {
  is.numeric(x) && length(x) == 1 && is.finite(x)
}

#' Whether `x` is one string, not `NA`
#' @noRd
is_one_string <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x)
}

#' Stops unless each setting is one finite number: the crate's JSON reader
#' cannot name a malformed one
#'
#' @param settings A named list of settings.
#' @noRd
check_numbers <- function(settings) {
  for (name in names(settings)) {
    if (!is_finite_number(settings[[name]])) {
      stop(ergmkit_error(
        "`", name, "` must be one finite number, not ",
        deparse1(settings[[name]])
      ))
    }
  }
}

#' The engine's seed: `seed`, or one drawn from R's generator
#' @noRd
engine_seed <- function(seed) {
  if (is.null(seed)) {
    # a u32 from R's generator: two draws of 16 bits
    seed <- sum((sample.int(65536L, 2L, replace = TRUE) - 1) * c(65536, 1))
  }
  seed
}

#' A two-column matrix of 1-based nodes (an edgelist, dyads) as the engine
#' reads it: its two columns one after the other, as they are; `NULL` for none.
#' `name` names the argument in errors.
#' @noRd
node_pairs <- function(pairs, name) {
  if (is.null(pairs)) {
    return(integer())
  }
  # one matrix, one type for both columns: the engine checks the values
  if (!is.matrix(pairs) || ncol(pairs) != 2) {
    stop(ergmkit_error(
      "`", name, "` must be a two-column matrix or NULL, got ",
      class(pairs)[1],
      if (is.matrix(pairs)) {
        columns <- if (ncol(pairs) == 1) " column" else " columns"
        paste0(" with ", ncol(pairs), columns)
      }
    ))
  }
  c(pairs[, 1], pairs[, 2])
}

#' A list as JSON for the engine: each number, or vector of numbers, in 15
#' significant digits when that reads back as the same doubles, else in 17,
#' which always does. Only these numbers are written verbatim: every string is
#' text, even one of class `json`.
#' @noRd
engine_json <- function(x) {
  exact <- rapply(x, function(value) {
    if (!is.double(value)) {
      # a caller's json string is text: verbatim is for the numbers made here
      return(if (inherits(value, "json")) unclass(value) else value)
    }
    written <- jsonlite::toJSON(value, auto_unbox = TRUE, digits = NA)
    read_back <- as.numeric(unlist(jsonlite::parse_json(written)))
    if (identical(read_back, as.numeric(value))) {
      return(value)
    }
    jsonlite::toJSON(value, auto_unbox = TRUE, digits = I(17))
  }, how = "replace")
  as.character(jsonlite::toJSON(
    exact,
    auto_unbox = TRUE, digits = NA, json_verbatim = TRUE
  ))
}
