//! The engine's counts, for R: R's integers while every count fits one, else
//! doubles, which hold any count up to 2^53 exactly.

use extendr_api::prelude::*;

/// A vector of counts as R holds it.
#[derive(Debug, PartialEq)]
pub(crate) enum Counts {
    Integers(Vec<i32>),
    Doubles(Vec<f64>),
}

impl Counts {
    /// The counts as integers, or as doubles all together if any is above
    /// R's largest integer (a vector keeps one type).
    pub(crate) fn new(counts: &[u64]) -> Counts {
        match counts
            .iter()
            .map(|&count| i32::try_from(count))
            .collect::<std::result::Result<Vec<i32>, _>>()
        {
            Ok(integers) => Counts::Integers(integers),
            Err(_) => Counts::Doubles(counts.iter().map(|&count| count as f64).collect()),
        }
    }
}

impl From<Counts> for Robj {
    fn from(counts: Counts) -> Robj {
        match counts {
            Counts::Integers(integers) => integers.into(),
            Counts::Doubles(doubles) => doubles.into(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_stay_integers_up_to_the_largest_r_integer() {
        assert_eq!(Counts::new(&[0, 7]), Counts::Integers(vec![0, 7]));
        assert_eq!(
            Counts::new(&[2_147_483_647]),
            Counts::Integers(vec![2_147_483_647])
        );
    }

    #[test]
    fn counts_above_the_largest_r_integer_are_exact_doubles() {
        assert_eq!(
            Counts::new(&[2_147_483_648]),
            Counts::Doubles(vec![2_147_483_648.0])
        );
        assert_eq!(
            Counts::new(&[4_294_967_295]),
            Counts::Doubles(vec![4_294_967_295.0])
        );
    }

    #[test]
    fn one_large_count_promotes_the_whole_vector() {
        assert_eq!(
            Counts::new(&[3, 2_147_483_648, 5]),
            Counts::Doubles(vec![3.0, 2_147_483_648.0, 5.0])
        );
    }
}
