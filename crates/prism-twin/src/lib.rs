//! `prism-twin` — L4 callback-driven imperfect-component trade-space,
//! global Jansen Sobol sensitivity, SVD Jacobian identifiability, Value of
//! Information (VoI) experiment ranking, `fs-toleralloc` GD&T allocation,
//! `fs-robust` colored CVaR Pareto frontiers, and `fs-eproc::lot_drift`
//! Mondrian anytime-valid multi-lot drift monitoring.

pub mod monitor;
pub mod sensitivity;
pub mod trade_space;
mod upstream_bridge;
pub mod validation;

use core::fmt;
use prism_core::CoreError;

/// Crate version string for provenance stamping.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Structured errors for `prism-twin`.
#[derive(Debug, Clone, PartialEq)]
pub enum TwinError {
    /// A numeric parameter was non-finite or outside its valid domain.
    InvalidParameter {
        /// Field name.
        field: &'static str,
        /// Rejected value.
        value: f64,
    },
    /// Structural input error (empty list, mismatched observable count, etc.).
    InvalidInput(String),
    /// Error surfaced by an upstream FrankenSim L4 crate.
    Upstream(String),
    /// Propagated error from [`prism_core`].
    Core(CoreError),
}

impl fmt::Display for TwinError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { field, value } => {
                write!(f, "invalid twin parameter {field}: {value}")
            }
            Self::InvalidInput(msg) => write!(f, "invalid twin input: {msg}"),
            Self::Upstream(msg) => write!(f, "upstream twin error: {msg}"),
            Self::Core(err) => write!(f, "core error: {err}"),
        }
    }
}

impl std::error::Error for TwinError {}

impl From<CoreError> for TwinError {
    fn from(value: CoreError) -> Self {
        Self::Core(value)
    }
}
