//! `prism-emit` — L3 imperfect pulsed optical emitters, structurally passive
//! `fs-phs` RLC pulser discharge, electro-thermal diode physics, multi-stress
//! Weibull/Arrhenius–Eyring degradation kinetics, and advisory IEC 60825-1 /
//! IEC 60079-28 laser safety evaluation.

pub mod degradation;
pub mod pulser;
pub mod safety;
mod upstream_bridge;

use core::fmt;
use prism_core::CoreError;

/// Crate version string for provenance stamping.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Structured validation and simulation errors for `prism-emit`.
#[derive(Debug, Clone, PartialEq)]
pub enum EmitError {
    /// A physical parameter was non-finite or outside its valid domain.
    InvalidParameter {
        /// Human-readable field name.
        field: &'static str,
        /// Rejected value.
        value: f64,
    },
    /// Error surfaced by an upstream FrankenSim kernel (`fs-phs`).
    Upstream(String),
    /// Propagated error from [`prism_core`].
    Core(CoreError),
}

impl fmt::Display for EmitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { field, value } => {
                write!(f, "invalid emitter parameter {field}: {value}")
            }
            Self::Upstream(msg) => write!(f, "upstream emitter error: {msg}"),
            Self::Core(err) => write!(f, "core error: {err}"),
        }
    }
}

impl std::error::Error for EmitError {}

impl From<CoreError> for EmitError {
    fn from(value: CoreError) -> Self {
        Self::Core(value)
    }
}
