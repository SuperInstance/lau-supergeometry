#![deny(unsafe_code)]
#![allow(clippy::needless_range_loop, clippy::manual_is_multiple_of)]
//! # lau-supergeometry
//!
//! Supergeometry — the mathematical framework behind supersymmetry and graded algebra.
//!
//! Provides Z₂-graded (super) algebras, supercommutators, super Lie algebras,
//! supermanifolds, superforms, Berezin integration, supervector spaces with
//! supertrace/superdeterminant (Berezinian), and an application to agent state
//! spaces with fermionic (exclusive) and bosonic (inclusive) degrees of freedom.

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

pub mod agent_state;
pub mod berezin;
pub mod exterior;
pub mod graded;
pub mod super_lie;
pub mod superalgebra;
pub mod supercommutator;
pub mod superform;
pub mod supermanifold;
pub mod supervector;
pub mod symmetric;

pub use agent_state::*;
pub use berezin::*;
pub use exterior::*;
pub use graded::*;
pub use super_lie::*;
pub use superalgebra::*;
pub use supercommutator::*;
pub use superform::*;
pub use supermanifold::*;
pub use supervector::*;
pub use symmetric::*;
