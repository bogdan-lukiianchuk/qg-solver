//! The same modules as a library: the matter loop geometry for other crates. The tests are run by the main program.
#![allow(dead_code)]
pub mod cut;
pub mod data;
pub mod diag;
#[path = "../../soft/src/func.rs"]
pub mod func;
#[path = "../../soft/src/geo.rs"]
pub mod geo;
pub mod heat;
pub mod kernel;
pub mod num;
pub mod poly;
pub mod quick;
pub mod spin;
pub mod total;
pub mod tri;
#[path = "../../soft/src/vert.rs"]
pub mod vert;
pub mod verts;
pub mod w2;
