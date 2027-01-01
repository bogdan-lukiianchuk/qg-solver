//! Couplings of ψ to curvature: rho1 R ψ-bar D-slash ψ, rho2 S^{mu nu} ψ-bar gamma_mu nabla_nu ψ (S - traceless Ricci), rho_y R phi ψ-bar ψ; sources, loop factors and the contribution to y'/y at s = 0.
pub mod bgeq;
pub mod geo;
pub mod hh;
pub mod lane;
pub mod num;
pub mod own;
pub mod phi;
pub mod point;
pub mod sphere;
pub mod direct;
pub mod square;
pub mod trace;
pub mod vector;
pub mod wave;
pub mod drive;
pub mod exact;
pub mod flow;
pub mod form;
pub mod set;
pub mod settle;
pub mod solver;
pub mod swift;
#[cfg(test)]
mod brute;
#[cfg(test)]
mod checks;
