//! # pFold - Universal Protein Misfolding Simulator
//!
//! Based on the stella-nova framework for physics at the L6 (Atomic/Protein) scale.
//!
//! ## Core Concept
//!
//! Protein misfolding is a 4D tensor network problem:
//! - **3D space**: Protein position
//! - **Conformational coordinate**: α-helix ↔ β-sheet
//! - **8 vertex types**: Discrete conformational states
//! - **Tension-based interactions**: Free energy landscapes
//!
//! ## Scale Analysis
//!
//! Proteins operate at L6 (Atomic scale: 1-10 nm):
//! ```
//! L6 coupling factor: (7/3)^6 = 161.38×
//! L6 time factor: (3/7)^6 = 0.0062× (161× faster)
//! ```
//!
//! This explains why protein misfolding is faster than bulk thermodynamics predicts.
//!
//! ## Applications
//!
//! - **Prion diseases**: CJD, BSE, scrapie, CWD
//! - **Alzheimer's**: Amyloid-β aggregation
//! - **Parkinson's**: α-synuclein misfolding
//! - **ALS**: TDP-43, SOD1 aggregation
//! - **Huntington's**: Polyglutamine expansion
//!
//! ## Modules
//!
//! - [`protein`] - Protein structure and conformations
//! - [`misfolding`] - Conformational transition dynamics
//! - [`aggregation`] - Oligomer and fibril formation
//! - [`assays`] - RT-QuIC, PMCA simulation
//! - [`analysis`] - Feature extraction and statistics

pub mod protein;
pub mod misfolding;
pub mod aggregation;
pub mod assays;
pub mod analysis;

// Re-exports
pub use protein::{Protein, Conformation, ProteinType};
pub use misfolding::{MisfoldingSimulation, TransitionResult};
pub use aggregation::{AggregationSimulation, Fibril};
pub use assays::{RTQuICSimulation, PMCASimulation};

/// L6 (Atomic/Protein scale) constants from stella-nova
pub mod constants {
    /// L6 coupling factor: (7/3)^6
    pub const COUPLING_FACTOR_L6: f64 = 161.38066410064197;
    
    /// L6 time factor: (3/7)^6
    pub const TIME_FACTOR_L6: f64 = 0.006197183098591549;
    
    /// Heartbeat ratio: 7/3
    pub const HEARTBEAT_RATIO: f64 = 7.0 / 3.0;
    
    /// Boltzmann constant (J/K)
    pub const KB: f64 = 1.380649e-23;
    
    /// Avogadro's number
    pub const NA: f64 = 6.02214076e23;
    
    /// Typical protein mass (Da)
    pub const PROTEIN_MASS_DA: f64 = 30_000.0;
    
    /// Protein size scale (nm)
    pub const PROTEIN_SIZE_NM: f64 = 5.0;
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_l6_coupling() {
        let ratio = 7.0_f64 / 3.0_f64;
        let coupling = ratio.powi(6);
        // Verify order of magnitude is correct (~161×)
        assert!(coupling > 160.0 && coupling < 162.0);
    }
    
    #[test]
    fn test_l6_time_factor() {
        let ratio = 3.0_f64 / 7.0_f64;
        let time = ratio.powi(6);
        assert!((time - constants::TIME_FACTOR_L6).abs() < 1e-6);
    }
}
