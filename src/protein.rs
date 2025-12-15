//! # Protein Structure and Conformations
//!
//! Proteins as 4D bodies with discrete conformational states.

use crate::constants::*;
use serde::{Deserialize, Serialize};

/// Protein type determines base properties
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ProteinType {
    /// Prion protein (PrP)
    Prion,
    /// Amyloid-beta (Aβ)
    AmyloidBeta,
    /// Alpha-synuclein (α-syn)
    AlphaSynuclein,
    /// TAR DNA-binding protein 43 (TDP-43)
    TDP43,
    /// Superoxide dismutase 1 (SOD1)
    SOD1,
    /// Huntingtin with polyglutamine expansion
    Huntingtin { repeat_length: usize },
    /// Generic protein for testing
    Generic,
}

/// Conformational states map to stella octangula vertex types (8 states)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Conformation {
    /// Native alpha-helix rich structure
    AlphaHelix = 0,
    /// Misfolded beta-sheet rich structure
    BetaSheet = 1,
    /// Transition state 1
    Intermediate1 = 2,
    /// Transition state 2
    Intermediate2 = 3,
    /// Small oligomer (2-10 units)
    Oligomer = 4,
    /// Large fibril (>10 units)
    Fibril = 5,
    /// Nucleation site (seeds aggregation)
    NucleationSite = 6,
    /// Unfolded/denatured
    Unfolded = 7,
}

impl Conformation {
    /// Conformational coordinate q ∈ [0, 1]
    /// 0 = native, 1 = misfolded
    pub fn q_value(&self) -> f64 {
        match self {
            Conformation::AlphaHelix => 0.0,
            Conformation::Intermediate1 => 0.3,
            Conformation::Intermediate2 => 0.6,
            Conformation::BetaSheet => 1.0,
            Conformation::Oligomer => 1.0,
            Conformation::Fibril => 1.0,
            Conformation::NucleationSite => 1.0,
            Conformation::Unfolded => 0.5,
        }
    }
    
    /// Beta-sheet content [0, 1]
    pub fn beta_content(&self) -> f64 {
        match self {
            Conformation::AlphaHelix => 0.1,
            Conformation::Intermediate1 => 0.3,
            Conformation::Intermediate2 => 0.5,
            Conformation::BetaSheet => 0.8,
            Conformation::Oligomer => 0.85,
            Conformation::Fibril => 0.9,
            Conformation::NucleationSite => 0.9,
            Conformation::Unfolded => 0.2,
        }
    }
    
    /// Is misfolded?
    pub fn is_misfolded(&self) -> bool {
        matches!(
            self,
            Conformation::BetaSheet
                | Conformation::Oligomer
                | Conformation::Fibril
                | Conformation::NucleationSite
        )
    }
}

/// Protein molecule with 4D state
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Protein {
    /// Protein type
    pub protein_type: ProteinType,
    
    /// Current conformation
    pub conformation: Conformation,
    
    /// 3D position (nm)
    pub position: [f64; 3],
    
    /// Conformational coordinate q ∈ [0, 1]
    pub q: f64,
    
    /// Mass (Daltons)
    pub mass: f64,
    
    /// Size (nm)
    pub size: f64,
    
    /// Velocity (nm/ns)
    pub velocity: [f64; 3],
    
    /// Temperature (K)
    pub temperature: f64,
    
    /// Fixed in space (for seeds)
    pub fixed: bool,
    
    /// ID for tracking
    pub id: usize,
}

impl Protein {
    /// Create new protein with native conformation
    pub fn new(protein_type: ProteinType, id: usize) -> Self {
        let (mass, size) = match protein_type {
            ProteinType::Prion => (30_000.0, 5.0),
            ProteinType::AmyloidBeta => (4_500.0, 3.0),
            ProteinType::AlphaSynuclein => (14_500.0, 4.0),
            ProteinType::TDP43 => (43_000.0, 6.0),
            ProteinType::SOD1 => (32_000.0, 5.5),
            ProteinType::Huntingtin { repeat_length } => {
                let base_mass = 350_000.0;
                let extra_mass = repeat_length as f64 * 129.0; // Gln molecular weight
                (base_mass + extra_mass, 8.0)
            }
            ProteinType::Generic => (30_000.0, 5.0),
        };
        
        Self {
            protein_type,
            conformation: Conformation::AlphaHelix,
            position: [0.0, 0.0, 0.0],
            q: 0.0,
            mass,
            size,
            velocity: [0.0, 0.0, 0.0],
            temperature: 310.0, // Body temp
            fixed: false,
            id,
        }
    }
    
    /// Create misfolded protein (seed)
    pub fn new_misfolded(protein_type: ProteinType, id: usize) -> Self {
        let mut protein = Self::new(protein_type, id);
        protein.conformation = Conformation::BetaSheet;
        protein.q = 1.0;
        protein
    }
    
    /// Update conformation based on q value
    pub fn update_conformation(&mut self) {
        self.conformation = if self.q < 0.2 {
            Conformation::AlphaHelix
        } else if self.q < 0.45 {
            Conformation::Intermediate1
        } else if self.q < 0.75 {
            Conformation::Intermediate2
        } else {
            Conformation::BetaSheet
        };
    }
    
    /// Distance to another protein
    pub fn distance(&self, other: &Protein) -> f64 {
        let dx = self.position[0] - other.position[0];
        let dy = self.position[1] - other.position[1];
        let dz = self.position[2] - other.position[2];
        (dx * dx + dy * dy + dz * dz).sqrt()
    }
    
    /// Thermal energy kBT (J)
    pub fn thermal_energy(&self) -> f64 {
        KB * self.temperature
    }
    
    /// Base misfolding frequency (Hz) at this temperature
    /// Without stella correction
    pub fn base_frequency(&self) -> f64 {
        // Arrhenius-like: f ~ exp(-Ea/kBT)
        let ea = self.activation_energy();
        let kt = KB * self.temperature;
        
        let attempt_freq = 1e12; // THz (molecular vibrations)
        attempt_freq * (-ea / kt).exp()
    }
    
    /// Stella-corrected misfolding frequency (Hz)
    pub fn stella_frequency(&self) -> f64 {
        self.base_frequency() * COUPLING_FACTOR_L6
    }
    
    /// Activation energy for misfolding (J)
    pub fn activation_energy(&self) -> f64 {
        match self.protein_type {
            ProteinType::Prion => 80.0 * KB * 310.0,      // ~25 kBT
            ProteinType::AmyloidBeta => 70.0 * KB * 310.0, // ~22 kBT
            ProteinType::AlphaSynuclein => 75.0 * KB * 310.0,
            ProteinType::TDP43 => 85.0 * KB * 310.0,
            ProteinType::SOD1 => 90.0 * KB * 310.0,
            ProteinType::Huntingtin { repeat_length } => {
                // Longer repeats = lower barrier
                let base_barrier = 100.0;
                let reduction = repeat_length as f64 * 0.2;
                (base_barrier - reduction) * KB * 310.0
            }
            ProteinType::Generic => 80.0 * KB * 310.0,
        }
    }
    
    /// Resonance harmonics at 7/3 ratios
    pub fn resonance_harmonics(&self, n: usize) -> Vec<f64> {
        let f0 = self.stella_frequency();
        (0..n).map(|i| f0 * HEARTBEAT_RATIO.powi(i as i32)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_protein_creation() {
        let prion = Protein::new(ProteinType::Prion, 0);
        assert_eq!(prion.conformation, Conformation::AlphaHelix);
        assert_eq!(prion.q, 0.0);
        assert_eq!(prion.mass, 30_000.0);
    }
    
    #[test]
    fn test_misfolded_protein() {
        let prion = Protein::new_misfolded(ProteinType::Prion, 0);
        assert_eq!(prion.conformation, Conformation::BetaSheet);
        assert_eq!(prion.q, 1.0);
        assert!(prion.conformation.is_misfolded());
    }
    
    #[test]
    fn test_stella_enhancement() {
        let prion = Protein::new(ProteinType::Prion, 0);
        let f_base = prion.base_frequency();
        let f_stella = prion.stella_frequency();
        
        let ratio = f_stella / f_base;
        assert!((ratio - COUPLING_FACTOR_L6).abs() < 1e-6);
    }
    
    #[test]
    fn test_harmonics() {
        let prion = Protein::new(ProteinType::Prion, 0);
        let harmonics = prion.resonance_harmonics(5);
        
        // Check 7/3 spacing
        for i in 1..harmonics.len() {
            let ratio = harmonics[i] / harmonics[i - 1];
            assert!((ratio - HEARTBEAT_RATIO).abs() < 1e-6);
        }
    }
    
    #[test]
    fn test_huntingtin_repeats() {
        let htt_short = Protein::new(ProteinType::Huntingtin { repeat_length: 20 }, 0);
        let htt_long = Protein::new(ProteinType::Huntingtin { repeat_length: 50 }, 0);
        
        // Longer repeats should have lower barrier
        assert!(htt_long.activation_energy() < htt_short.activation_energy());
    }
}
