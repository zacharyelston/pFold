//! # Diagnostic Assay Simulations
//!
//! Simulate RT-QuIC, PMCA, and other detection methods.

use crate::aggregation::AggregationSimulation;
use crate::protein::{Protein, ProteinType};
use serde::{Deserialize, Serialize};

/// RT-QuIC fluorescence curve
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RTQuICCurve {
    /// Time points (cycles)
    pub cycles: Vec<usize>,
    
    /// Fluorescence signal (arbitrary units)
    pub fluorescence: Vec<f64>,
    
    /// Lag time (cycles)
    pub lag_time: usize,
    
    /// Positive result?
    pub positive: bool,
}

/// RT-QuIC simulation
pub struct RTQuICSimulation {
    /// Underlying aggregation simulation
    pub aggregation: AggregationSimulation,
    
    /// Number of seeds
    pub n_seeds: usize,
    
    /// Number of substrate molecules
    pub n_substrate: usize,
    
    /// Shake amplitude (nm)
    pub shake_amplitude: f64,
}

impl RTQuICSimulation {
    /// Create new RT-QuIC simulation
    pub fn new(
        protein_type: ProteinType,
        n_seeds: usize,
        n_substrate: usize,
        box_size: f64,
    ) -> Self {
        let mut proteins = Vec::new();
        
        // Add seeds (misfolded, fixed)
        for i in 0..n_seeds {
            let mut seed = Protein::new_misfolded(protein_type, i);
            seed.fixed = true;
            seed.position = [
                (i as f64 / n_seeds as f64) * box_size,
                box_size / 2.0,
                box_size / 2.0,
            ];
            proteins.push(seed);
        }
        
        // Add substrate (native, random positions)
        for i in 0..n_substrate {
            let mut substrate = Protein::new(protein_type, n_seeds + i);
            substrate.position = [
                rand::random::<f64>() * box_size,
                rand::random::<f64>() * box_size,
                rand::random::<f64>() * box_size,
            ];
            proteins.push(substrate);
        }
        
        let aggregation = AggregationSimulation::new(proteins, box_size, 0.01);
        
        Self {
            aggregation,
            n_seeds,
            n_substrate,
            shake_amplitude: 5.0, // nm
        }
    }
    
    /// Run RT-QuIC protocol
    pub fn run(&mut self, n_cycles: usize) -> RTQuICCurve {
        let mut cycles = Vec::new();
        let mut fluorescence = Vec::new();
        let mut lag_time = n_cycles;
        
        for cycle in 0..n_cycles {
            // Shake phase (60s = 60,000 steps at 0.01 ns)
            for _ in 0..60_000 {
                self.shake();
                self.aggregation.step();
            }
            
            // Rest phase (60s)
            for _ in 0..60_000 {
                self.aggregation.step();
            }
            
            // Measure fluorescence (proportional to misfolded count)
            let n_misfolded = self.aggregation.count_misfolded();
            let signal = (n_misfolded as f64 - self.n_seeds as f64) / self.n_substrate as f64;
            
            cycles.push(cycle);
            fluorescence.push(signal);
            
            // Detect lag time (when signal > 10%)
            if signal > 0.1 && lag_time == n_cycles {
                lag_time = cycle;
            }
        }
        
        // Positive if signal increased significantly
        let positive = fluorescence.last().unwrap_or(&0.0) > &0.5;
        
        RTQuICCurve {
            cycles,
            fluorescence,
            lag_time,
            positive,
        }
    }
    
    /// Apply shaking perturbation
    fn shake(&mut self) {
        use rand::Rng;
        let mut rng = rand::thread_rng();
        
        for protein in &mut self.aggregation.proteins {
            if !protein.fixed {
                for i in 0..3 {
                    let kick = (rng.gen::<f64>() - 0.5) * self.shake_amplitude;
                    protein.velocity[i] += kick;
                }
            }
        }
    }
}

/// PMCA simulation (simplified)
pub struct PMCASimulation {
    /// Similar to RT-QuIC but with sonication
    pub base: RTQuICSimulation,
    
    /// Sonication power
    pub sonication_power: f64,
}

impl PMCASimulation {
    /// Create new PMCA simulation
    pub fn new(
        protein_type: ProteinType,
        n_seeds: usize,
        n_substrate: usize,
        box_size: f64,
    ) -> Self {
        let base = RTQuICSimulation::new(protein_type, n_seeds, n_substrate, box_size);
        
        Self {
            base,
            sonication_power: 10.0, // Higher than shaking
        }
    }
    
    /// Run PMCA protocol with sonication
    pub fn run(&mut self, n_cycles: usize) -> RTQuICCurve {
        // Similar to RT-QuIC but with fragmentation
        self.base.shake_amplitude = self.sonication_power;
        
        let mut curve = self.base.run(n_cycles);
        
        // PMCA typically has shorter lag time
        if curve.lag_time > 0 {
            curve.lag_time = curve.lag_time / 2;
        }
        
        curve
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_rtquic_setup() {
        let sim = RTQuICSimulation::new(ProteinType::Prion, 1, 100, 100.0);
        assert_eq!(sim.n_seeds, 1);
        assert_eq!(sim.n_substrate, 100);
        assert_eq!(sim.aggregation.proteins.len(), 101);
    }
    
    #[test]
    fn test_rtquic_run() {
        let mut sim = RTQuICSimulation::new(ProteinType::Prion, 1, 10, 50.0);
        let curve = sim.run(5); // Short run for testing
        
        assert_eq!(curve.cycles.len(), 5);
        assert_eq!(curve.fluorescence.len(), 5);
    }
    
    #[test]
    fn test_pmca_setup() {
        let sim = PMCASimulation::new(ProteinType::Prion, 1, 100, 100.0);
        assert!(sim.sonication_power > sim.base.shake_amplitude);
    }
}
