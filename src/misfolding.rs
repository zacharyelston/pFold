//! # Misfolding Dynamics
//!
//! Simulate conformational transitions using 4D tensor network dynamics.

use crate::constants::*;
use crate::protein::{Protein, Conformation};
use rand::Rng;
use serde::{Deserialize, Serialize};

/// Result of a misfolding simulation
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TransitionResult {
    /// Did transition occur?
    pub transitioned: bool,
    
    /// Time to transition (ns)
    pub transition_time: f64,
    
    /// Trajectory: (time, q_value)
    pub trajectory: Vec<(f64, f64)>,
    
    /// Final conformation
    pub final_conformation: Conformation,
}

/// Single protein misfolding simulator
pub struct MisfoldingSimulation {
    /// Protein to simulate
    pub protein: Protein,
    
    /// Time step (ns)
    pub dt: f64,
    
    /// Temperature (K)
    pub temperature: f64,
    
    /// Random number generator
    rng: rand::rngs::ThreadRng,
}

impl MisfoldingSimulation {
    /// Create new misfolding simulation
    pub fn new(protein: Protein, dt: f64) -> Self {
        let temperature = protein.temperature;
        Self {
            protein,
            dt,
            temperature,
            rng: rand::thread_rng(),
        }
    }
    
    /// Run simulation until transition or timeout
    pub fn run(&mut self, max_time: f64) -> TransitionResult {
        let mut trajectory = Vec::new();
        let mut time = 0.0;
        
        // Record initial state
        trajectory.push((time, self.protein.q));
        
        // Evolution loop
        while time < max_time {
            // Thermal kick
            let kick = self.thermal_kick();
            
            // Update q with stella-corrected dynamics
            self.protein.q += kick;
            
            // Apply reflecting boundary conditions [0, 1]
            if self.protein.q < 0.0 {
                self.protein.q = -self.protein.q;
            } else if self.protein.q > 1.0 {
                self.protein.q = 2.0 - self.protein.q;
            }
            
            // Update conformation
            self.protein.update_conformation();
            
            // Check for transition
            if self.protein.conformation.is_misfolded() {
                trajectory.push((time, self.protein.q));
                return TransitionResult {
                    transitioned: true,
                    transition_time: time,
                    trajectory,
                    final_conformation: self.protein.conformation,
                };
            }
            
            // Record trajectory (every 100 steps)
            if trajectory.len() < 10000 && time as usize % 100 == 0 {
                trajectory.push((time, self.protein.q));
            }
            
            time += self.dt;
        }
        
        // Timeout
        trajectory.push((time, self.protein.q));
        TransitionResult {
            transitioned: false,
            transition_time: max_time,
            trajectory,
            final_conformation: self.protein.conformation,
        }
    }
    
    /// Thermal fluctuation kick (Langevin dynamics)
    fn thermal_kick(&mut self) -> f64 {
        // Friction coefficient (1/ns)
        let gamma = 1.0;
        
        // Diffusion coefficient with stella correction
        // D = kBT / (m * gamma) * COUPLING_L6
        let kt = KB * self.temperature;
        let mass_kg = self.protein.mass * 1.66054e-27; // Da to kg
        let d_bulk = kt / (mass_kg * gamma * 1e9); // nm²/ns
        let d_stella = d_bulk * COUPLING_FACTOR_L6;
        
        // Random kick: dq = sqrt(2D * dt) * N(0,1)
        let sigma = (2.0 * d_stella * self.dt).sqrt();
        let gaussian: f64 = self.rng.sample(rand_distr::StandardNormal);
        
        // Force from free energy landscape
        let force = self.free_energy_gradient();
        
        // Langevin equation: dq = -γ*∇F*dt + sqrt(2D*dt)*ξ
        -gamma * force * self.dt + sigma * gaussian
    }
    
    /// Free energy gradient ∂F/∂q
    fn free_energy_gradient(&self) -> f64 {
        let q = self.protein.q;
        
        // Double-well potential with barrier at q = 0.5
        // F(q) = a*(q^4 - 2*q^2 + q) where minimum at q=0 (native) and q=1 (misfolded)
        // ∂F/∂q = a*(4*q^3 - 4*q + 1)
        
        let barrier_height = self.protein.activation_energy();
        let a = barrier_height / KB / self.temperature;
        
        a * (4.0 * q.powi(3) - 4.0 * q + 1.0)
    }
    
    /// Calculate transition rate (1/ns)
    pub fn transition_rate(&self) -> f64 {
        // Kramers rate: k = (ω0/2π) * exp(-ΔF/kBT)
        let barrier = self.protein.activation_energy();
        let kt = KB * self.temperature;
        let omega0 = 2.0 * std::f64::consts::PI * self.protein.base_frequency(); // rad/s
        
        // Convert to 1/ns
        let rate_bulk = (omega0 / (2.0 * std::f64::consts::PI)) * (-barrier / kt).exp() / 1e9;
        
        // Stella enhancement
        rate_bulk * COUPLING_FACTOR_L6
    }
}

/// Run many simulations and collect statistics
pub fn run_ensemble(
    protein_type: crate::protein::ProteinType,
    n_trials: usize,
    max_time: f64,
    dt: f64,
) -> Vec<TransitionResult> {
    use rayon::prelude::*;
    
    (0..n_trials)
        .into_par_iter()
        .map(|i| {
            let protein = Protein::new(protein_type, i);
            let mut sim = MisfoldingSimulation::new(protein, dt);
            sim.run(max_time)
        })
        .collect()
}

/// Analyze ensemble results
#[derive(Debug, Clone)]
pub struct EnsembleStatistics {
    /// Fraction that transitioned
    pub transition_probability: f64,
    
    /// Mean transition time (ns)
    pub mean_transition_time: f64,
    
    /// Std dev of transition time (ns)
    pub std_transition_time: f64,
    
    /// Transition rate (1/ns)
    pub observed_rate: f64,
}

impl EnsembleStatistics {
    pub fn from_results(results: &[TransitionResult]) -> Self {
        let n_total = results.len() as f64;
        let transitioned: Vec<_> = results.iter().filter(|r| r.transitioned).collect();
        let n_transitioned = transitioned.len() as f64;
        
        let transition_probability = n_transitioned / n_total;
        
        if transitioned.is_empty() {
            return Self {
                transition_probability,
                mean_transition_time: 0.0,
                std_transition_time: 0.0,
                observed_rate: 0.0,
            };
        }
        
        let times: Vec<f64> = transitioned.iter().map(|r| r.transition_time).collect();
        let mean_transition_time = times.iter().sum::<f64>() / times.len() as f64;
        
        let variance = times.iter()
            .map(|t| (t - mean_transition_time).powi(2))
            .sum::<f64>() / times.len() as f64;
        let std_transition_time = variance.sqrt();
        
        let observed_rate = 1.0 / mean_transition_time;
        
        Self {
            transition_probability,
            mean_transition_time,
            std_transition_time,
            observed_rate,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::protein::ProteinType;
    
    #[test]
    fn test_misfolding_simulation() {
        let protein = Protein::new(ProteinType::Prion, 0);
        let mut sim = MisfoldingSimulation::new(protein, 0.01);
        
        let result = sim.run(1000.0); // 1 μs
        assert!(result.trajectory.len() > 0);
    }
    
    #[test]
    fn test_transition_rate() {
        let protein = Protein::new(ProteinType::Prion, 0);
        
        // Check stella enhancement before moving protein
        let f_base = protein.base_frequency();
        let f_stella = protein.stella_frequency();
        let enhancement = f_stella / f_base;
        assert!((enhancement - COUPLING_FACTOR_L6).abs() < 1.0);
        
        // Now create sim (moves protein)
        let sim = MisfoldingSimulation::new(protein, 0.01);
        
        let rate = sim.transition_rate();
        assert!(rate > 0.0);
        assert!(rate.is_finite());
    }
    
    #[test]
    fn test_ensemble_statistics() {
        let results = vec![
            TransitionResult {
                transitioned: true,
                transition_time: 100.0,
                trajectory: vec![],
                final_conformation: Conformation::BetaSheet,
            },
            TransitionResult {
                transitioned: true,
                transition_time: 200.0,
                trajectory: vec![],
                final_conformation: Conformation::BetaSheet,
            },
            TransitionResult {
                transitioned: false,
                transition_time: 1000.0,
                trajectory: vec![],
                final_conformation: Conformation::AlphaHelix,
            },
        ];
        
        let stats = EnsembleStatistics::from_results(&results);
        assert_eq!(stats.transition_probability, 2.0 / 3.0);
        assert_eq!(stats.mean_transition_time, 150.0);
    }
}
