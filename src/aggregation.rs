//! # Aggregation Dynamics
//!
//! Multi-protein interactions leading to oligomers and fibrils.

use crate::constants::*;
use crate::protein::Protein;
use serde::{Deserialize, Serialize};

/// Fibril structure
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Fibril {
    /// Proteins in fibril
    pub proteins: Vec<usize>, // IDs
    
    /// Length (nm)
    pub length: f64,
    
    /// Diameter (nm)
    pub diameter: f64,
    
    /// Growth rate (nm/ns)
    pub growth_rate: f64,
}

impl Fibril {
    /// Create from list of protein IDs
    pub fn from_proteins(protein_ids: Vec<usize>) -> Self {
        let length = protein_ids.len() as f64 * PROTEIN_SIZE_NM;
        
        Self {
            proteins: protein_ids,
            length,
            diameter: 10.0, // Typical amyloid fibril
            growth_rate: 0.0,
        }
    }
    
    /// Number of proteins
    pub fn size(&self) -> usize {
        self.proteins.len()
    }
}

/// Multi-protein aggregation simulator
pub struct AggregationSimulation {
    /// All proteins
    pub proteins: Vec<Protein>,
    
    /// Detected fibrils
    pub fibrils: Vec<Fibril>,
    
    /// Time step (ns)
    pub dt: f64,
    
    /// Simulation box size (nm)
    pub box_size: f64,
    
    /// Cutoff for interaction (nm)
    pub cutoff: f64,
}

impl AggregationSimulation {
    /// Create new aggregation simulation
    pub fn new(proteins: Vec<Protein>, box_size: f64, dt: f64) -> Self {
        Self {
            proteins,
            fibrils: Vec::new(),
            dt,
            box_size,
            cutoff: 2.0, // 2 nm contact distance
        }
    }
    
    /// Run one timestep
    pub fn step(&mut self) {
        // Update positions (Brownian dynamics)
        self.update_positions();
        
        // Check for binding interactions
        self.update_interactions();
        
        // Detect fibrils
        self.detect_fibrils();
    }
    
    /// Update protein positions
    fn update_positions(&mut self) {
        for protein in &mut self.proteins {
            if protein.fixed {
                continue;
            }
            
            // Brownian motion with periodic boundaries
            for i in 0..3 {
                let displacement = protein.velocity[i] * self.dt;
                protein.position[i] += displacement;
                
                // Periodic boundaries
                if protein.position[i] < 0.0 {
                    protein.position[i] += self.box_size;
                } else if protein.position[i] > self.box_size {
                    protein.position[i] -= self.box_size;
                }
            }
        }
    }
    
    /// Update protein-protein interactions
    fn update_interactions(&mut self) {
        let n = self.proteins.len();
        
        for i in 0..n {
            for j in (i + 1)..n {
                let dist = self.proteins[i].distance(&self.proteins[j]);
                
                if dist < self.cutoff {
                    // Both misfolded = attractive
                    if self.proteins[i].conformation.is_misfolded()
                        && self.proteins[j].conformation.is_misfolded()
                    {
                        self.apply_attraction(i, j, dist);
                    }
                }
            }
        }
    }
    
    /// Apply attraction between misfolded proteins
    fn apply_attraction(&mut self, i: usize, j: usize, dist: f64) {
        // Tension-based attraction (stella framework)
        let tension = 0.1 / dist.powi(2);
        let force = tension * COUPLING_FACTOR_L6;
        
        // Update velocities (if not fixed)
        if !self.proteins[i].fixed && !self.proteins[j].fixed {
            let direction = [
                self.proteins[j].position[0] - self.proteins[i].position[0],
                self.proteins[j].position[1] - self.proteins[i].position[1],
                self.proteins[j].position[2] - self.proteins[i].position[2],
            ];
            
            let norm = (direction[0].powi(2) + direction[1].powi(2) + direction[2].powi(2)).sqrt();
            
            if norm > 0.0 {
                for k in 0..3 {
                    let f_k = force * direction[k] / norm;
                    self.proteins[i].velocity[k] += f_k * self.dt / self.proteins[i].mass;
                    self.proteins[j].velocity[k] -= f_k * self.dt / self.proteins[j].mass;
                }
            }
        }
    }
    
    /// Detect linear clusters (fibrils)
    fn detect_fibrils(&mut self) {
        self.fibrils.clear();
        
        // Simple clustering: find connected components of misfolded proteins
        let mut visited = vec![false; self.proteins.len()];
        
        for i in 0..self.proteins.len() {
            if visited[i] || !self.proteins[i].conformation.is_misfolded() {
                continue;
            }
            
            let mut cluster = vec![i];
            visited[i] = true;
            
            // BFS to find connected proteins
            let mut queue = vec![i];
            while let Some(current) = queue.pop() {
                for j in 0..self.proteins.len() {
                    if visited[j] {
                        continue;
                    }
                    
                    if self.proteins[current].distance(&self.proteins[j]) < self.cutoff {
                        if self.proteins[j].conformation.is_misfolded() {
                            cluster.push(j);
                            visited[j] = true;
                            queue.push(j);
                        }
                    }
                }
            }
            
            // If cluster is large enough, it's a fibril
            if cluster.len() >= 3 {
                self.fibrils.push(Fibril::from_proteins(cluster));
            }
        }
    }
    
    /// Count misfolded proteins
    pub fn count_misfolded(&self) -> usize {
        self.proteins.iter().filter(|p| p.conformation.is_misfolded()).count()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::protein::ProteinType;
    
    #[test]
    fn test_aggregation_setup() {
        let proteins: Vec<_> = (0..10)
            .map(|i| Protein::new(ProteinType::Prion, i))
            .collect();
        
        let sim = AggregationSimulation::new(proteins, 100.0, 0.01);
        assert_eq!(sim.proteins.len(), 10);
    }
    
    #[test]
    fn test_fibril_detection() {
        let mut proteins = vec![
            Protein::new_misfolded(ProteinType::Prion, 0),
            Protein::new_misfolded(ProteinType::Prion, 1),
            Protein::new_misfolded(ProteinType::Prion, 2),
        ];
        
        // Place close together
        proteins[0].position = [0.0, 0.0, 0.0];
        proteins[1].position = [1.0, 0.0, 0.0];
        proteins[2].position = [2.0, 0.0, 0.0];
        
        let mut sim = AggregationSimulation::new(proteins, 100.0, 0.01);
        sim.detect_fibrils();
        
        assert_eq!(sim.fibrils.len(), 1);
        assert_eq!(sim.fibrils[0].size(), 3);
    }
}
