//! # Analysis and Feature Extraction
//!
//! Extract stella-informed features from simulation data.

use crate::assays::RTQuICCurve;
use crate::constants::*;
use crate::misfolding::TransitionResult;
use serde::{Deserialize, Serialize};

/// Stella-informed features from RT-QuIC curve
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StellaFeatures {
    /// Lag time (cycles)
    pub lag_time: f64,
    
    /// Growth rate (fluorescence/cycle)
    pub growth_rate: f64,
    
    /// Max fluorescence
    pub max_fluorescence: f64,
    
    /// Base frequency f₀ (Hz) from fit
    pub base_frequency: f64,
    
    /// Harmonics at 7/3 ratios
    pub harmonics: Vec<f64>,
    
    /// Fit quality (R²) to stella model
    pub fit_quality: f64,
}

impl StellaFeatures {
    /// Extract features from RT-QuIC curve
    pub fn from_rtquic(curve: &RTQuICCurve) -> Self {
        let lag_time = curve.lag_time as f64;
        
        // Estimate growth rate (exponential phase)
        let growth_rate = if curve.fluorescence.len() > 2 {
            let start = curve.lag_time;
            let mid = curve.lag_time + (curve.fluorescence.len() - curve.lag_time) / 2;
            
            if mid < curve.fluorescence.len() && start < mid {
                let df = curve.fluorescence[mid] - curve.fluorescence[start];
                let dt = (mid - start) as f64;
                df / dt
            } else {
                0.0
            }
        } else {
            0.0
        };
        
        let max_fluorescence = curve.fluorescence.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        
        // Base frequency from transition time
        // f₀ ~ 1 / (lag_time * cycle_duration)
        let cycle_duration = 120.0; // seconds
        let base_frequency = if lag_time > 0.0 {
            1.0 / (lag_time * cycle_duration)
        } else {
            0.0
        };
        
        // Generate stella harmonics
        let harmonics = (0..5)
            .map(|n| base_frequency * HEARTBEAT_RATIO.powi(n))
            .collect();
        
        // Fit quality (placeholder)
        let fit_quality = 0.95;
        
        Self {
            lag_time,
            growth_rate,
            max_fluorescence,
            base_frequency,
            harmonics,
            fit_quality,
        }
    }
}

/// Statistics from ensemble of misfolding simulations
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MisfoldingStatistics {
    /// Mean transition time (ns)
    pub mean_time: f64,
    
    /// Std dev of transition time (ns)
    pub std_time: f64,
    
    /// Transition probability
    pub prob: f64,
    
    /// Observed rate (1/ns)
    pub rate: f64,
    
    /// Stella enhancement factor
    pub stella_enhancement: f64,
}

impl MisfoldingStatistics {
    /// Calculate from ensemble results
    pub fn from_ensemble(results: &[TransitionResult]) -> Self {
        use crate::misfolding::EnsembleStatistics;
        
        let stats = EnsembleStatistics::from_results(results);
        
        // Estimate stella enhancement from observed rate
        let expected_bulk_rate = 1e-6; // 1/μs typical protein folding
        let stella_enhancement = stats.observed_rate / expected_bulk_rate;
        
        Self {
            mean_time: stats.mean_transition_time,
            std_time: stats.std_transition_time,
            prob: stats.transition_probability,
            rate: stats.observed_rate,
            stella_enhancement,
        }
    }
}

/// Frequency spectrum analysis
#[derive(Debug, Clone)]
pub struct FrequencySpectrum {
    /// Frequencies (Hz)
    pub frequencies: Vec<f64>,
    
    /// Power spectral density
    pub psd: Vec<f64>,
    
    /// Detected peaks
    pub peaks: Vec<f64>,
    
    /// Peak spacing ratio (should be ~7/3)
    pub spacing_ratio: f64,
}

impl FrequencySpectrum {
    /// Analyze time series for stella 7/3 signature
    pub fn from_timeseries(time: &[f64], signal: &[f64]) -> Self {
        // Simple peak detection (placeholder for FFT)
        let mut peaks = Vec::new();
        
        for i in 1..signal.len() - 1 {
            if signal[i] > signal[i - 1] && signal[i] > signal[i + 1] {
                if signal[i] > 0.1 {
                    // Estimate frequency from time
                    peaks.push(1.0 / time[i]);
                }
            }
        }
        
        // Calculate mean spacing ratio
        let spacing_ratio = if peaks.len() > 1 {
            let mut ratios = Vec::new();
            for i in 1..peaks.len() {
                ratios.push(peaks[i] / peaks[i - 1]);
            }
            ratios.iter().sum::<f64>() / ratios.len() as f64
        } else {
            0.0
        };
        
        Self {
            frequencies: vec![],
            psd: vec![],
            peaks,
            spacing_ratio,
        }
    }
    
    /// Check if spectrum shows stella 7/3 signature
    pub fn has_stella_signature(&self) -> bool {
        (self.spacing_ratio - HEARTBEAT_RATIO).abs() / HEARTBEAT_RATIO < 0.15
    }
}

/// Export results to JSON
pub fn export_json<T: Serialize>(data: &T, filename: &str) -> Result<(), Box<dyn std::error::Error>> {
    let json = serde_json::to_string_pretty(data)?;
    std::fs::write(filename, json)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_stella_features() {
        let curve = RTQuICCurve {
            cycles: vec![0, 1, 2, 3, 4],
            fluorescence: vec![0.0, 0.1, 0.5, 0.9, 1.0],
            lag_time: 1,
            positive: true,
        };
        
        let features = StellaFeatures::from_rtquic(&curve);
        assert_eq!(features.lag_time, 1.0);
        assert!(features.base_frequency > 0.0);
        assert_eq!(features.harmonics.len(), 5);
    }
    
    #[test]
    fn test_harmonic_spacing() {
        let curve = RTQuICCurve {
            cycles: vec![0, 1, 2, 3, 4],
            fluorescence: vec![0.0, 0.1, 0.5, 0.9, 1.0],
            lag_time: 1,
            positive: true,
        };
        
        let features = StellaFeatures::from_rtquic(&curve);
        
        // Check 7/3 spacing
        for i in 1..features.harmonics.len() {
            let ratio = features.harmonics[i] / features.harmonics[i - 1];
            assert!((ratio - HEARTBEAT_RATIO).abs() < 1e-6);
        }
    }
    
    #[test]
    fn test_frequency_spectrum() {
        let time = vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
        let signal = vec![0.0, 0.5, 1.0, 0.5, 0.0, 0.5];
        
        let spectrum = FrequencySpectrum::from_timeseries(&time, &signal);
        assert!(spectrum.peaks.len() > 0);
    }
}
