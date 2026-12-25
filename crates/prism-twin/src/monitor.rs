//! 3-channel Mondrian `(lot_id, regime_id)` anytime-valid lot-drift monitor
//! powered directly by upstream `fs-eproc::lot_drift::LotDriftSuite`.

use crate::TwinError;
use crate::upstream_bridge::BridgedLotDriftSuite;
pub use fs_eproc::lot_drift::{
    CalibrationStalenessReceipt, DriftChannelKind, DriftStatus, LotDriftConfig, SegmentVerdict,
};

/// Mondrian `(lot_id, regime_id)` anytime-valid production & field drift monitor.
pub struct LotMonitor {
    suite: BridgedLotDriftSuite,
}

impl LotMonitor {
    /// Construct a validated lot-drift monitor with explicit Ville threshold `alpha`.
    pub fn try_new(config: LotDriftConfig) -> Result<Self, TwinError> {
        Ok(Self {
            suite: BridgedLotDriftSuite::try_new(config)?,
        })
    }

    /// Standard PrismSim monitoring configuration (`α = 0.05`, 95% nominal
    /// interval coverage, warning at 60% of log-threshold, `min_samples = 8`).
    #[must_use]
    pub fn default_config(multiplicity_divisor: usize) -> LotDriftConfig {
        LotDriftConfig {
            alpha: 0.05,
            coverage_nominal_alpha: 0.05,
            warning_log_fraction: 0.60,
            min_samples: 8,
            max_consecutive_missing: 5,
            multiplicity_divisor: multiplicity_divisor.max(1),
        }
    }

    /// Register one isolated `(lot_id, regime_id)` segment with frozen reference
    /// prediction residuals and input feature samples from calibration.
    pub fn register_segment(
        &mut self,
        lot_id: &str,
        regime_id: &str,
        reference_residuals: Vec<f64>,
        reference_inputs: Vec<f64>,
    ) -> Result<(), TwinError> {
        self.suite
            .register_segment(lot_id, regime_id, reference_residuals, reference_inputs)
    }

    /// Ingest one timestamped observation into its `(lot_id, regime_id)` segment
    /// and return the anytime-valid [`SegmentVerdict`] (including an immutable
    /// [`CalibrationStalenessReceipt`] when drift crosses threshold).
    pub fn observe(
        &mut self,
        lot_id: &str,
        regime_id: &str,
        timestamp_s: f64,
        prediction_residual: Option<f64>,
        input_feature: Option<f64>,
        interval_covered: Option<bool>,
    ) -> Result<SegmentVerdict, TwinError> {
        self.suite.observe(
            lot_id,
            regime_id,
            timestamp_s,
            prediction_residual,
            input_feature,
            interval_covered,
        )
    }

    /// Ville log e-value drift alarm threshold `ln(1 / alpha_eff)`.
    #[must_use]
    pub fn drift_log_threshold(&self) -> f64 {
        self.suite.drift_log_threshold()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fs_rand::StreamKey;

    #[test]
    fn mondrian_monitor_isolates_drifted_lot_b_while_lot_a_remains_stable() {
        let mut monitor = LotMonitor::try_new(LotMonitor::default_config(2)).expect("monitor");
        let mut ref_stream = StreamKey::from_exec_parts(2026_0503, 1, 0, 0)
            .unwrap()
            .stream();
        let ref_res: Vec<f64> = (0..120).map(|_| ref_stream.next_normal()).collect();
        let ref_inp: Vec<f64> = (0..120)
            .map(|_| 658.0 + 0.5 * ref_stream.next_normal())
            .collect();

        monitor
            .register_segment("LOT-A", "indoor-25C", ref_res.clone(), ref_inp.clone())
            .expect("reg A");
        monitor
            .register_segment("LOT-B", "indoor-25C", ref_res, ref_inp)
            .expect("reg B");

        let mut obs_stream = StreamKey::from_exec_parts(2026_0503, 2, 0, 0)
            .unwrap()
            .stream();

        let mut last_a = None;
        let mut last_b = None;
        for step in 1..=45 {
            let t = f64::from(step);
            // Lot A stays completely on-spec.
            let va = monitor
                .observe(
                    "LOT-A",
                    "indoor-25C",
                    t,
                    Some(obs_stream.next_normal()),
                    Some(658.0 + 0.5 * obs_stream.next_normal()),
                    Some(true),
                )
                .expect("obs A");
            last_a = Some(va);

            // Lot B arrives shifted +2.5 nm on input wavelength & +2.2 sigma residual!
            let vb = monitor
                .observe(
                    "LOT-B",
                    "indoor-25C",
                    t,
                    Some(2.2 + obs_stream.next_normal()),
                    Some(660.5 + 0.5 * obs_stream.next_normal()),
                    Some(step % 3 != 0),
                )
                .expect("obs B");
            last_b = Some(vb);
        }

        let va = last_a.unwrap();
        let vb = last_b.unwrap();
        assert_eq!(va.status, DriftStatus::Stable);
        assert!(va.staleness_receipt.is_none());

        assert_eq!(vb.status, DriftStatus::Drift);
        let receipt = vb
            .staleness_receipt
            .expect("drifted lot B must emit CalibrationStalenessReceipt");
        assert_eq!(receipt.segment.lot_id, "LOT-B");
        assert_eq!(receipt.demotion_cause, "drift");
        assert!(!receipt.no_claim.is_empty());
    }
}
