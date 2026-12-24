//! Isolated bridge to upstream `fs-phs` structurally passive port-Hamiltonian
//! circuit integration.
//!
//! Per `docs/ARCHITECTURE.md` §4.2, all `fs-phs` imports in `prism-emit` stay
//! localized to this internal module.

use crate::EmitError;
use fs_phs::{PortHamiltonian, QuadraticStorage, StepRecord, step};

/// Validated 2-state RLC discharge loop modeled as an admitted `fs-phs`
/// port-Hamiltonian system with state `x = [q_coulomb, phi_weber]`.
pub(crate) struct PassiveRlcLoop {
    sys: PortHamiltonian,
    capacitance_f: f64,
    inductance_h: f64,
}

/// Output of one Gonzalez discrete-gradient time step on [`PassiveRlcLoop`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RlcStepResult {
    /// Capacitor charge `q` at end of step (C).
    pub(crate) q_c: f64,
    /// Inductor flux linkage `phi` at end of step (Wb).
    pub(crate) phi_wb: f64,
    /// Capacitor voltage `v_C = q / C` at end of step (V).
    pub(crate) v_cap_v: f64,
    /// Loop current `i_L = phi / L` at end of step (A).
    pub(crate) i_loop_a: f64,
    /// Step energy change `H(x1) - H(x0)` (J).
    pub(crate) delta_h_j: f64,
    /// Energy dissipated in loop resistance `R_loop` during step (J).
    pub(crate) dissipated_j: f64,
    /// Energy supplied through the diode voltage port during step (J; negative
    /// means energy delivered OUT of the RLC tank into the diode junction).
    pub(crate) supplied_j: f64,
    /// Gonzalez discrete energy balance residual `delta_h + dissipated - supplied` (J).
    pub(crate) balance_residual_j: f64,
    /// Independent passivity defect `delta_h - supplied` (J; `<= 0` for passive).
    pub(crate) supply_defect_j: f64,
}

impl PassiveRlcLoop {
    /// Construct an admitted passive RLC pulser discharge loop.
    ///
    /// State `x = [q, phi]`, Hamiltonian `H(x) = 0.5 q^2 / C + 0.5 phi^2 / L`,
    /// effort `grad H = [v_C, i_L]`:
    /// - `dq/dt = -i_L`
    /// - `dphi/dt = v_C - R_loop * i_L - v_port`
    pub(crate) fn try_new(
        capacitance_f: f64,
        inductance_h: f64,
        resistance_ohm: f64,
    ) -> Result<Self, EmitError> {
        for (field, value) in [
            ("capacitance_f", capacitance_f),
            ("inductance_h", inductance_h),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(EmitError::InvalidParameter { field, value });
            }
        }
        if !resistance_ohm.is_finite() || resistance_ohm < 0.0 {
            return Err(EmitError::InvalidParameter {
                field: "resistance_ohm",
                value: resistance_ohm,
            });
        }

        let q_mat = vec![1.0 / capacitance_f, 0.0, 0.0, 1.0 / inductance_h];
        let storage = QuadraticStorage::new(q_mat, 2)
            .map_err(|err| EmitError::Upstream(format!("fs-phs storage: {err:?}")))?;
        let j = vec![0.0, -1.0, 1.0, 0.0];
        let r = vec![0.0, 0.0, 0.0, resistance_ohm];
        let g = vec![0.0, -1.0];
        let sys = PortHamiltonian::new(2, 1, j, r, g, Box::new(storage))
            .map_err(|err| EmitError::Upstream(format!("fs-phs system: {err:?}")))?;

        Ok(Self {
            sys,
            capacitance_f,
            inductance_h,
        })
    }

    /// Stored electromagnetic energy `0.5 q^2 / C + 0.5 phi^2 / L` in joules.
    #[must_use]
    pub(crate) fn energy_j(&self, q_c: f64, phi_wb: f64) -> f64 {
        0.5 * (q_c * q_c) / self.capacitance_f + 0.5 * (phi_wb * phi_wb) / self.inductance_h
    }

    /// Advance the RLC tank by `dt_s` under held port voltage `v_port_v` using
    /// `fs-phs`'s Gonzalez discrete-gradient integrator.
    pub(crate) fn advance(
        &self,
        q_c: f64,
        phi_wb: f64,
        v_port_v: f64,
        dt_s: f64,
    ) -> Result<RlcStepResult, EmitError> {
        let rec: StepRecord = step(&self.sys, &[q_c, phi_wb], &[v_port_v], dt_s)
            .map_err(|err| EmitError::Upstream(format!("fs-phs step: {err:?}")))?;
        let q1 = rec.x[0];
        let phi1 = rec.x[1];
        Ok(RlcStepResult {
            q_c: q1,
            phi_wb: phi1,
            v_cap_v: q1 / self.capacitance_f,
            i_loop_a: phi1 / self.inductance_h,
            delta_h_j: rec.delta_h,
            dissipated_j: rec.dissipated,
            supplied_j: rec.supplied,
            balance_residual_j: rec.balance_residual(),
            supply_defect_j: rec.supply_defect(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::PassiveRlcLoop;
    use fs_math::det;

    #[test]
    fn passive_rlc_loop_matches_analytic_underdamped_ring_and_conserves_energy() {
        let c = 10.0e-9; // 10 nF
        let l = 20.0e-9; // 20 nH
        let r = 0.5; // 0.5 ohm (underdamped: alpha = R/(2L) = 1.25e7, w0 = 1/sqrt(LC) = 7.071e7)
        let v0 = 20.0;
        let rlc = PassiveRlcLoop::try_new(c, l, r).expect("admitted rlc");

        let mut q = c * v0;
        let mut phi = 0.0;
        let h0 = rlc.energy_j(q, phi);
        let dt = 0.1e-9;
        let mut total_diss = 0.0;
        let mut max_balance_err = 0.0_f64;

        let omega0 = 1.0 / det::sqrt(l * c);
        let alpha = r / (2.0 * l);
        let omega_d = det::sqrt(omega0 * omega0 - alpha * alpha);

        let mut max_i_err = 0.0_f64;
        for step_idx in 1..=200 {
            let res = rlc.advance(q, phi, 0.0, dt).expect("step");
            q = res.q_c;
            phi = res.phi_wb;
            total_diss += res.dissipated_j;
            max_balance_err = max_balance_err.max(res.balance_residual_j.abs());
            assert!(res.supply_defect_j <= 1.0e-15);

            // Analytic underdamped RLC current: i(t) = (v0 / (L * omega_d)) * exp(-alpha * t) * sin(omega_d * t)
            let t = f64::from(step_idx) * dt;
            let i_exact = (v0 / (l * omega_d)) * det::exp(-alpha * t) * det::sin(omega_d * t);
            max_i_err = max_i_err.max((res.i_loop_a - i_exact).abs());
        }

        let h_end = rlc.energy_j(q, phi);
        assert!(
            ((h_end + total_diss) - h0).abs() / h0 < 1.0e-12,
            "energy conservation mismatch"
        );
        assert!(max_balance_err < 1.0e-16);
        // Gonzalez midpoint is 2nd-order accurate (dt = 0.1 ns << T = 89 ns).
        assert!(max_i_err < 5.0e-3, "max_i_err={max_i_err} A");
    }
}
