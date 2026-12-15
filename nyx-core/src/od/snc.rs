/*
    Nyx, blazing fast astrodynamics
    Copyright (C) 2018-onwards Christopher Rabotin <christopher.rabotin@gmail.com>

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU Affero General Public License as published
    by the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Affero General Public License for more details.

    You should have received a copy of the GNU Affero General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
*/

use crate::cosmic::AstroPhysicsSnafu;
use crate::dynamics::guidance::LocalFrame;
use crate::errors::StateAstroSnafu;
use crate::linalg::allocator::Allocator;
use crate::linalg::{DefaultAllocator, DimName, OMatrix, OVector, U3, U6};
use crate::md::StateParameter;
use crate::od::{ODError, ODStateSnafu};
use crate::time::{Duration, Epoch};
use anise::prelude::Orbit;
use log::debug;
use snafu::ResultExt;
use std::fmt;

#[allow(clippy::upper_case_acronyms)]
pub type ProcessNoise3D = ProcessNoise<U3>;

#[allow(clippy::upper_case_acronyms)]
pub type ProcessNoise6D = ProcessNoise<U6>;

#[derive(Clone, PartialEq)]
#[allow(clippy::upper_case_acronyms)]
pub struct ProcessNoise<A: DimName>
where
    DefaultAllocator: Allocator<A> + Allocator<A, A>,
{
    /// Time at which this SNC starts to become applicable
    pub start_time: Option<Epoch>,
    /// Specify the local frame of this SNC
    pub local_frame: Option<LocalFrame>,
    /// Enables state noise compensation (process noise) only be applied if the time between measurements is less than the disable_time
    pub disable_time: Duration,
    // Stores the initial epoch when the SNC is requested, needed for decay. Kalman filter will edit this automatically.
    pub init_epoch: Option<Epoch>,
    diag: OVector<f64, A>,
    pub decay_diag: Option<Vec<f64>>,
    // Stores the previous epoch of the SNC request, needed for disable time
    pub prev_epoch: Option<Epoch>,
}

impl<A> fmt::Debug for ProcessNoise<A>
where
    A: DimName,
    DefaultAllocator: Allocator<A> + Allocator<A, A>,
{
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let mut fmt_cov = Vec::with_capacity(A::dim());
        if let Some(decay) = &self.decay_diag {
            for (i, dv) in decay.iter().enumerate() {
                fmt_cov.push(format!(
                    "{:.1e} × exp(- {:.1e} × t)",
                    self.diag[i] * 1e6,
                    dv
                ));
            }
        } else {
            for i in 0..A::dim() {
                fmt_cov.push(format!("{:.1e}", self.diag[i] * 1e6));
            }
        }
        write!(
            f,
            "Process noise: diag({}) mm/s^2 {} {}",
            fmt_cov.join(", "),
            if let Some(lf) = self.local_frame {
                format!("in {lf:?}")
            } else {
                "".to_string()
            },
            if let Some(start) = self.start_time {
                format!("starting at {start}")
            } else {
                "".to_string()
            }
        )
    }
}

impl<A> fmt::Display for ProcessNoise<A>
where
    A: DimName,
    DefaultAllocator: Allocator<A> + Allocator<A, A>,
{
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl<A: DimName> ProcessNoise<A>
where
    DefaultAllocator: Allocator<A> + Allocator<A, A>,
{
    /// Initialize a state noise compensation structure from the diagonal values
    pub fn from_diagonal(
        values: &[f64],
        disable_time: Duration,
        local_frame: Option<LocalFrame>,
    ) -> Self {
        assert_eq!(
            values.len(),
            A::dim(),
            "Not enough values for the size of the SNC matrix"
        );

        assert_eq!(
            A::dim() % 3,
            0,
            "SNC matrix dimensions need to be divisible by three."
        );

        let mut diag = OVector::zeros();
        for (i, v) in values.iter().enumerate() {
            diag[i] = *v;
        }

        Self {
            diag,
            disable_time,
            start_time: None,
            local_frame,
            decay_diag: None,
            init_epoch: None,
            prev_epoch: None,
        }
    }

    /// Initialize an SNC with a time at which it should start
    pub fn with_start_time(disable_time: Duration, values: &[f64], start_time: Epoch) -> Self {
        let mut me = Self::from_diagonal(values, disable_time, None);
        me.start_time = Some(start_time);
        me
    }

    /// Initialize an exponentially decaying SNC with initial SNC and decay constants.
    /// Decay constants in seconds since start of the tracking pass.
    pub fn with_decay(
        values: &[f64],
        disable_time: Duration,
        decay_constants_s: &[f64],
        local_frame: Option<LocalFrame>,
    ) -> Self {
        assert_eq!(
            decay_constants_s.len(),
            A::dim(),
            "Not enough decay constants for the size of the SNC matrix"
        );

        let mut me = Self::from_diagonal(values, disable_time, local_frame);
        me.decay_diag = Some(decay_constants_s.to_vec());
        me
    }

    /// Returns the SNC matrix (_not_ incl. Gamma matrix approximation) at the provided Epoch.
    /// May be None if:
    ///  1. Start time of this matrix is _after_ epoch
    ///  2. Time between epoch and previous epoch (set in the Kalman filter!) is longer than disabling time
    pub fn to_matrix(&self, epoch: Epoch) -> Option<OMatrix<f64, A, A>> {
        if let Some(start_time) = self.start_time
            && start_time > epoch
        {
            // This SNC applies only later
            debug!("@{epoch} SNC starts at {start_time}");
            return None;
        }

        // Check the disable time, and return no SNC if the previous SNC was computed too long ago
        if let Some(prev_epoch) = self.prev_epoch
            && epoch - prev_epoch > self.disable_time
        {
            debug!(
                "@{} SNC disabled: prior use greater than {}",
                epoch, self.disable_time
            );
            return None;
        }
        // Build a static matrix
        let mut snc = OMatrix::<f64, A, A>::zeros();
        for i in 0..self.diag.nrows() {
            snc[(i, i)] = self.diag[i];
        }

        if let Some(decay) = &self.decay_diag {
            // Let's apply the decay to the diagonals
            let total_delta_t = (epoch - self.init_epoch.unwrap()).to_seconds();
            for i in 0..self.diag.nrows() {
                snc[(i, i)] *= (-decay[i] * total_delta_t).exp();
            }
        }

        debug!(
            "@{} SNC diag {:?}",
            epoch,
            snc.diagonal().iter().copied().collect::<Vec<f64>>()
        );

        Some(snc)
    }

    pub fn propagate<S: DimName>(
        &self,
        nominal_orbit: Orbit,
        delta_t: Duration,
    ) -> Result<Option<OMatrix<f64, S, S>>, ODError>
    where
        DefaultAllocator: Allocator<S> + Allocator<S, S> + Allocator<S, A> + Allocator<A, S>,
    {
        if let Some(mut snc_matrix) = self.to_matrix(nominal_orbit.epoch) {
            let noise_dim = A::dim();
            if !noise_dim.is_multiple_of(3) {
                return Err(ODError::ODLimitation {
                    action: format!(
                        "SNC requires complete acceleration triplets, got {noise_dim} components"
                    ),
                });
            }

            let num_blocks = noise_dim / 3;
            let required_rows = 6 * num_blocks;
            let state_rows = S::dim();
            if state_rows < required_rows {
                return Err(ODError::ODLimitation {
                    action: format!(
                        "SNC with {noise_dim} acceleration components requires at least \
                         {required_rows} state rows, got {state_rows}"
                    ),
                });
            }

            if let Some(local_frame) = self.local_frame {
                // Rotate the SNC from the definition frame into the state frame.
                let dcm = nominal_orbit
                    .dcm_to_inertial(local_frame)
                    .context(AstroPhysicsSnafu)
                    .context(StateAstroSnafu {
                        param: StateParameter::Epoch(),
                    })
                    .context(ODStateSnafu {
                        action: "rotating SNC from definition frame into state frame",
                    })?;

                // Each 3-term in the process noise is for a velocity vector, we treat them all as
                // independent velocity vectors in the same frame so using the same rotation matrix
                // without cross terms
                let mut rotation = OMatrix::<f64, A, A>::zeros();
                for offset in (0..noise_dim).step_by(3) {
                    rotation
                        .fixed_view_mut::<3, 3>(offset, offset)
                        .copy_from(&dcm.rot_mat);
                }
                snc_matrix = &rotation * snc_matrix * &rotation.transpose();
            }

            if delta_t > self.disable_time {
                return Ok(None);
            }

            // Let's compute the Gamma matrix, an approximation of the time integral
            // which assumes that the acceleration is constant between these two measurements.
            let mut gamma = OMatrix::<f64, S, A>::zeros();
            let delta_t = delta_t.to_seconds();
            for blk in 0..num_blocks {
                for i in 0..3 {
                    let idx_i = i + 6 * blk;
                    let idx_j = i + 3 * blk;
                    let idx_k = i + 3 + 6 * blk;
                    // For first block
                    // (0, 0) (1, 1) (2, 2) <=> \Delta t^2/2
                    // (3, 0) (4, 1) (5, 2) <=> \Delta t
                    // Second block
                    // (6, 3) (7, 4) (8, 5) <=> \Delta t^2/2
                    // (9, 3) (10, 4) (11, 5) <=> \Delta t
                    // * \Delta t^2/2
                    // (i, i) when blk = 0
                    // (i + A::dim() * blk, i + 3) when blk = 1
                    // (i + A::dim() * blk, i + 3 * blk)
                    // * \Delta t
                    // (i + 3, i) when blk = 0
                    // (i + 9, i + 3) when blk = 1
                    // (i + 3 + 6 * blk, i + 3 * blk)
                    gamma[(idx_i, idx_j)] = delta_t.powi(2) / 2.0;
                    gamma[(idx_k, idx_j)] = delta_t;
                }
            }
            Ok(Some(&gamma * snc_matrix * &gamma.transpose()))
        } else {
            Ok(None)
        }
    }
}

impl ProcessNoise3D {
    /// Initialize the process noise from velocity errors over time
    pub fn from_velocity_km_s(
        velocity_noise: &[f64; 3],
        noise_duration: Duration,
        disable_time: Duration,
        local_frame: Option<LocalFrame>,
    ) -> Self {
        let mut diag = OVector::<f64, U3>::zeros();
        for (i, v) in velocity_noise.iter().enumerate() {
            diag[i] = *v / noise_duration.to_seconds();
        }

        Self {
            diag,
            disable_time,
            start_time: None,
            local_frame,
            decay_diag: None,
            init_epoch: None,
            prev_epoch: None,
        }
    }
}

#[test]
fn test_snc_init() {
    use crate::time::Unit;
    let snc_expo = ProcessNoise3D::with_decay(
        &[1e-6, 1e-6, 1e-6],
        2 * Unit::Minute,
        &[3600.0, 3600.0, 3600.0],
        None,
    );
    println!("{snc_expo}");

    let snc_std = ProcessNoise3D::with_start_time(
        2 * Unit::Minute,
        &[1e-6, 1e-6, 1e-6],
        Epoch::from_et_seconds(3600.0),
    );
    println!("{snc_std}");

    let snc_vel = ProcessNoise3D::from_velocity_km_s(
        &[1e-2, 1e-2, 1e-2],
        Unit::Hour * 2,
        Unit::Minute * 2,
        Some(LocalFrame::RIC),
    );

    let diag_val = 1e-2 / (Unit::Hour * 2).to_seconds();
    assert_eq!(
        snc_vel
            .to_matrix(Epoch::from_et_seconds(3600.0))
            .unwrap()
            .diagonal(),
        OVector::<f64, U3>::new(diag_val, diag_val, diag_val)
    );
    assert_eq!(snc_vel.local_frame, Some(LocalFrame::RIC));
}

#[test]
fn process_noise_rejects_incompatible_dimensions() {
    use crate::linalg::{U4, U9, U12};
    use anise::constants::frames::EARTH_J2000;

    let orbit = Orbit::cartesian(
        7000.0,
        1200.0,
        900.0,
        -1.5,
        6.8,
        2.4,
        Epoch::from_et_seconds(3600.0),
        EARTH_J2000,
    );
    let step = Duration::from_seconds(1.0);
    let incomplete_triplet =
        ProcessNoise::<U4>::from_diagonal(&[1e-12; 4], step, Some(LocalFrame::RIC));
    assert!(matches!(
        incomplete_triplet.propagate::<U12>(orbit, step),
        Err(ODError::ODLimitation { .. })
    ));

    let three_triplets =
        ProcessNoise::<U9>::from_diagonal(&[1e-12; 9], step, Some(LocalFrame::RIC));
    assert!(matches!(
        three_triplets.propagate::<U12>(orbit, step),
        Err(ODError::ODLimitation { .. })
    ));
}

#[test]
fn process_noise_rotation_preserves_ric_covariance() {
    use anise::constants::frames::EARTH_J2000;

    let orbit = Orbit::cartesian(
        7000.0,
        1200.0,
        900.0,
        -1.5,
        6.8,
        2.4,
        Epoch::from_et_seconds(3600.0),
        EARTH_J2000.with_mu_km3_s2(crate::GMAT_EARTH_GM),
    );
    let rotation = orbit.dcm_to_inertial(LocalFrame::RIC).unwrap().rot_mat;
    let step = Duration::from_seconds(2.0);

    // Noise confined to one RIC direction must stay in that direction.
    for axis in 0..3 {
        let mut variances = OVector::<f64, U3>::zeros();
        variances[axis] = 4e-12;
        let noise =
            ProcessNoise3D::from_diagonal(variances.as_slice(), step, Some(LocalFrame::RIC));
        let propagated = noise.propagate::<U6>(orbit, step).unwrap().unwrap();

        // compare the position variance by rotating the calculated one back into the RIC frame
        let position_covariance =
            rotation.transpose() * propagated.fixed_view::<3, 3>(0, 0) * rotation;
        let expected =
            OMatrix::<f64, U3, U3>::from_diagonal(&variances) * step.to_seconds().powi(4) / 4.0;
        assert!((position_covariance - expected).norm() < 1e-22);

        // compare the velocity variance by rotating the calculated one back into the RIC frame
        let velocity_covariance =
            rotation.transpose() * propagated.fixed_view::<3, 3>(3, 3) * rotation;
        let expected =
            OMatrix::<f64, U3, U3>::from_diagonal(&variances) * step.to_seconds().powi(2);
        assert!((velocity_covariance - expected).norm() < 1e-22);
    }
}

#[test]
fn six_dimensional_process_noise_preserves_the_full_rotated_covariance() {
    use crate::linalg::U12;
    use anise::constants::frames::EARTH_J2000;
    use nalgebra::SMatrix;

    let orbit = Orbit::cartesian(
        7000.0,
        1200.0,
        900.0,
        -1.5,
        6.8,
        2.4,
        Epoch::from_et_seconds(3600.0),
        EARTH_J2000.with_mu_km3_s2(crate::GMAT_EARTH_GM),
    );
    let step = Duration::from_seconds(3.0);
    let variances = OVector::<f64, U6>::new(1e-12, 2e-12, 3e-12, 4e-12, 5e-12, 6e-12);
    let noise = ProcessNoise6D::from_diagonal(variances.as_slice(), step, Some(LocalFrame::RIC));
    let propagated = noise.propagate::<U12>(orbit, step).unwrap().unwrap();

    // the rotation of the Gamma matrix rotates into a (position, velocity, position, velocity)
    // vector
    let position_indices = [0, 1, 2, 6, 7, 8];
    let position_covariance = OMatrix::<f64, U6, U6>::from_fn(|i, j| {
        propagated[(position_indices[i], position_indices[j])]
    });
    let state_rotation = orbit.dcm_to_inertial(LocalFrame::RIC).unwrap();

    let mut rotation = SMatrix::<f64, 6, 6>::zeros();
    for offset in (0..6).step_by(3) {
        rotation
            .fixed_view_mut::<3, 3>(offset, offset)
            .copy_from(&state_rotation.rot_mat);
    }
    let expected =
        rotation * OMatrix::<f64, U6, U6>::from_diagonal(&variances) * step.to_seconds().powi(4)
            / 4.0
            * rotation.transpose();
    assert!((position_covariance - expected).norm() < 1e-22);

    let velocity_indices = [3, 4, 5, 9, 10, 11];
    let velocity_covariance = OMatrix::<f64, U6, U6>::from_fn(|i, j| {
        propagated[(velocity_indices[i], velocity_indices[j])]
    });
    let rotation = orbit.dcm_to_inertial(LocalFrame::RIC).unwrap().state_dcm();
    let expected = rotation
        * OMatrix::<f64, U6, U6>::from_diagonal(&variances)
        * step.to_seconds().powi(2)
        * rotation.transpose();
    assert!((velocity_covariance - expected).norm() < 1e-22);
}
