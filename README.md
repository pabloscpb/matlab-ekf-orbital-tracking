Extended Kalman Filter (EKF) for Satellite Orbit Tracking (MATLAB)

Implements a continuous-discrete Extended Kalman Filter in MATLAB to estimate the 2D position and velocity of a satellite in a geostationary-scale orbit from noisy radial distance measurements:
- Nonlinear orbital propagation: Integrates two-body gravitational dynamics at high temporal resolution (T = 0.0001 h) using Euler integration and analytical state-transition Jacobians.
- Measurement update: Incorporates noisy radial range measurements every 0.1 h using analytical observation Jacobians and Kalman gain updates.
- Validation and diagnostics: Plots true vs. estimated trajectories, radial tracking performance, actual position error vs. EKF covariance-predicted uncertainty, and measurement noise standard deviation reduction.

Requirements:
- MATLAB (base installation, no specialized toolboxes required)
- Input dataset Variables_Orbita.mat (containing tt, Cxy_true, zmed, sig2w, sig2v, GM)
