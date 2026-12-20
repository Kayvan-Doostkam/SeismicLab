# Mechanical model and interpretation

In `sl_engine.py`, each example is a fixed-base shear building with ten horizontal displacements relative to the ground. All examples receive the same single acceleration component. `stories.csv` contains total story parameters, not individual member properties. Convert tonnes to kg, MN to N and MN/m to N/m. Acceleration in g is multiplied by 9.80665. Initial displacement, velocity and plastic slip are zero.

## Equilibrium

`M u'' + C u' + Dᵀ Q = −M 1 ag`. M is diagonal. D takes adjacent differences with the first floor measured from the base. Story deformation is `d = D u`. Initial stiffness is `K = Dᵀ diag(k) D`. For mass-normalized modes Φ and circular frequencies ω, `C = M Φ diag(2 ζ ω) Φᵀ M`, with ζ = 0.05. This matrix stays fixed after yielding.

## Restoring force and integration

Each story has an elastic branch of stiffness `b k` in parallel with an elastic-perfectly-plastic branch of stiffness `ke = (1−b) k` and cap `F = (1−b) Fy`. Compute `trial = ke (d − p_old)` and clamp to [−F,F] to get q. Then `Q = b k d + q`. Update slip `p = p_old + (trial − q)/ke` only after convergence. Slider work is the sum of `F |Δp|`, not total input energy.

The solver interpolates acceleration linearly and uses Newmark average acceleration (β=1/4, γ=1/2) with Newton iteration. Maximum absolute force residual divided by the largest story yield force must be below 1e−8 within 30 iterations per step. A coarse step no longer than 0.005 s is halved for the reported response.

## Read the outputs

IDR is signed `100 d/3.2` in percent; the peak is an absolute maximum. Floor acceleration includes ground acceleration. The yield indicator latches when absolute slip exceeds 1e−9 m. Maximum drift across stories and times need not occur simultaneously. The animation amplifies displacement and samples frames; use CSV histories for peaks.

## Scope

The RC, steel and BRB labels describe hypothetical parameter sets, not calibrated systems. There is no member fracture, torsion, soil interaction, strength degradation, P–Delta instability or collapse criterion. The view is not a three-dimensional structural solution. Do not use drift thresholds, colors or slider work as damage classifications. No code compliance or safety assessment is provided.

Method reference: N. M. Newmark (1959), A Method of Computation for Structural Dynamics, ASCE Journal of the Engineering Mechanics Division 85(EM3), 67–94. [DOI](https://doi.org/10.1061/JMCEA3.0000098).
