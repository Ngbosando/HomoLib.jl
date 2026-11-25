# Bulk elastic wave speeds.

"shear (transverse) bulk wave speed  cs = sqrt(E / (2 ρ (1+ν)))"
shear_velocity(; E, nu, rho) = sqrt(E / (2 * rho * (1 + nu)))

"longitudinal (dilatational) bulk wave speed  cl = sqrt(E(1-ν) / (ρ(1+ν)(1-2ν)))"
long_velocity(; E, nu, rho) = sqrt(E * (1 - nu) / (rho * (1 + nu) * (1 - 2 * nu)))
