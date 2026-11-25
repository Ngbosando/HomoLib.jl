# P36 + P36 + P60: modal shapes and stresses

These results use the existing Fig.15 geometry, ties, force distribution and
Cyclic-GBMS-LCC reduction. No full physical FE solve is used.

- `most_participating_modes.png`: six elastic modes ranked by the effective
  participation in the actual load, searched over 0--5000 Hz.
- `modal_mass_table.png`: frequencies, residuals, directional effective masses
  and actual-load participation. Values are not renormalized over six modes.
- `harmonic_stress.png` / `.vtu`: peak von Mises stress at the resonance of the
  most load-participating mode, using the original loss factor and load.
- `stress_per_ring.png`: separate views of both P36 rings and P60, with a common
  logarithmic MPa color scale; `P36_1_stress.vtu`, `P36_2_stress.vtu` and
  `P60_stress.vtu` allow separate inspection in ParaView.
- `animation/mode_1.pvd` through `mode_6.pvd`: 48 phase frames per mode.
- `animation/harmonic_stress.pvd`: 48 phase frames of displacement and
  instantaneous von Mises stress at the same harmonic frequency.

In ParaView, open one animation PVD directly: its coordinates are already
visually deformed. No Warp By Vector filter is needed. Remove any previous Warp
filter to avoid applying the deformation twice. The peak displayed movement is
6% of the model extent, using one fixed scale throughout the period, and the
first frame is at the peak displacement phase. The gray geometry in the modal
PNG is the undeformed reference.

`reference_position` retains undeformed coordinates, `displacement_display`
is the applied visual movement and `display_deformation_scale` records the
amplification. Physical `displacement` (animations) and `displacement_real` /
`displacement_imag` (static exports) are unscaled; `geometry_predeformed=1`
identifies a display mesh. Numerical caches, modal masses and stresses are
unchanged. Color the stress animation by `equivalent_stress_Pa` (Cell Data).
The static stress file uses `peak_equivalent_stress_Pa`. Coordinates are metres,
stress is Pa and animation time is seconds. Each animation includes the closing
frame at one period. The six modes in `elastic_modes.pvd` are separate shapes,
not temporal animation frames.

The full tetrahedral display mesh is retained. Only animation files use Float32;
the solved fields in `fields.jls` and the static VTUs retain Float64 precision.
See `analysis.txt` for timings, residuals, selection and model limitations.
