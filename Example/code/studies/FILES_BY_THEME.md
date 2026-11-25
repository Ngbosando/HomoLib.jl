# studies/ — un dossier par sujet

- **bihelical/** — cellule réduite bi-hélicoïdale (`wfem_bihelical.jl` + `bihelical_spiral_n2`, `bihelical_sevenwire`, `bihelical_multiwire`, `bihelical_wfe`, `bihelical_cell_view`, `bihelical_test`).
- **cable7/** — câble 7 fils, WFEM (`wfem_cable7_base`, `wfem_cable7_twisted`(_probe), `wfem_cable7_prestress`, `wfem_cable7_benchmark`, `wfem_cable7_parallel`, `wfem_cable7_table1`, `wfem_single_twisted_wire_probe`, `cable7_prestress`, agrégateur `wfem_cable7.jl`).
- **spiral19/** — toron spiralé 19 fils, Fig. 7 (`spiral19_wfem_fig7`, `_run_fig7_coarse`, `occ_spiral19_solve`).
- **heat/** — échangeur de chaleur, Fig. 5/6 (`heat_exchanger_alvaro` builder, `_heat_fig6_scatter`, `run_heat_fig6i`(_prism), `heat_fig5_modes`, `_test_blocks_inplace` gate de régression).
- **beam/** — poutre homogène, Fig. 8/9 (`_beam_fig8`, `beam_fig9_frf`).
- **frame/** - frame 2D de l'article Silva-Mencik-Arruda (`frame_article_case`, `frame_frf`). Le maillage reste dans `../mesh/article_2d_frame.jl`.
- **aicraft/** - fuselage 3D de l'article (`aircraft_article_case`, `aircaft_frf`). Le maillage reste dans `../mesh/article_aircraft_fuselage.jl`.
- **multiwire/** — validation multifils 2010 (`wfem_multiwire2010_validation`).
- **safe/** — comparaisons WFEM ↔ SAFE (`wfem_helical_safe2d_probe`, `safe_vs_wfem_treyssede`, `compare7_phase_velocity`, `compare7_helical_vs_safe`).

Scripts transverses (déplacés dans leurs dossiers thématiques) : `beam/poutre1D.jl`, `cable7/wfem_validation_2025.jl` (suite Treyssède Fig. 4/5).

Réponse forcée (FRF) : outil `../FRF/frf.jl` (`fem_frf`, `wfem_frf`) ; exemples par étude `beam/beam_fig9_frf.jl`, `cable7/cable7_frf.jl`, `spiral19/spiral19_frf.jl`, `heat/heat_frf.jl` (fonctions `run_<etude>_frf` + appel démo).
