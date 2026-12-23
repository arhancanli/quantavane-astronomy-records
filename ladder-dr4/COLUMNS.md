# Columns
uas = micro-arcseconds. "corrected" = parallax minus the bias estimate of the release (DR3: Lindegren et al. 2021; DR4: `tentative_parallax_bias`). Errors of parallaxes are the formal ones of the catalogue; the fits multiply them by 1.1.

**results.csv** program (1, 2, published); gaia_release; key (short name used by the scripts); treatment; shift_prior_uas (what was assumed about the leftover shift); shift_uas, e_shift_uas (fitted shift, positive = corrected parallax too large); M_H_W, e_M (Cepheid luminosity at 10 days and solar metallicity, scale of our fit, mag); H0_three_anchors, e_H0; H0_milky_way_alone, e_H0_mw (km/s/Mpc, error of the ladder fit without the further 0.3 of the SH0ES team).

**cepheids_hst.csv** name; gaia_dr3_id; gaia_dr4_id; ra_deg, dec_deg; G; BP_RP; logP; mW_H, e_mW_H (HST Wesenheit magnitude, Riess et al. 2021); Fe_H; plx_dr3_uas, e_plx_dr3_uas, bias_dr3_uas, plx_dr3_corr_uas; the same for dr4 (ordinary solution, all_source_astrometry); gof_dr4 (astrometric_gof_al); unreliable_dr4 (unreliable_astrometry); gaia_source_origin (origin of the solution in the main table); gaia_source_plx_uas (parallax there, empty if none); plx_photometric_uas (from the quoted fit); residual_uas (corrected DR4 minus fitted shift minus photometric); residual_in_errors.

**cepheids_hst_cov_dr3.csv, cepheids_hst_cov_dr4.csv** 65 x 65 correlated part of the parallax errors, uas squared, same order as cepheids_hst.csv; first line = names. DR4: angular term plus formal covariance of ESA's correction. DR3: angular term only.

**cepheids_in_clusters.csv** cepheid; cluster; membership_prob_pub, separation_pc_pub, cluster_plx_dr3_pub_uas, e_... (Cruz Reyes and Anderson 2023); G; gof_dr4; gaia_dr4_id; cluster_plx_dr3_uas, e_..., members_dr3 and the same for dr4 (our fits, corrected parallaxes of faint members); cepheid_plx_dr3_uas, e_..., bias_dr3_uas, cepheid_plx_dr4_uas, e_..., bias_dr4_uas (not corrected parallax, formal error, bias); cepheid_minus_cluster_dr4_uas, e_difference_uas (corrected, with all errors); hst_photometry; sample (primary, full only, no); reason; prog1_... (the same star in the first program: difference, error, good astrometric fit 1 or 0, cluster parallax, error, members).

**giants_dr3.csv, giants_dr4.csv** cluster; gaia_id (of that release); G; BP_RP; plx_uas, e_plx_uas; plx_corr_uas; minus_cluster_uas (corrected parallax minus mean of the faint members); e_difference_uas; cluster_faint_mean_uas; cluster_faint_stars. **giants_dr4_program1.csv** the same for the first program, with DR3 numbers.

**gaia_source_differs.csv** name; gaia_dr4_id; G; plx_ordinary_uas, e_plx_ordinary_uas; plx_gaia_source_uas; gaia_source_origin; used_in_fit.

**quasars_by_latitude.csv** abs_b_from, abs_b_to (degrees); G_range; in_gaia_crf4 (yes = quasar of the reference frame, no = other object of the same table); number; mean_corrected_parallax_uas; error_uas (from the scatter). **quasars_coverage.json** how many of 48 pieces of the sky are complete.

**typed_numbers.csv** number typed by hand in the paper; context (search pattern); source; basis (what the source says).
