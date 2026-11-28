simple_S1_s11001 (iw_intpsi; in the report: discrete, S = 1, seed 11001): topology_compare_walks_dropped.png (make_compare_plots.py --baseline-variant walks_dropped)

One genome axis; truth species, RCK MC strict species (haplotypes after the scorer's one A/B swap per phase block), CoRAL strict cycles (coral:walks_dropped: cycles only, linear walks dropped before scoring; decomposition-only). -> = the table scorer's pairing (score_nolinear/aa_eval/aa_species_metrics.tsv for CoRAL). An empty answer is drawn as an empty panel.

drawn: RCK MC 1 species, pairs {'ec1': 'ecdna1'}; CoRAL 1 cycles, pairs {'cycle1': 'ecdna1'}

scores (../bench_IW/bench_iw_intpsi_table.tsv; phased = within phase blocks, RCK MC only):
                  method  n_truth  n_strict  n_missed  n_false  blind_exact_cycles  phased_exact_cycles  blind_jseg_best_mean  blind_jadj_best_mean  cn_recall  cn_precision  proportion_tv
                  RCK MC  1.00  1.00  0.00  0.00  1.00  1.00  1.00  1.00  1.00  1.00  0.00
                   CoRAL  1.00  1.00  0.00  0.00  1.00  -  1.00  1.00  0.96  1.00  0.00
