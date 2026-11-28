hard_S4_s16003 (iw_intpsi; in the report: nested, S = 4, seed 16003): topology_compare_walks_dropped.png (make_compare_plots.py --baseline-variant walks_dropped)

One genome axis; truth species, RCK MC strict species (haplotypes after the scorer's one A/B swap per phase block), CoRAL strict cycles (coral:walks_dropped: cycles only, linear walks dropped before scoring; decomposition-only). -> = the table scorer's pairing (score_nolinear/aa_eval/aa_species_metrics.tsv for CoRAL). An empty answer is drawn as an empty panel.

drawn: RCK MC 5 species, pairs {'ec4': 'ecdna1', 'ec3': 'ecdna2', 'ec1': 'ecdna3', 'ec2': 'ecdna4'}; CoRAL 0 cycles, pairs none

scores (../bench_IW/bench_iw_intpsi_table.tsv; phased = within phase blocks, RCK MC only):
                  method  n_truth  n_strict  n_missed  n_false  blind_exact_cycles  phased_exact_cycles  blind_jseg_best_mean  blind_jadj_best_mean  cn_recall  cn_precision  proportion_tv
                  RCK MC  4.00  5.00  0.00  1.00  2.00  2.00  0.76  0.66  0.71  0.99  0.12
                   CoRAL  4.00  0.00  4.00  0.00  -  -  -  -  0.00  -  0.50
