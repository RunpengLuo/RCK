simple_S2_s12003 (iw_intpsi; in the report: discrete, S = 2, seed 12003): topology_compare_walks_dropped.png (make_compare_plots.py --baseline-variant walks_dropped)

One genome axis; truth species, RCK MC strict species (haplotypes after the scorer's one A/B swap per phase block), CoRAL strict cycles (coral:walks_dropped: cycles only, linear walks dropped before scoring; decomposition-only). -> = the table scorer's pairing (score_nolinear/aa_eval/aa_species_metrics.tsv for CoRAL). An empty answer is drawn as an empty panel.

drawn: RCK MC 2 species, pairs {'ec2': 'ecdna1', 'ec1': 'ecdna2'}; CoRAL 2 cycles, pairs {'cycle2': 'ecdna1', 'cycle1': 'ecdna2'}

scores (../bench_IW/bench_iw_intpsi_table.tsv; phased = within phase blocks, RCK MC only):
                  method  n_truth  n_strict  n_missed  n_false  blind_exact_cycles  phased_exact_cycles  blind_jseg_best_mean  blind_jadj_best_mean  cn_recall  cn_precision  proportion_tv
                  RCK MC  2.00  2.00  0.00  0.00  2.00  2.00  1.00  1.00  1.00  1.00  0.00
                   CoRAL  2.00  2.00  0.00  0.00  2.00  -  1.00  1.00  0.78  1.00  0.05
