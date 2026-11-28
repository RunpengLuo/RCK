#!/bin/bash
#SBATCH --job-name=iwa-topo-wd
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#
# IW report supplementary topology figures (S4-S15) with CoRAL on its cycles only (2026-11-28):
# make_compare_plots.py --baseline-variant walks_dropped --topology-case, one case per array task, no Gurobi.
# Writes topology_compare_walks_dropped.png + _README.txt next to each topology_compare.png (nothing overwritten).
# Submit from this folder:
#   sbatch --array=0-11 --output=/n/fs/yubi-iw/runs/bench_IW_allelic/logs/slurm/%x_%A_%a.out topology_walks_dropped.sbatch
set -euo pipefail
export PATH=/n/fs/yubi-iw/conda/envs/gurobi-env/bin:$PATH
cd "$SLURM_SUBMIT_DIR"
JOBS=(
  "iw_intpsi simple_S1_s11001 topology_plots/1_simple_S1_s11001"
  "iw_intpsi hard_S1_s14003 topology_plots/2_hard_S1_s14003"
  "iw_intpsi simple_S2_s12003 topology_plots/3_simple_S2_s12003"
  "iw_intpsi simple_S4_s13001 topology_plots/4_simple_S4_s13001"
  "iw_intpsi hard_S4_s16003 topology_plots/8_hard_S4_s16003"
  "iw_allelic sib_opp_mirror_s17004 topology_plots/compare/2_sib_opp_mirror_s17004"
  "iw_allelic sib_mixed_mirror_s19012 topology_plots/compare/3_sib_mixed_mirror_s19012"
  "iw_allelic sib_opp_shared_s18006 topology_plots/compare/4_sib_opp_shared_s18006"
  "iw_intpsi hard_S4_s16005 topology_plots/compare/5_hard_S4_s16005"
  "iw_intpsi hard_S4_s16002 topology_plots/compare/6_hard_S4_s16002"
  "iw_intpsi hard_S4_s16006 topology_plots/compare/7_hard_S4_s16006"
  "iw_intpsi hard_S2_s15003 topology_plots/compare/8_hard_S2_s15003"
)
echo "== ${JOBS[$SLURM_ARRAY_TASK_ID]} on $(hostname)"
python make_compare_plots.py --baseline-variant walks_dropped --topology-case ${JOBS[$SLURM_ARRAY_TASK_ID]}
