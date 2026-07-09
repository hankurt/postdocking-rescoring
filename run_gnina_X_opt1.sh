#!/bin/bash -l
# Initialize conda
source $HOME/miniconda/etc/profile.d/conda.sh
conda activate

# Initialize modules and load software
source /etc/profile.d/modules.sh 2>/dev/null || true
module load amber24
module load gnina
source /usr/local/amber24/amber.sh

# NOTE: Do NOT source mglenv.sh here -- it breaks python3.
# The pipeline uses subshell with mglenv.sh for MGLTools calls only.

bash ./full_pipeline_gpu_opt1_gnina.sh \
  -i /data/HomologyModeling_Project2/docking/gnina_X/gnina_results/complexes \
  -p ./ligand_parameters/AP5 \
  -r ref.pdb \
  -l UNL \
  -c -5 \
  --bs-residues "" \
  --start 0 \
  --end 129
