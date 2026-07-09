#!/bin/bash -l
# Initialize conda
source $HOME/miniconda/etc/profile.d/conda.sh
conda activate

# Initialize modules and load software
source /etc/profile.d/modules.sh 2>/dev/null || true
module load amber24
source /usr/local/amber24/amber.sh

# NOTE: Do NOT source mglenv.sh here -- it breaks python3.
# The pipeline uses subshell with mglenv.sh for MGLTools calls only.

bash ./full_pipeline_gpu_opt1_vina.sh \
  -i /data/HomologyModeling_Project2/docking/vina_X/ligands/docking_rigid/0.8 \
  -p ./ligand_parameters/AP5 \
  -r ref.pdb \
  -l AP5 \
  -c -5 \
  --vina-bin $HOME/autodock_vina_1_1_2_linux_x86/bin/vina \
  --bs-residues "" \
  --start 0 \
  --end 129
