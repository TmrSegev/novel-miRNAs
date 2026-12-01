#!/bin/bash
#SBATCH --partition main
#SBATCH --time 0-02:00:00
#SBATCH --job-name phase12_Macrosperma
#SBATCH --output phase12_Macrosperma-%J.out
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2

echo `date`
echo -e "\nSLURM_JOBID:\t\t" $SLURM_JOBID
module load anaconda
source activate /home/stome/.conda/envs/my_env

REPO=/groups/vaksler_group/Isana_Tzah/novel-miRNAs
source "$REPO/env/load_pipeline_env.sh" Macrosperma new_genome
cd "$BASE/Ziv_Features"
python "$REPO/oscar_phase12.py" -s "$SPECIES" $VARIANT
ls -lh "$PHASE12_XLSX"
echo finished.
