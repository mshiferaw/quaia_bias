#!/bin/bash
#SBATCH --partition=kipac,hns,normal
#SBATCH --job-name=pool_ndim3_zmin3.0zmax4.6_Lmax-27.0_thetamin-2.8_N45
#SBATCH --output=logs/%x.out
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=360GB
#SBATCH --time=48:00:00

echo -e "Starting batch job\n"
source /home/users/mahlet/miniconda3/etc/profile.d/conda.sh
cd /oak/stanford/orgs/kipac/users/mahlet/quaia_bias/scripts
conda activate pyccl-env

# python -u sample.py 3 3.0 4.6 -27.0 --plot --log_thetamin -2.8
# python -u sampler.py 3 3.0 4.6 -27.0 --plot --dlogz 0.001 --nlive 1500 --log_thetamin -2.8 --overwrite
python -u sampler.py 3 3.0 4.6 -27.0 --plot --dlogz 0.001 --nlive 1500 --log_thetamin -2.8 45
# python -u sampler.py 3 3.0 4.6 -27.0 --plot --dlogz 0.001 --nlive 1500 --log_thetamin -2.8 --diag --overwrite

