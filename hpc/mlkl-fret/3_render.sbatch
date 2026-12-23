#!/usr/bin/env bash
#SBATCH --job-name=mlkl-fret-render
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --array=1-21%8
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --mail-type=END,FAIL
#SBATCH --error=logs/%x-%A_%a.err
#SBATCH --output=logs/%x-%A_%a.out

# The whole mlkl-fret film: full-quality frames, then their labels, then the MP4, WebM and posters in delivery/mlkl-fret/.
# 21 tasks of 40 frames cover its 840, on at most 8 GPUs at once (%8). The steps are in hpc/render.sh.
# Submit from the repo root:
#   sbatch hpc/mlkl-fret/3_render.sbatch                      the whole film
#   sbatch --array=7 hpc/mlkl-fret/3_render.sbatch            task 7 again
#   TAKE=take-90 FRAMES=660-662 sbatch --array=1 hpc/mlkl-fret/3_render.sbatch
#                                   a few frames, as a test: no films made
SHOT=mlkl-fret
source "$SLURM_SUBMIT_DIR/hpc/render.sh"
