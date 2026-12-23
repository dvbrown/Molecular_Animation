#!/usr/bin/env bash
#SBATCH --job-name=molanim-render
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --array=1-22%8
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --mail-type=END,FAIL
#SBATCH --error=logs/%x-%A_%a.err
#SBATCH --output=logs/%x-%A_%a.out

# The whole atom film: full-quality frames, then their labels, then the MP4, WebM and posters in delivery/atom/.
# 22 tasks of 40 frames cover its 852, on at most 8 GPUs at once (%8). The steps are in hpc/render.sh.
# Submit from the repo root:
#   sbatch hpc/atom/3_render.sbatch                      the whole film
#   sbatch --array=7 hpc/atom/3_render.sbatch            task 7 again
#   TAKE=take-90 FRAMES=700-702 sbatch --array=1 hpc/atom/3_render.sbatch
#                                   a few frames, as a test: no films made
SHOT=atom
source "$SLURM_SUBMIT_DIR/hpc/render.sh"
