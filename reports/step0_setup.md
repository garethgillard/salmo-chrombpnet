# Step 0: Orion setup (2026-11-21)

## Summary

| Check | Result |
|---|---|
| GPU partition | `GPU`: 4 nodes `gn-[0-3]`, 3 × Quadro RTX 8000 (48 GB, Turing, compute capability 7.5) each, 12 GPUs in all |
| GPU test job | queued (job 1533769): every GPU busy; see below |
| Storage | project folder 2.83 of 5 TB used, scratch 3.95 of 10 TB used (group `elixir`); both writable |
| Apptainer | 1.5.4 (`/usr/bin/apptainer`; `singularity` is the same program) |
| ChromBPNet image | pinned by digest and pulled: ChromBPNet 1.0.1, TensorFlow 2.8.0 (CUDA 11.2, cuDNN 8.1), Python 3.9 |
| TensorFlow on the GPU | queued (job 1533771): waits for the pull and then a GPU |
| Network | login and compute nodes reach GitHub (HTTPS and ssh.github.com:443), Docker Hub, salmobase.org, Ensembl and EBI FTP; port 22 to github.com is blocked |
| Git | clone and push over SSH on port 443 with a deploy key (write access) |

## GPUs

`sinfo` and `scontrol show partition`:

| Partition | Nodes | Per node | Time limit |
|---|---|---|---|
| `orion` (default) | cn-[31-35,37] | CPU only; 2,304 CPUs and about 9 TB RAM in all | none |
| `GPU` | gn-[0-3] | 32 CPUs, about 250 GB RAM (`RealMemory=257000`), `gpu:rtx_8000:3`; kernel el9_8 | none |
| `OOD` | cn-36 | CPU only (Open OnDemand) | none |
| `overflow` | cn-36 | CPU only, at most 20 CPUs per job | 4 days |

- GPU billing weight is 24 CPUs per GPU (`TRESBillingWeights=cpu=1.0,gres/gpu=24.0`).
- The RTX 8000 is a Turing GPU (sm_75). TensorFlow 2.8 with CUDA 11.2 supports it, so no newer build is needed.
- **The GPUs are busy.** When I submitted, every GPU was taken or sat on a node whose CPUs were all booked:
  - gn-0 and gn-2 each run one job that books 1 GPU but all 32 CPUs, so their other 2 GPUs can't be used;
  - gn-1 and gn-3 run one job on all 6 of their GPUs.

  None of these jobs has a time limit, and they have run for 2 hours to 2 days, so SLURM can't estimate a start time
  (it shows 2027-11-19). This matters for the full run (27 conditions × 5 folds). Options: ask the Orion admins or the
  users for fewer CPUs per GPU job, or run some training on Sigma2 (NRIS).

The GPU test (`scripts/00_gpu_test.sbatch`: `nvidia-smi`, GPU type, driver and CUDA version, folders and network
from a GPU node) is still queued, so the driver and CUDA versions are not known yet.

## Storage

`/mnt/orion/scripts/myquota -g elixir` and `-u gagi`, `df -h`:

| Folder | Quota (group elixir) | Used | Free under quota | File system free |
|---|---|---|---|---|
| `/mnt/project/ELIXIR/salmo-chrombp/` (results) | 5 TB (hard limit 6 TB) | 2.83 TB | 2.17 TB | 95 TB of 610 TB |
| `/mnt/ScratchProjects/ELIXIR/salmo-chrombp/` (scratch) | 10 TB (hard limit 11 TB) | 3.95 TB | 6.05 TB | 95 TB of 200 TB |
| home (`~/git/salmo-chrombpnet`) | 200 GB (user) | 164 GB | 36 GB | 27 TB of 90 TB |

- Both folders were new; I made them (owner gagi, group elixir, setgid) and wrote and removed a test file in each.
- Subfolders:
  - results: `containers/`, `bams/`, `genome/`, `qc/`, `logs/` (SLURM logs and `jobs.tsv`, a list of every job
    submitted with `scripts/submit.sh`);
  - scratch: `tmp/` (`TMPDIR`, one folder per job), `work/`, `apptainer/cache` (`APPTAINER_CACHEDIR`),
    `apptainer/tmp` (`APPTAINER_TMPDIR`).
- Expected use: the merged BAMs are about 0.2 TB. Models and score tables should fit in the 2.17 TB left under the
  project quota; recheck before step 5.
- The AQUA-FAANG group's own project quota is nearly full with the fSalSal1 remap, but this project uses the ELIXIR
  group's quota, so it doesn't compete.

## Software

| Tool | Available |
|---|---|
| Apptainer | 1.5.4 (system); module `singularity/rpm` |
| conda, mamba | conda 22.9.0 and mamba 0.27.0 (Miniconda3/4.9.2 in G's PATH); modules `Miniconda3/4.4.10` to `25.7.0-2`, `Miniforge3/25.3.0-3` |
| samtools | modules `SAMtools/1.10`, `1.11`, `1.18-GCC-12.3.0` (used: 1.18, set in `config.yaml`) |
| bedtools | modules `BEDTools/2.27.1`, `2.29.2`, `2.30.0` |
| CUDA, cuDNN | modules `CUDA/10.1` to `12.1.1`, `cuDNN/8.0.4.30-CUDA-11.1.1` (not needed: the image has its own) |

Apptainer binds `/mnt/project`, `/mnt/ScratchProjects`, `/mnt/users`, `/net` and others into every container
(`/etc/apptainer/apptainer.conf`).

**Watch out:** G's home has Python packages in `~/.local/lib/python3.9/site-packages` (881 MB: numpy, pandas,
pyarrow, pyfaidx, pyBigWig, pysam, protobuf, scipy, …) and `~/.local/lib/python3.8` (5 GB: numpy, torch, nvidia
libraries). The image's Python is 3.9 and the home folder is bound into containers, so the 3.9 ones are imported ahead
of the image's own. Tested: a bare `apptainer exec` loads numpy 1.23.5 and pandas 1.5.2 from `~/.local`; through
`in_image` (`--cleanenv`, `PYTHONNOUSERSITE=1`) the image's numpy 1.23.4 and pandas 2.3.3 load. Always use
`in_image` from `scripts/lib.sh`, never a bare `apptainer exec`.

## ChromBPNet image

- Docker Hub `kundajelab/chrombpnet` tags: `latest` (updated 2026-05-13, the only tag after 2023), `chrombpnet_with_bigwig`
  (2023-03-24), `dev_v1.3` (2022-12-20) and older dev tags.
- Pinned: `kundajelab/chrombpnet@sha256:6f41e0f59fc025285645e2cbfd1bb6347431b4e0ab6088804d11843cd6aed169` (`latest`
  on 2026-11-21, 5.37 GB compressed, amd64), in `config.yaml`.
- GitHub `kundajelab/chrombpnet`: the latest release is v1.0.1 (2025-07-11); master's last commits (2026-05-13) only
  change the README, the same day the `latest` image was pushed. variant-scorer's master is at `0e1e341` (2025-07-29);
  pin it when step 5 starts.

The pull (`scripts/00_pull_image.sbatch`, job 1533770) took 48 min on cn-37. Most of it was Apptainer unpacking the
layers onto NFS scratch (about 21 GB read and written). Result: `<results>/containers/chrombpnet_6f41e0f59fc0.sif`,
4,880,375,808 bytes, sha256 `abd9fad4247dad27403f71c262ed0e50318c1389309d0bf45e54bc0ae2295366`. Record:
`chrombpnet_6f41e0f59fc0.info.txt` next to it. Inside:

| Software | Version |
|---|---|
| base | Ubuntu 20.04.4 (NVIDIA CUDA base), Python 3.9.23 (`/opt/conda`) |
| chrombpnet | 1.0.1 |
| tensorflow, keras | 2.8.0, built with CUDA 11.2 and cuDNN 8 (`libcudnn.so.8.1.0` in the image) |
| numpy, pandas, h5py | 1.23.4, 2.3.3, 3.14.0 |
| pyfaidx, pyBigWig | 0.6.1, 0.3.25 |
| modisco-lite, MEME (tomtom) | 2.0.7, 4.11.2 |
| samtools, bedtools, bedGraphToBigWig | 1.23.1, 2.31.1, present |
| MACS2 | **not in the image** |

TensorFlow imports and computes on the CPU. Whether it sees the GPU is job 1533771, still waiting for a GPU.
pandas 2.3.3 is newer than ChromBPNet was written for; watch for pandas errors in the first runs.

## Network

`scripts/00_network_check.sh`, run on the login node and as job 1533768 on cn-37 (same results):

| Address | Login node | Compute node |
|---|---|---|
| https://github.com, api.github.com | yes | yes |
| ssh.github.com port 443 | yes | yes |
| github.com port 22 | **blocked** | **blocked** |
| Docker Hub (registry-1.docker.io, hub.docker.com) | yes | yes |
| salmobase.org | yes | yes |
| ftp.ensembl.org, ftp.ebi.ac.uk (HTTPS) | yes | yes |

The GPU test job also runs the network check from a GPU node; it is still queued.

## Git

- HTTPS asked for credentials, so the repository uses SSH: a new key `~/.ssh/id_ed25519_salmo-chrombpnet` (no
  passphrase, so jobs can use it), added by G as a deploy key with write access.
- Port 22 is blocked, so `~/.ssh/config` sends `github.com` to `ssh.github.com` port 443 with that key
  (`IdentitiesOnly yes`); the old config is backed up as `~/.ssh/config.bak-20261121`. GitHub's host keys were checked
  against its published fingerprints.
- `ssh -T git@github.com` says "Hi garethgillard/salmo-chrombpnet!". `git push --dry-run` and the step 0 push work.
- A deploy key opens only this repository. Other GitHub repositories need their own key and a host alias in
  `~/.ssh/config`.

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1533768 | `00_network_check.sh` (cn-37) | completed in 23 s |
| 1533769 | `00_gpu_test.sbatch` | queued: no GPU free |
| 1533770 | `00_pull_image.sbatch` (cn-37) | completed in 48 min |
| 1533771 | `00_tf_gpu_check.sbatch` (after 1533770) | queued |
