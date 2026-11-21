#!/bin/bash
#SBATCH --job-name=net_check
#SBATCH --partition=orion
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
# Step 0: which outside services this node can reach. Runs on the login node (bash) or as a job.
set -uo pipefail
echo "host: $(hostname)  job: ${SLURM_JOB_ID:-none}  $(date '+%F %T')"

check_url() {  # HTTP code 000 means no connection
  printf '%-58s ' "$1"
  curl -sS -o /dev/null -m 20 -w '%{http_code} %{time_total}s\n' "$1" 2>&1 | tail -1
}
check_tcp() {
  printf '%-58s ' "tcp $1:$2"
  if timeout 10 bash -c "</dev/tcp/$1/$2" 2>/dev/null; then echo open; else echo "blocked or timeout"; fi
}

check_url https://github.com
check_url https://api.github.com/repos/kundajelab/chrombpnet
check_tcp ssh.github.com 443
check_tcp github.com 22
check_url https://registry-1.docker.io/v2/          # 401 = reachable (needs a token)
check_url https://hub.docker.com/v2/repositories/kundajelab/chrombpnet/
check_url https://salmobase.org/datafiles/datasets/Aqua-Faang/README.html
check_url https://ftp.ensembl.org/pub/
check_url https://ftp.ebi.ac.uk/pub/
