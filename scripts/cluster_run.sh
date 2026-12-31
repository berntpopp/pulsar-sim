#!/usr/bin/env bash
# Run a command for this checkout on a remote SLURM cluster instead of the local workstation.
#
#   PULSAR_SIM_CLUSTER_HOST=<ssh-host> scripts/cluster_run.sh [--cpus N] [--mem 32G] [--time 2:00:00] -- <command...>
#   PULSAR_SIM_CLUSTER_HOST=<ssh-host> scripts/cluster_run.sh -- ./scripts/check.sh
#   PULSAR_SIM_CLUSTER_HOST=<ssh-host> scripts/cluster_run.sh --cpus 32 --mem 64G -- cargo run --release -- cohort ...
#
# Syncs the working tree (no target/, data/, results/raw/) to ~/work/<repo>-<branch> and runs the
# command there with `srun`, streaming output back. Requires an SSH host alias in ~/.ssh/config.
set -euo pipefail
cd "$(dirname "$0")/.."
CPUS=16 MEM=32G TIME=2:00:00
while [[ $# -gt 0 && $1 != -- ]]; do
  case $1 in
    --cpus) CPUS=$2; shift 2 ;;
    --mem) MEM=$2; shift 2 ;;
    --time) TIME=$2; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[[ ${1:-} == -- ]] || { echo "usage: cluster_run.sh [opts] -- <command>" >&2; exit 2; }
shift
HOST=${PULSAR_SIM_CLUSTER_HOST:?set PULSAR_SIM_CLUSTER_HOST to your SLURM SSH host}
REMOTE="work/$(basename "$PWD")-$(git rev-parse --abbrev-ref HEAD | tr / -)"
ssh -o ConnectTimeout=15 "$HOST" true || { echo "cluster unreachable" >&2; exit 3; }
rsync -az --delete --exclude target/ --exclude data/ --exclude results/raw/ --exclude .git/ ./ "$HOST:$REMOTE/"
# shellcheck disable=SC2029 # the command is intentionally expanded locally and run remotely
ssh "$HOST" "export PATH=\$HOME/.cargo/bin:\$PATH; cd $REMOTE && CARGO_BUILD_JOBS=$CPUS srun --immediate=600 -p short -c $CPUS --mem=$MEM -t $TIME $(printf '%q ' "$@")"
