#!/bin/bash
#Runs Rockstar on RAMSES2 outputs on one node (see scripts/ramses2.cfg).
#Submit from the run folder that holds ramses2.cfg and snapnames.txt:
#  sbatch /path/to/rockstar/scripts/ramses2.sbatch
#Set --cpus-per-task to FORK_PROCESSORS_PER_MACHINE.  Rockstar needs at most
#about 60 bytes per particle in total (~8 GB for 512^3).
#SBATCH -J rockstar-ramses2
#SBATCH -o rockstar-%j.log
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -t 04:00:00

set -euo pipefail
exe=${ROCKSTAR_BIN:-/path/to/rockstar}
cfg=${ROCKSTAR_CFG:-ramses2.cfg}
outbase=$(sed -n 's/^ *OUTBASE *= *"\{0,1\}\([^"#]*\)"\{0,1\}.*/\1/p' "$cfg" | tail -n 1)
outbase=${outbase:-.}

mkdir -p "$outbase"
rm -f "$outbase/auto-rockstar.cfg"
"$exe" -c "$cfg" > "$outbase/server.out" 2>&1 &
server=$!
while [ ! -e "$outbase/auto-rockstar.cfg" ]; do
    kill -0 $server 2>/dev/null || { echo "Rockstar server exited early; see $outbase/server.out"; exit 1; }
    sleep 1
done
"$exe" -c "$outbase/auto-rockstar.cfg" > "$outbase/clients.out" 2>&1
wait $server
