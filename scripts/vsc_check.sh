#!/bin/bash -l
# Run on a VSC login node:  bash scripts/vsc_check.sh | tee logs/vsc_check.txt
# Prints what is needed to fill config/vsc.env:
#   CLUSTER        = the cluster on which `scontrol show reservation` finds the course reservation
#   CPU_PARTITION  = "PartitionName=" in the CPU reservation (or a batch partition of CLUSTER)
#   GPU_PARTITION  = "PartitionName=" in the GPU reservation (or a gpu partition of CLUSTER)
# and whether compute-free downloads are possible from the login node.
set -uo pipefail   # no -e: a missing reservation or command must not stop the report

echo "== date/host"; date -Is; hostname

echo; echo "== clusters and partitions (sinfo -M all -s)"
sinfo -M all -s 2>&1

echo; echo "== course reservations"
clusters=$(sacctmgr -n -P show cluster format=cluster 2>/dev/null)
[[ -z "$clusters" ]] && clusters="genius wice"   # KU Leuven Tier-2 clusters as fallback list
for c in $clusters; do
  for r in course_I0U29a_4 course_I0U29a_4_gpu; do
    out=$(scontrol -M "$c" show reservation "$r" 2>&1)
    if grep -q "ReservationName=$r" <<<"$out"; then
      echo "-- FOUND $r on cluster $c"; echo "$out"
    else
      echo "-- $r not on cluster $c"
    fi
  done
done

echo; echo "== account"
sacctmgr -n -P show assoc user="$USER" format=cluster,account,partition 2>&1 | grep -i comparativegenomics || echo "lp_edu_comparativegenomics not listed in sacctmgr (may still be valid)"

echo; echo "== storage quota"
if command -v myquota >/dev/null; then myquota; else df -h "$VSC_DATA" "$VSC_SCRATCH" 2>&1; du -sh "$VSC_DATA" 2>/dev/null; fi

echo; echo "== outbound HTTPS from this node"
curl -sS -o /dev/null -w "hub.txt HTTP %{http_code} in %{time_total}s\n" --max-time 20 \
  https://ucsctracks.aertslab.org/papers/wouters_human_melanoma/hub.txt || echo "no outbound HTTPS"

echo; echo "== outbound HTTPS from a compute node (short job, 2 min max)"
echo "Run separately if you want to know (it queues a job):"
echo "  srun -A lp_edu_comparativegenomics -M <CLUSTER> -p <CPU_PARTITION> -t 2 -n 1 curl -sI https://hgdownload.soe.ucsc.edu | head -1"
