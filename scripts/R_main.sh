#!/bin/zsh
# Runs R1-R5 and R8 one after another (repo root): zsh scripts/R_main.sh ; logs/R*.log, summary in logs/R_main.log
mkdir -p logs
for r in R2_S7_first_stage_bootstrap R3_lambda0_x1 R1_elsoc_no_ideology R8_gate_leak R5_mean_degree R4_noise_x1; do
  s=$(date +%s); Rscript scripts/$r.R > logs/$r.log 2>&1; c=$?; e=$(date +%s)
  echo "$r exit $c  $(( (e - s) / 60 ))m$(( (e - s) % 60 ))s" | tee -a logs/R_main.log
done
