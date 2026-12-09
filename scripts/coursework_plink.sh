#!/usr/bin/env bash
# Run only with authorized, extracted TP_DATA_PROG input. All PLINK output is private.
set -euo pipefail
input=$(realpath "${1:?extracted coursework directory}")
out=$(realpath -m "${2:?private output directory}")
mkdir -p "$out"
plink_bin=${PLINK_BIN:-plink}
p() { "$plink_bin" --threads 1 --memory 1024 "$@"; }
p --file "$input/GWA" --make-bed --out "$out/raw"
p --bfile "$out/raw" --mind 0.05 --make-bed --out "$out/individual"
p --bfile "$out/individual" --geno 0.05 --make-bed --out "$out/callrate"
p --bfile "$out/callrate" --maf 0.05 --make-bed --out "$out/maf"
p --bfile "$out/maf" --hwe 0.05 --hardy --make-bed --out "$out/qc"
p --bfile "$out/qc" --missing --freq counts --out "$out/frequency"
# Marker-count windows over instructional file order give a sensitivity PCA.
# They do not model physical LD and are not the historical 2-kb pruning recipe.
p --bfile "$out/qc" --indep-pairwise 50 5 0.2 --out "$out/prune"
p --bfile "$out/qc" --extract "$out/prune.prune.in" --pca 20 --out "$out/pca"
p --bfile "$out/qc" --assoc --adjust --ci 0.95 --out "$out/allelic"
p --bfile "$out/qc" --covar "$input/covpca.txt" --covar-name PC1 --logistic hide-covar --adjust --ci 0.95 --out "$out/logistic"
p --file "$input/famtdt" --tdt --ci 0.95 --out "$out/family"
# Offset the control/case indicator so PLINK treats it as quantitative for OLS.
# The offset changes only the intercept. Restrict to fully called variants.
awk 'NR > 1 && $3 == 0 {print $2}' "$out/frequency.lmiss" > "$out/complete.ids"
awk '{print $1, $2, $6 + 9}' "$out/qc.fam" > "$out/status.quant"
p --bfile "$out/qc" --extract "$out/complete.ids" --pheno "$out/status.quant" --covar "$input/covpca.txt" --covar-name PC1 --linear hide-covar --out "$out/linear"
p --bfile "$out/qc" --recode A --out "$out/dosage"
