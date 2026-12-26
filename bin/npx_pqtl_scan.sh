#!/usr/bin/env bash
#
# Second step of regenie: tests every variant with a part of the proteins, one chromosome after the other.
# A scan of all proteins and all variants does not fit on a normal disk. So only these rows are kept:
#   variants near the gene of the protein (cis), and variants with P below 1e-4
# The test statistics of all variants are counted in classes, for the inflation and the QQ plot.
#
# npx_pqtl_scan.sh genotypes phenotypes covariates predictions proteins first last window cpus prefix
#
set -euo pipefail
genotypes=$1 phenotypes=$2 covariates=$3 predictions=$4 proteins=$5 first=$6 last=$7 window=$8 cpus=$9 prefix=${10}

names=$(head -n 1 "$phenotypes" | tr '\t' '\n' | tail -n +3 | sed -n "${first},${last}p" | paste -sd, -)
kept=${prefix}_${first}_kept.tsv
counts=${prefix}_${first}_counts.tsv
printf 'phenotype\tchromosome\tposition\tid\tother_allele\teffect_allele\tfrequency\tn\tbeta\tse\tlog10p\tcis\n' > "$kept"
printf 'phenotype\tclass\tvariants\n' > "$counts"
for chromosome in $(grep -v '^#' "${genotypes}.pvar" | cut -f 1 | uniq); do
    regenie --step 2 --qt --pgen "$genotypes" --phenoFile "$phenotypes" --covarFile "$covariates" --pred "$predictions" \
        --phenoColList "$names" --chr "$chromosome" --bsize 400 --minMAC 20 --threads "$cpus" --out scan > scan.txt || { cat scan.txt >&2; exit 1; }
    for file in scan_*.regenie; do
        name=${file#scan_}
        name=${name%.regenie}
        awk -v name="$name" -v window="$window" -v kept="$kept" -v counts="$counts.part" '
            BEGIN { FS = OFS = "\t" }
            # Place of the gene, from the table of proteins
            FNR == NR { if (FNR == 1) { for (i = 1; i <= NF; i++) at[$i] = i } else if ($at["phenotype"] == name) { chr = $at["chromosome"]; from = $at["start"]; to = $at["end"] } next }
            FNR == 1 { FS = " "; $0 = $0; for (i = 1; i <= NF; i++) col[$i] = i; next }
            { p = $col["LOG10P"] }
            p == "NA" { next }
            {
                x = $col["CHISQ"]; class = x >= 10 ? 1000 : int(x * 100); seen[class]++
                cis = (from != "" && $col["CHROM"] == chr && $col["GENPOS"] >= from - window && $col["GENPOS"] <= to + window) ? "yes" : "no"
                if (cis == "yes" || p >= 4) print name, $col["CHROM"], $col["GENPOS"], $col["ID"], $col["ALLELE0"], $col["ALLELE1"], $col["A1FREQ"], $col["N"], $col["BETA"], $col["SE"], p, cis >> kept
            }
            END { for (class in seen) print name, class, seen[class] >> counts }
        ' "$proteins" "$file"
        rm "$file"
    done
done
awk 'BEGIN { FS = OFS = "\t" } { sum[$1 OFS $2] += $3 } END { for (key in sum) print key, sum[key] }' "$counts.part" | LC_ALL=C sort -k 1,1 -k 2,2n >> "$counts"
rm "$counts.part"
gzip -n "$kept"
