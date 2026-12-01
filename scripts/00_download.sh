#!/usr/bin/env bash
# Download external public screening, clinical, and nomenclature datasets:
# DepMap 24Q4 Public (figshare 27993248), DEMETER2 v6 (figshare 6025238), TCGA-HNSC, Chai et al. 2020, and HGNC.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
D="$ROOT/data/depmap"
R="$ROOT/data/demeter2"
mkdir -p "$D" "$R" "$ROOT/data/ref" "$ROOT/data/tcga" "$ROOT/data/chai2020"

fetch() {
  local out="$3/$2"
  if [ -s "$out" ]; then return; fi
  for i in 1 2 3 4; do
    curl -sSL -m 3000 -o "$out.part" "https://ndownloader.figshare.com/files/$1" && mv "$out.part" "$out" && break
    sleep $((i * 5))
  done
}

fetch 51065297 Model.csv "$D"
fetch 51064667 CRISPRGeneEffect.csv "$D"
fetch 51064631 CRISPRGeneDependency.csv "$D"
fetch 51065804 ScreenGeneEffect.csv "$D"
fetch 51065828 ScreenSequenceMap.csv "$D"
fetch 51064916 CRISPRInferredCommonEssentials.csv "$D"
fetch 51063560 AchillesCommonEssentialControls.csv "$D"
fetch 51063566 AchillesNonessentialControls.csv "$D"
fetch 51065489 OmicsExpressionProteinCodingGenesTPMLogp1.csv "$D"

fetch 13515395 D2_combined_gene_dep_scores.csv "$R"
fetch 11489669 D2_Achilles_gene_dep_scores.csv "$R"
fetch 11489693 D2_DRIVE_gene_dep_scores.csv "$R"
fetch 11489672 D2_Achilles_hp_data.csv "$R"
fetch 11489696 D2_DRIVE_hp_data.csv "$R"
fetch 13096127 D2_Achilles_seed_dep_scores.csv "$R"
fetch 13096121 D2_DRIVE_seed_dep_scores.csv "$R"
fetch 11489723 shRNA-mapping.csv "$R"
fetch 11489708 Hart-neg-controls.csv "$R"
fetch 11489711 Hart-pos-controls.csv "$R"
fetch 11489660 achilles-98k-repcollapsed-lfc.csv "$R"
fetch 11489699 drive-bgpd-lfc-mat.csv "$R"
fetch 11489702 drive-poola-lfc-mat.csv "$R"
fetch 11489705 drive-poolb-lfc-mat.csv "$R"

[ -s "$ROOT/data/ref/hgnc_complete_set.txt" ] || curl -sSL -o "$ROOT/data/ref/hgnc_complete_set.txt" \
  https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
[ -s "$ROOT/data/tcga/HiSeqV2.gz" ] || curl -sSL -o "$ROOT/data/tcga/HiSeqV2.gz" \
  https://tcga.xenahubs.net/download/TCGA.HNSC.sampleMap/HiSeqV2.gz
[ -s "$ROOT/data/tcga/survival.txt" ] || curl -sSL -o "$ROOT/data/tcga/survival.txt" \
  https://tcga.xenahubs.net/download/survival/HNSC_survival.txt
for i in 2 5; do
  [ -s "$ROOT/data/chai2020/supp${i}.xlsx" ] || curl -sSL -o "$ROOT/data/chai2020/supp${i}.xlsx" \
    "https://cdn.elifesciences.org/articles/57761/elife-57761-supp${i}-v2.xlsx"
done
