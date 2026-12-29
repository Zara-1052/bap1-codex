# Rscript verification/contacts/check_35d2.R
# Capture all masks and directions inside an isolated gather() copy
# before it collapses each comparison to chromosome means. The input
# measurements were independently checked in check_35d1.R. The original
# arrays here are the comparison targets, never inputs to 35d2.
source("verification/contacts/rebuilt_references.R")
restored <- reference_directory(35)
source("verification/contacts/axis_comparison.R")
source("35_partners/partner_choice.R")
path <- "../investigations/contacts/code/partner_choice.py"
lines <- readLines(path)
cat(path,digest::digest(path,file = TRUE,algo = "sha256"),"\n")
snippet <- lines[grep("^def gather[(]",lines):(grep("^def main[(]",lines) - 1L)]
begin <- grep("^    def measure[(]",snippet)
end <- grep("^    for name in LABELS",snippet)
# Do not recalculate the same geometry for each outcome. Instead of
# recording wins, capture the complete accepted row masks and choices.
snippet <- c(snippet[1:begin],
      "        captured[label]=(m,prefer>other)",
      "    captured={}",
      "    for name in ['fraction']:",snippet[(end+1L):(length(snippet))])
snippet <- sub("    return out","    return center,distance,plus,captured",snippet,fixed = TRUE)
stopifnot(!any(grepl("open[(]|to_csv|to_parquet|save[(]|tsv[(]|subprocess",snippet)))
script <- c("from pathlib import Path","import numpy as np,pandas as pd",
    "SAMPLES=[f'{group}_M{j}' for group in ('ctrl','mut') for j in range(1,4)]",
    "BANDS={'100_200':(4,8),'225_500':(9,20),'525_1000':(21,40),'1025_2000':(41,80)}",
    "EP='P13_change'; PC='adult_change'; UK='adult_ub_response'",
    "BOUNDARIES=Path('/data2/codex/repos/mariner_hi-c/tads/results/early/consensus/consensus_control.tsv')",
    "def file25(age,scheme,c):",
    paste0("    return Path(",encodeString(restored,quote='"'),")/'band25'/f'{age}_{scheme}_{c}.npz'"),snippet)
reticulate::py_run_string(paste(script,collapse = "\n"))
py <- reticulate::import_main(convert = FALSE)
d <- readRDS("35_partners/tables/responses.rds")
selected <- strsplit(Sys.getenv("CHOICE_PANELS",paste(panels$tag,collapse = ",")),",",fixed = TRUE)[[1]]
comparisons <- list()
for (name in selected) {
    spec <- panels[tag == name]
    for (ch in chromosomes) {
        raw <- d[chrom == ch]
        old <- py$gather(ch,reticulate::r_to_py(as.data.frame(raw)),spec$age,spec$method,spec$group)
        current <- readRDS(choice_path(name,ch))
        links <- current$links
        indices <- array_from_file(old[[0L]])
        distance <- array_from_file(old[[1L]])
        stopifnot(nrow(links) == length(indices), all(d$chrom[links$center] == ch),
                  all(d$start[links$center] == indices * 25000L), all(distance == links$distance),
                  all(d$start[links$left] == (indices - distance) * 25000L),
                  all(d$start[links$right] == (indices + distance) * 25000L),
                  all(links$prefer_right == array_from_file(old[[2L]])))
        for (subset in names(current$keep)) {
            historical <- old[[3L]][[subset]]
            a <- current$keep[[subset]]
            b <- array_from_file(historical[[0L]])
            direction <- if (subset %in% names(alternative_direction)) links[[alternative_direction[[subset]]]] else links$prefer_right
            earlier <- array_from_file(historical[[1L]])
            mismatch <- a != b | (a & direction != earlier)
            if (anyNA(mismatch) || any(mismatch)) print(links[which(is.na(mismatch) | mismatch)[1L]])
            comparisons[[paste(name,ch,subset)]] <- data.table(panel = name,chrom = ch,subset,
                all_triples = length(a),retained = sum(a),reference = sum(b),different = sum(mismatch))
        }
        cat(name,ch,length(indices),"candidate triples checked\n")
    }
}
all <- rbindlist(comparisons)
suffix <- if (length(selected) == nrow(panels)) "" else paste0("_",selected[1L])
fwrite(all,paste0("verification/contacts/rebuilt/35d2",suffix,".tsv"),sep = "\t")
print(all[, .(comparisons = sum(all_triples),retained = sum(retained),different = sum(different)),by = panel])
stopifnot(all(all$different == 0L))
