# 35_partners/section_35d2_equal_choices.R
# Does an anchor contact its left or right partner more at a given separation?
# Unit  one 25 kb anchor and its two equally distant neighbors, 100 kb to 2 Mb
# Inputs  35a per-library maps and 35d1 response and domain assignments
# Outputs  35_partners/tables/choices/{panel}/{chromosome}.rds,
#          {panel}_support.tsv, {panel}_boundaries.tsv and early_example.tsv
# Working directory  research/R. Rscript 35_partners/section_35d2_equal_choices.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/partner_choice.R")
out <- "35_partners/tables"
folder <- file.path(out,"choices")
dir.create(folder,recursive = TRUE,showWarnings = FALSE)
d <- readRDS(file.path(out,"responses.rds"))
selected <- strsplit(Sys.getenv("CHOICE_PANELS",paste(panels$tag,collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(selected %in% panels$tag))

# 35d2.1  Compare distances individually, with no minimum per anchor -----
# In 35b a contact tie could contribute to the equal-weight mean.
# Here it cannot choose a partner. Keep non-ties, saving every inclusion
# flag. For each map also check the integer PC1 thresholds of 33a.
for (tag_name in selected) {
    spec <- panels[tag == tag_name]
    dir.create(file.path(folder,tag_name),showWarnings = FALSE)
    coverage <- boundary <- list()
    for (ch in chromosomes) {
        map <- read_contact(spec$age,spec$method,ch)
        rows <- which(d$chrom == ch)
        sets <- eligible_choices(d,rows,map,spec$group)
        coverage[[ch]] <- sets$summary
        boundary[[ch]] <- rbindlist(lapply(names(sets$exact),function(id) {
            old <- sets$keep[[id]]
            new <- sets$exact[[id]]
            data.table(chrom = ch,subset = id,original = sum(old),exact = sum(new),
                       lost = sum(old & !new),added = sum(!old & new))
        }))
        if (tag_name == "P13_ice_ctrl" && ch == "chr1") {
            # Translate the first twenty twofold comparisons back to
            # coordinates. Adjacent rows can use the same anchor.
            example <- sets$links[which(sets$keep$twofold)[1:20]]
            example[, c("anchor_bp","left_bp","right_bp") := .(d$start[center],d$start[left],d$start[right])]
            stopifnot(all(example$anchor_bp - example$left_bp == example$distance*25000L),
                      all(example$right_bp - example$anchor_bp == example$distance*25000L))
            print(example[1:4])
            fwrite(example,file.path(folder,"early_example.tsv"),sep = "\t")
        }
        saveRDS(sets,choice_path(tag_name,ch,folder))
        cat(tag_name,ch,sets$summary$usable,"triples,",sets$summary$twofold,"at least twofold\n")
    }
    table <- rbindlist(coverage)
    print(table[, .(missing = sum(missing),ties = sum(ties),usable = sum(usable),
                    twofold = sum(twofold),anchors = sum(anchors))])
    fwrite(table,file.path(folder,paste0(tag_name,"_support.tsv")),sep = "\t")
    fwrite(rbindlist(boundary),file.path(folder,paste0(tag_name,"_boundaries.tsv")),sep = "\t")
    cat("Saved partner assignments for",tag_name,"\n")
}
