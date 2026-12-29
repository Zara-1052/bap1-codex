# 35_partners/section_35b_partner_measurements.R
# Which response would we expect if both equidistant neighbors counted equally?
# Unit  one 25 kb center with partners at identical distances to left and right
# Inputs  35a regional contacts, 34f local DNA, chromatin and PC1 measurements
# Outputs  35_partners/tables/mirror/{panel}.rds, {panel}_checks.tsv and fields.tsv
# Working directory  research/R. Rscript 35_partners/section_35b_partner_measurements.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/equal_distances.R")
out <- "35_partners/tables/mirror"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
d <- regional_bins()
np <- reticulate::import("numpy",convert = FALSE)
selected <- strsplit(Sys.getenv("MIRROR_PANELS",paste(panels$tag,collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(selected %in% panels$tag))
if (panels$tag[1L] %in% selected) {
    fwrite(data.table(code = names(measurements),field = unname(measurements)),file.path(out,"fields.tsv"),sep = "\t")
}

# 35b.1  Inspect one equidistant comparison ------------------------------
# Pick an anchor with complete support from 100 through 200 kb in
# early controls. Within one distance the two candidate neighbors
# should have the same chance under an equal-weight model.
example <- read_contact("P13","ice","chr1")
early <- mean_contact(example$oe,"ctrl")
available <- d[chrom == "chr1"]
locations <- available$start %/% 25000L + 1L
window <- mirror_geometry(locations,early,bands[["100_200"]])
index <- which(window$count == 5L)[1L]
demonstration <- data.table(start = available$start[index],distance_kb = 25L*bands[["100_200"]],
        left_oe = window$minus[index, ],right_oe = window$plus[index, ],preference = window$actual[index, ])
print(demonstration)
if (panels$tag[1L] %in% selected) write_precise(demonstration,file.path(out,"early_example.tsv"))

# 35b.2  Retain every region, even one missing a complete distance band --
# Place each response back on its physical chromosome grid. A zero
# outside the eligible set is a placeholder and never a measured value.
score_chromosome <- function(x,spec) {
    ch <- x$chrom[1]
    track <- read_contact(spec$age,spec$method,ch)
    contact <- mean_contact(track$oe,spec$group)
    start <- x$start %/% 25000L + 1L
    stopifnot(all(x$chrom == ch),all(track$start[start] == x$start))
    signal <- matrix(0,nrow(contact),length(measurements),dimnames = list(NULL,names(measurements)))
    signal[start, ] <- as.matrix(x[, unname(measurements),with = FALSE])
    stopifnot(all(is.finite(signal)))
    rows <- checks <- list()
    for (band in names(bands)) {
        offsets <- bands[[band]]
        group <- mirror_geometry(start,contact,offsets)
        rows[[paste0("n_",band)]] <- group$count
        rows[[paste0("strength_",band)]] <- ordered_sum(group$level,np,TRUE)/group$denominator
        rows[[paste0("heterogeneity_",band)]] <- ordered_sum(group$actual^2,np)/group$denominator
        complete <- which(group$count == length(offsets))
        inspect <- if (length(complete)) complete[length(complete) %/% 2L + 1L] else NA_integer_
        for (name in names(measurements)) {
            term <- direction_terms(signal[,name],group,np)
            for (kind in names(term)) rows[[paste(kind,name,band,sep = "_")]] <- term[[kind]]
            if (!is.na(inspect) && name %in% c("eH","fraction1","total2")) {
                test <- scalar_check(inspect,signal[,name],group,term)
                checks[[paste(band,name)]] <- data.table(chrom = ch,start = x$start[inspect],band,field = name,test)
            }
        }
    }
    cat(ch,nrow(x),"eligible centers\n")
    list(values = cbind(x[, ..position_fields],as.data.table(rows)),checks = rbindlist(checks))
}

# 35b.3  Compare both genotypes and ages with an early raw-count control -
# Positions in the final table follow the source DNA grid. No other
# chromosome can enter a row's real or translated comparison.
for (tag_name in selected) {
    spec <- panels[tag == tag_name]
    scores <- lapply(chromosomes,function(ch) score_chromosome(d[chrom == ch],spec))
    all <- rbindlist(lapply(scores,"[[","values"))
    stopifnot(!anyDuplicated(all,by = position_fields))
    aligned <- all[d[, ..position_fields],on = position_fields]
    stopifnot(nrow(aligned) == nrow(d),!anyNA(aligned))
    print(summary(aligned[,paste0("n_",names(bands)),with = FALSE]))
    saveRDS(aligned,file.path(out,paste0(tag_name,".rds")))
    write_precise(rbindlist(lapply(scores,"[[","checks")),file.path(out,paste0(tag_name,"_checks.tsv")))
    cat("Saved",tag_name,"measurements in",out,"\n")
}
