# 66_noncg/section_66m5_density.R
# Can a proportional response to estimated modified-site density recover the GST shift?
# Unit  one center or flank, then mean signal per kilobase for a set of ATAC loci
# Inputs  66m1 intervals, 66m3 pilot fractions, 03b common and reference counts,
#         40a nested DNA and mm10 FASTA
# Outputs  66_noncg/tables/spatial_{motif_density.tsv.gz,density_scenarios.tsv}
#          and the two alternative versions under spatial/{packed,exact}/
# Working directory  research/R. Rscript 66_noncg/section_66m5_density.R

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/spatial_assays.R")
setDTthreads(1L)
reference <- file.path(Sys.getenv("WORK","/data2/codex/work"),"reference_data/mm10.fa")
sizes <- fread(paste0(reference,".fai"),header = FALSE)
elements <- spatial_sites("historical")[assay == "atac"]
intervals <- c("core","flank")
length_kb <- c(.401,3)
weights <- c(0,.25,.5,1,2,4,10,Inf)
stopifnot(identical(elements$id,seq_len(nrow(elements))-1L))

# 66m5.1  Count motif opportunities even where no site was observed
# A forward CAC may extend two bases beyond the window on the right.
# Its reverse counterpart GTG may start up to two bases before the left.
motif <- matrix(0L,nrow(elements),2L,dimnames = list(NULL,intervals))
for (ch in paste0("chr",1:19)) {
    seq <- scanFa(reference,GRanges(ch,IRanges(1L,sizes[V1 == ch,V2])))[[1L]]
    here <- which(elements$chrom == ch)
    center <- elements$center[here]
    count_both <- function(left,right) {
        a <- center + left
        b <- center + right
        f <- DNAStringSet(Views(seq,start = a+1L,end = b+2L))
        r <- DNAStringSet(Views(seq,start = a-1L,end = b))
        vcountPattern("CAC",f) + vcountPattern("GTG",r)
    }
    motif[here,"core"] <- count_both(-200L,201L)
    motif[here,"flank"] <- count_both(-2000L,-500L)+count_both(501L,2001L)
}
counts <- function(name) {
    panel <- read_panel("atac",name)
    i <- match(elements$row,panel$row)
    stopifnot(all(panel$center[i] == elements$center),all(panel$chrom[i] == elements$chrom))
    panel$nref[i]
}
reference_count <- cbind(counts("core"),counts("local")-counts("near"))
common <- as.matrix(elements[,.(n_core,n_flank)])
metadata <- readRDS("40_spatial/panels/atac_metadata.rds")
ids <- which(metadata$selected)
stopifnot(all(metadata$row[ids] == elements$row),all(common <= reference_count))
support <- cbind(elements[,.(id,chrom,row,center,n_core,n_flank)],
               data.table(reference_core = reference_count[,1],reference_flank = reference_count[,2],
                          CAC_core = motif[,1],CAC_flank = motif[,2]))
print(support[1:4])
write_precise(support,"66_noncg/tables/spatial_motif_density.tsv.gz")

# 66m5.2  Convert a measured fraction to a per-kb density
# For reference counts this extrapolates to all potential CpGs. The
# combined typed-CG estimate adds 5mCG and 5hmCG within each pool.
cg_density <- function(profile,positions,opportunities,chemical,keep_float32) {
    result <- matrix(0,2L,2L,dimnames = list(c("ctrl","mut"),intervals))
    for (j in seq_along(intervals)) {
        data <- profile[[intervals[j]]]
        get <- function(label) {
            x <- data[[label]][ids[positions],9:16,drop = FALSE]
            if (keep_float32) x <- float32(x)
            x/100
        }
        signal <- get("mc")
        if (chemical == "modCG") signal <- signal + get("hmc")
        measured <- colMeans(signal * opportunities[positions,j])
        result[,j] <- c(mean(measured[1:4]),mean(measured[5:8])) / length_kb[j]
    }
    result
}

# 66m5.3  Vary the weight of CAC from zero to CAC alone
# This is a sensitivity to a linear density hypothesis. The weight is
# not a measurement of binding affinity. Keep all three sign assignments.
for (version in spatial_versions) {
    folder <- spatial_output(version)
    path <- if (version == "historical") "40_spatial/historical/atac_floating.rds" else "40_spatial/panels/atac_percent.rds"
    profile <- readRDS(path)
    groups <- spatial_groups(version)
    values <- fread(file.path(folder,"spatial_CH_libraries.tsv"))[
                 assay == "atac" & context == "CAC" & startsWith(code,"s")]
    rows <- list()
    for (item in groups) {
        g <- item$info
        if (g$assay != "atac" || g$group == "other") next
        index <- item$id + 1L
        for (assay_id in pilot_methods) {
            z <- values[group == g$group & subset == g$subset & method == assay_id][order(code)]
            stopifnot(identical(z$code,paste0("s",0:3)))
            rates <- as.matrix(z[,..intervals])
            # Every version uses the same nine-digit pilot handoff.
            rates[] <- as.numeric(sprintf("%.9g",rates))
            fractions <- rbind(colMeans(rates[1:2,]),colMeans(rates[3:4,])) / 100
            cac <- sweep(fractions,2L,colMeans(motif[index,]) / length_kb,"*")
            for (basis in c("common","reference")) for (chem in c("5mCG","modCG")) {
                opportunities <- if (basis == "common") common else reference_count
                cg <- cg_density(profile,index,opportunities,chem,version != "exact")
                log_ratios <- vapply(weights,function(w) {
                    level <- if (is.finite(w)) cg + w * cac else cac
                    log2(level[2,] / level[1,])
                },numeric(2L))
                id <- paste(g$group,g$subset,assay_id,basis,chem)
                rows[[id]] <- cbind(g,data.table(method = assay_id,support = basis,chemical = chem,CAC_weight = weights,
                   ctrl_core_CG = cg[1,1],mut_core_CG = cg[2,1],ctrl_flank_CG = cg[1,2],mut_flank_CG = cg[2,2],
                   ctrl_core_CAC = cac[1,1],mut_core_CAC = cac[2,1],ctrl_flank_CAC = cac[1,2],mut_flank_CAC = cac[2,2],
                   core_log2 = log_ratios[1,],flank_log2 = log_ratios[2,],
                   core_minus_flank = log_ratios[1,]-log_ratios[2,]))
            }
        }
    }
    result <- rbindlist(rows)
    print(result[group == "loss" & subset == "all" & method == "emseq" & support == "reference" &
              chemical == "5mCG",.(CAC_weight,core_log2,flank_log2,core_minus_flank)])
    write_precise(result,file.path(folder,"spatial_density_scenarios.tsv"))
    cat("Saved",nrow(result),version,"density comparisons in",folder,"\n")
}
