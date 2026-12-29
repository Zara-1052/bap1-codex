# 38_gene_contacts/section_38u2a_strand_confirmation.R
# Do the independently decoded strands support the same local DNA comparison?
# Unit  one strand of one common CpG in a pilot mouse or adult DNA pool
# Inputs  38j3 eligible CpGs, 01e Bismark coverage, 56a panel, 57a EM
#         measurements, 58c evoC counts and 01 donor identities
# Outputs  tables/synthesis/{pilot_recount.tsv,paired_strands.rds,
#          strand_comparison.tsv}. The four raw pilot files require EC2.
# Working directory  research/R
# Rscript 38_gene_contacts/section_38u2a_strand_confirmation.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
out <- file.path(input, "synthesis")
dir.create(out, showWarnings = FALSE)
sites <- readRDS(file.path(input,"chemistry_sites.rds"))
files <- fread("01_measurements/tables/wgbs_samples.tsv")
members <- fread("01_measurements/tables/deep_EM_evoC.tsv")
pools <- fread(file.path(input,"libraries.tsv"))[stage == "adult"][order(offset)]
panel <- as.data.table(readRDS("56_direction/tables/em_panel.rds"))
em <- readRDS("57_em/tables/paired.rds")
evoc <- readRDS("58_evoc/tables/strands.rds")
chromosomes <- paste0("chr",1:19)

# 38u2a.1  Align two single-base records to each zero-based CpG ------------
# A forward cytosine at offset pos has Bismark coordinate pos+1. Its
# opposite strand is at pos+2. A billion-base offset keeps autosomes
# disjoint. Use doubles here because the composite key exceeds 2^31.
stopifnot(!anyNA(match(sites$chrom,chromosomes)), all(sites$pos >= 0 & sites$pos < 1e9 - 2))
keys <- match(sites$chrom,chromosomes) * 1e9 + sites$pos
stopifnot(all(diff(keys) > 1L))
targets <- as.vector(rbind(keys+1,keys+2))
print(sites[1,.(chrom,pos,gene,start,ac20_q,ac20_tail)])
# A pilot depth of zero indicates a missing strand. The percentage printed
# by Bismark is not a substitute for either integer in the file.
pilot_library <- function(row) {
    path <- row$file
    id <- row$sample_id
    stopifnot(digest::digest(file = path,algo = "sha256") == row$sha256)
    coverage <- fread(path, header = FALSE, sep = "\t", showProgress = FALSE,
                      col.names = c("chrom","base","end","pct","m","u"))
    stopifnot(nrow(coverage) == row$n_rows, all(coverage$base == coverage$end),
              all(coverage$m + coverage$u > 0))
    code <- 1e9 * match(coverage$chrom,chromosomes) + coverage$base
    where <- match(code, targets)
    keep <- !is.na(where)
    stopifnot(!anyDuplicated(where[keep]))
    m <- n <- integer(length(targets))
    m[where[keep]] <- coverage$m[keep]
    n[where[keep]] <- coverage$m[keep] + coverage$u[keep]
    # Retain both strands, even at EM sites with no pilot depth.
    index <- as.vector(rbind(paste0("W_",id,"_",c("p","m"),"_mod"),
                             paste0("W_",id,"_",c("p","m"),"_n")))
    counts <- cbind(matrix(m,ncol=2,byrow=TRUE),matrix(n,ncol=2,byrow=TRUE))[,c(1,3,2,4)]
    colnames(counts) <- index
    summary <- data.table(sample=id, rows=nrow(coverage), on_target=sum(keep),
        modified=sum(m), calls=sum(n), both=sum(counts[,2]>0 & counts[,4]>0))
    list(counts = counts, summary = summary)
}
first <- pilot_library(files[1])
print(first$summary)
print(head(first$counts))
pilot <- list(first)
for (i in 2:nrow(files)) {
    pilot[[i]] <- pilot_library(files[i])
    print(pilot[[i]]$summary)
}
pilot_counts <- do.call(cbind,lapply(pilot,"[[","counts"))
write_precise(rbindlist(lapply(pilot,"[[","summary")), file.path(out,"pilot_recount.tsv"))

# 38u2a.2  Use the same eight adult pools and both EM strands --------------
# The 57a columns are male first. The 58c array follows the acquisition
# key with females first. Join by pool ID before calculating any difference.
donors <- unique(members[,.(sample,em_sample)])
stopifnot(!anyDuplicated(donors$sample),!anyDuplicated(donors$em_sample),
          all(members[, .N, by=sample]$N == 3L))
samples <- donors[match(pools$sample_id,sample)]
stopifnot(!anyNA(samples),identical(samples$sample, dimnames(evoc)[[4]][9:16]),
          setequal(samples$em_sample,em$samples),
          identical(panel$chrom,em$panel$chrom),all(panel$pos0==em$panel$pos0),
          all(panel$tail==em$panel$tail),all(panel$background==em$panel$background))
match_panel <- panel[sites,on=.(chrom,pos0=pos),which=TRUE]
chosen <- which(!is.na(match_panel))
i <- match_panel[chosen]
stopifnot(!anyDuplicated(i))
deep <- data.table(row = chosen,chrom = panel$chrom[i],pos=panel$pos0[i],
                    background=panel$background[i],tail=panel$tail[i])
information <- list()
for (j in seq_len(nrow(samples))) {
    id <- samples$em_sample[j]
    label <- samples$sample[j]
    # EM percentages were supplied in hundredths of a percent. Restoring
    # the integer numerator is unique here because all depths are <10,000.
    n <- em$depth[i,id,]
    m <- round(n * em$hundredths[i,id,] / 10000)
    stopifnot(max(n) < 10000L,all(m == em$methylated[i,id,]))
    for (strand in 1:2) {
        stem <- paste0(id, "_", c("p","m")[strand])
        set(deep, j=paste0(stem,"_mod"), value=m[,strand])
        set(deep, j=paste0(stem,"_n"), value=n[,strand])
    }
    modified <- rowSums(evoc[i,,"num_modc",label])
    unmodified <- rowSums(evoc[i,,"num_c",label])
    stopifnot(all(modified + unmodified > 0))
    t <- 100 * modified / (modified + unmodified)
    set(deep, j=paste0("T",pools$offset[j]), value=t)
    information[[j]] <- data.table(sample=label,EM=id,sites=length(i),both=sum(rowSums(n>0)==2L),
        evoC_depth=sum(modified + unmodified),EM_depth=sum(n))
}
print(rbindlist(information))
write_precise(rbindlist(information),file.path(out,"strand_comparison.tsv"))
saveRDS(list(pilot=pilot_counts,deep=deep,panel_row=i),file.path(out,"paired_strands.rds"))
cat("Saved both pilot strand counts and the independently decoded assay comparison in",out,"\n")
