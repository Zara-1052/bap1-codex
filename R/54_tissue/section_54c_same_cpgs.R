# 54_tissue/section_54c_same_cpgs.R
# Does the sorted versus whole-cortex gap persist at identical CpGs?
# Unit: one measured CpG per Gu library. Fit within 500 bp windows and
# also pool by 8-mer across all dyads, including singleton windows.
# Inputs: 54a/b, the 46f/g neuronal and Li grids and the 53d–g sequence panels.
# Outputs: 54_tissue/{contexts,tissue,tissue_ends}/chr*.rds and tables/
# gu_autosomes.tsv, gu_genomic_contexts.tsv.gz, tissue*_files.tsv.
# Working directory: research/R
# Rscript 54_tissue/section_54c_same_cpgs.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/within_window.R")
source("54_tissue/tissue_dyads.R")
root <- "54_tissue"
autosomes <- paste0("chr",1:19)
tables <- file.path(root,"tables")
for (name in c("tissue","tissue_ends","contexts")) dir.create(file.path(root,name),showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
scores <- read_preferences()
validate_li_gu()
gu <- read.delim(file.path(tables,"gu_sequencing.tsv"))
stopifnot(identical(gu$gsm,c(whole_ids,gu_samples)),identical(gu$genotype[1:8],gu$genotype[9:16]),
          identical(gu$rep[1:8],gu$rep[9:16]))

# 1. Before asking about composition, measure the library mean both
# before and after requiring the shared map. Each covered dyad gets one
# vote because read depths were not supplied with the published ratios.
counts <- bind_rows(read.delim(file.path(tables,"gu_cortex_by_chr.tsv")),
                    read.delim("46_ring_dna/tables/gu_dyads_by_chr.tsv"))
averages <- counts %>% group_by(gsm) %>% summarise(across(where(is.numeric),sum)) %>%
  mutate(mean_published=100*source_sum/total,common_evo_grid=100*kept_sum/kept)
libraries <- gu %>% select(gsm,title,genotype,rep,material) %>%
  left_join(averages,by="gsm",relationship="one-to-one")
stopifnot(nrow(counts)==16L*19L,!anyNA(libraries))
print(libraries[c("title","total","mean_published","common_evo_grid")])
write_precise(libraries,file.path(tables,"gu_autosomes.tsv"))

# 2. Inspect one site before pooling. The Bap1 grid, exact flanks,
# availability in each material, and independent Li levels answer
# different eligibility questions. Use the same positions for subtraction.
example <- word_population("chr19")
tissue <- tissue_dyads("chr19",example)
masks <- li_profiles(tissue)
i <- which(masks$high)[1]
print(data.frame(pos0=example$grid[example$sub[i]],word=scores$words[example$code[i]+1L],
                  genotype=gu$genotype[1:8],rep=gu$rep[1:8],whole=tissue$whole[i, ],
                  sorted=tissue$sorted[i, ],difference=tissue$sorted[i, ]-tissue$whole[i, ]))
print(tissue$li$value[i, ])
print(vapply(masks,sum,0L))

# 3. For the context check, retain singleton windows. Each GSM column
# is a SUM of percentages. Its denominator is n, shared across the panel.
# The unrestricted set does not require Li coverage, so leave it missing.
context_totals <- function(chr,code,tissue,profiles) {
  values <- cbind(tissue$whole,tissue$sorted)
  bind_rows(lapply(names(profiles),function(name) {
    keep <- which(profiles[[name]])
    classes <- code[keep]
    n <- tabulate(classes+1L,nbins=4096L)
    id <- which(n>0)-1L
    x <- if (name=="all") values else cbind(values,tissue$li$value)
    stopifnot(sum(n)==length(keep),all(is.finite(x[keep, ])))
    totals <- rowsum(x[keep, ,drop=FALSE],classes)
    stopifnot(all(as.integer(rownames(totals))==id))
    data.frame(chrom=chr,panel=name,n=n[id+1L],context_id=id,totals,row.names=NULL)
  }))
}
compare_tissues <- function(chr) {
  pop <- word_population(chr)
  x <- tissue_dyads(chr,pop)
  profiles <- li_profiles(x)
  stopifnot(!anyNA(unlist(profiles)))
  context <- context_totals(chr,pop$code,x,profiles)
  saveRDS(context,file.path(root,"contexts",paste0(chr,".rds")))
  cat(chr,"dyads by independent profile",vapply(profiles,sum,0),"\n")

  # 4. In the regression each eligible window receives total weight
  # one, shared by at least two measured dyads. Five initial fits separate
  # the effect of changing support from the difference on joint support.
  restored <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))$full_end
  pop$masks$P20_low_restored00 <- restored$P20_low00
  pop$masks$P20_high_restored00 <- restored$P20_high00
  gap <- x$sorted-x$whole
  fit <- function(label,y,mask,area=pop)
    word_groups(area,y,scores,"primary","gu",label,mask)
  parts <- list(fit("whole",x$whole,x$whole_ok),fit("sorted",x$sorted,x$sorted_ok),
     fit("whole_joint",x$whole,x$both),fit("sorted_joint",x$sorted,x$both),fit("difference",gap,x$both))

  # 5. Within each independent Li screen fit whole, sorted and their
  # signed difference across all qualifying Bap1 windows.
  all_sites <- pop
  all_sites$masks <- pop$masks["all00"]
  for (name in setdiff(names(profiles),"all")) {
    mask <- profiles[[name]]
    parts <- c(parts,list(fit(paste0("whole_",name),x$whole,mask,all_sites),
      fit(paste0("sorted_",name),x$sorted,mask,all_sites),
      fit(paste0("difference_",name),gap,mask,all_sites)))
  }
  which_end <- function(part,extra) {
    keep <- endsWith(part$meta$group,"_restored")==extra
    list(meta=part$meta[keep, ],matrices=part$matrices[keep])
  }
  main <- save_moments(lapply(parts,which_end,FALSE),chr,file.path(root,"tissue"))
  ends <- save_moments(lapply(parts,which_end,TRUE),chr,file.path(root,"tissue_ends"))
  list(main=main,ends=ends)
}
parts <- parallel::mclapply(autosomes,compare_tissues,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
write_precise(bind_rows(lapply(parts,"[[","main")),file.path(tables,"tissue_files.tsv"))
write_precise(bind_rows(lapply(parts,"[[","ends")),file.path(tables,"tissue_ends_files.tsv"))

# 6. Combine chromosome totals before dividing. A missing Li column
# stays missing when no chromosome supplied it.
by_chr <- bind_rows(lapply(autosomes,function(chr)
   readRDS(file.path(root,"contexts",paste0(chr,".rds")))))
sum_observed <- function(x) if (all(is.na(x))) NA_real_ else sum(x,na.rm=TRUE)
by_word <- by_chr %>% select(-chrom) %>% group_by(panel,context_id) %>%
    summarise(across(everything(),sum_observed),.groups="drop") %>%
    mutate(sequence=scores$words[context_id+1L])
print(by_word %>% group_by(panel) %>% summarise(words=n(),dyads=sum(n)))
write_precise(by_word,file.path(tables,"gu_genomic_contexts.tsv.gz"))
cat("Saved within-window statistics and dyad totals in",root,"\n")
