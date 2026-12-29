# 59_masking/section_59k_recount_ub.R
# Can we recover each matched DNA effect and CUT&RUN library contribution directly?
# Unit: one positive-weight site per assignment and one CPM average per library.
# Inputs: 01a DNA pools, 45ae measurements, 59d–e library-level counts, 59j matches.
# Outputs: 59_masking/tables/checked_libraries.tsv.gz, recount_{pools,assays}.tsv
# Working directory: research/R
# Rscript 59_masking/section_59k_recount_ub.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/rematching.R")
studies <- c("ub_6","ub_3")
dna <- response_panel()
pools <- dna_pools()
w <- rematched_sites("ub_6")
tested <- c("read_only","high")

# 1. Read the pool names again, independently of the arithmetic offsets
# in 55. P12 replicate numbers are the last character of the library ID.
pools$number <- pools$batch
early <- pools$stage=="P12"
pools$number[early] <- as.integer(sub(".*-","",pools$sample_id[early]))
stopifnot(all(pools$number %in% 1:2))
pools$offset <- seq_len(nrow(pools))-1L
pools$letter <- toupper(substr(pools$sex,1,1))
print(pools[c("sample_id","stage","condition","letter","number","offset")])
pool_offset <- function(stage,condition,sex,held) {
  index <- which(pools$stage==stage & pools$condition==condition &
                 pools$letter==sex & pools$number==held)
  if (length(index)!=1L) stop("Ambiguous DNA library ",stage," ",condition," ",sex," ",held)
  pools$offset[index]
}
first <- w[1, ]
ctrl <- pool_offset("adult","control",first$test_sex,3L-first$adult)
mut <- pool_offset("adult","mutant",first$test_sex,3L-first$adult)
shown <- first$site+1L
print(first[c("chrom","start","site","arm","total_adult")])
print(dna[shown,c("chrom","start",paste0("total",c(ctrl,mut)))])

# 2. Each screen can reuse the same locus. Index the original panel by
# the zero-based site, and verify the two chromatin flags and DNA sign.
recount_dna <- function(study,z) {
  j <- z$site+1L
  stopifnot(all(z$weight>0),!anyDuplicated(z[c("scenario","early","adult","test_sex","site")]),
    all(z$chrom==dna$chrom[j]),all(z$start==dna$start[j]),
    all((z$arm=="KR")== (dna$flag_both[j] & !dna$flag_ac_loss[j])),
    all((z$arm=="Ac")== (dna$flag_ac_loss[j] & !dna$flag_both[j])))
  blocks <- split(seq_len(nrow(z)),paste(z$early,z$adult,z$test_sex))
  stopifnot(length(blocks)==8)
  records <- lapply(blocks,function(i) {
    x <- z[i, ]
    sex <- x$test_sex[1]
    changes <- info <- list()
    for (age in c("P12","adult")) {
      rep <- 3L-if (age=="P12") x$early[1] else x$adult[1]
      c0 <- pool_offset(age,"control",sex,rep)
      m0 <- pool_offset(age,"mutant",sex,rep)
      for (mark in c("total","mc","hmc")) {
        before <- dna[[paste0(mark,c0)]][j[i]]
        after <- dna[[paste0(mark,m0)]][j[i]]
        name <- paste(mark,age,sep="_")
        control <- paste0(name,"_ctrl")
        changes[[name]] <- after-before
        if (control %in% names(x)) stopifnot(all(before==x[[control]]))
        if (name %in% names(x)) stopifnot(all(changes[[name]]==x[[name]]))
      }
      info[[age]] <- data.frame(study,early=x$early[1],adult=x$adult[1],sex,age,rep,
            control=pools$sample_id[c0+1L],mutant=pools$sample_id[m0+1L],
            rows=length(i),unique_loci=length(unique(x$site)))
    }
    stopifnot(all(changes$total_adult-changes$total_P12==x$total_interaction))
    bind_rows(info)
  })
  bind_rows(records)
}

# 3. Recount every retained H2AK119ub measurement. Here the difference
# of two logarithms, unlike the log of a ratio in 59i, supplies a second
# way to check the magnitude and the strict 0.5 threshold.
recount_reads <- function(study,z,index) {
  roster <- selected_pairs(study,index)
  ctrl <- grepl("Ctrl",roster$label)
  number <- as.integer(sub(".*([0-9])$","\\1",roster$label))
  stopifnot(all(ctrl==(roster$condition=="control")),all(number==roster$rep))
  assay <- paired_frames(roster)
  count <- assay$counts[z$site+1L,"near","unique", ]
  size <- assay$depth[,"unique"]
  cpm <- sweep(count*1e6,2L,size,"/")
  methods <- setNames(list(rep(TRUE,nrow(roster))),index)
  if (study=="ub_6") {
    methods$young <- number %in% c(1,3,4)
    methods$older <- number %in% c(2,5,6)
  }
  checks <- lapply(names(methods),function(set) {
    pass <- methods[[set]]
    total <- rowSums(count[,pass])
    signal <- log2(rowMeans(cpm[,pass & ctrl])+.25)
    delta <- log2(rowMeans(cpm[,pass & !ctrl])+.25)-signal
    hit <- delta>.5 & total>=3L*sum(pass)/2L
    difference <- abs(delta-z[[paste0(set,"_logFC")]])
    baseline <- abs(signal-z[[paste0(set,"_logc")]])
    bad <- which(total!=z[[paste0(set,"_count")]] | hit!=z[[paste0(set,"_hit")]] |
                 difference>1e-12 | baseline>1e-12)
    if (length(bad)) stop(set," count or screen mismatch at site ",z$site[bad[1]])
    data.frame(study,index,set,rows=nrow(z),events=sum(total),hit=sum(hit),
               max_change_error=max(difference),max_control_error=max(baseline))
  })

  # The eight within-arm weight vectors each sum to one. Combine them
  # before summarizing each library. These are relative abundances in
  # selected windows, so they have already influenced the selection.
  results <- list()
  for (scenario in tested) for (arm in c("KR","Ac")) {
    i <- which(z$scenario==scenario & z$arm==arm)
    w <- z$weight[i]/8
    stopifnot(abs(sum(w)-1)<1e-10,all(z[[paste0(index,"_hit")]][i]))
    results[[paste(scenario,arm)]] <- data.frame(tag=study,scenario,group=arm,reference=index,
        run=roster$run,pair=number,gt=roster$condition,
        cpm=drop(crossprod(w,cpm[i, ])),norm=size,row.names=NULL)
  }
  list(checks=bind_rows(checks),libraries=bind_rows(results))
}
pool_checks <- assays <- list()
for (study in studies) {
  sites <- rematched_sites(study)
  pool_checks[[study]] <- recount_dna(study,sites)
  for (index in paired_indices(study))
    assays[[paste(study,index)]] <- recount_reads(study,sites,index)
}
checks <- bind_rows(lapply(assays,"[[","checks"))
libraries <- bind_rows(lapply(assays,"[[","libraries"))
print(checks)
print(filter(libraries,tag=="ub_6",scenario=="read_only",group=="KR"))
write_precise(bind_rows(pool_checks),file.path(mask_tables,"recount_pools.tsv"))
write_precise(checks,file.path(mask_tables,"recount_assays.tsv"))
write_precise(libraries,file.path(mask_tables,"checked_libraries.tsv.gz"))
cat(nrow(libraries),"library summaries in",mask_tables,"\n")
