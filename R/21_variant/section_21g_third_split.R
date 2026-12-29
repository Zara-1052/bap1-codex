# 21_variant/section_21g_third_split.R
# When an arm looks different in one chromatin group, does an independent
# third group give the same sign after balancing on a second group?
# Unit: one oriented paired-arm observation, within each rotating assignment.
# Inputs: 21a registrations, 21b–c windows and responses, 21d draws,
# and raw H2A.Z and ATAC counts from 21f.
# Outputs: tables/*_held.tsv.gz and rotation-level weights and membership.
# Working directory: research/R
# Rscript 21_variant/section_21g_third_split.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/oriented_effects.R")
source("21_variant/arm_balance.R")
source("21_variant/three_roles.R")
out <- "21_variant/tables"
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
count_dir <- file.path(out,"raw_arms")
rotation_dir <- file.path(out,"rotations")
dir.create(rotation_dir,showWarnings=FALSE)
tracks <- fread(file.path(out,"splits.tsv"))
sources <- fread(file.path(out,"arm_sources.tsv"))
sites <- fread(file.path(out,"raw_arm_sites.tsv.gz"))
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
marks <- c("z","atac","ub","ac")
tested <- c(2L,0L,3L,4L,5L)

# 21g.1  Fix three disjoint roles per assay ----
# Band 2 (501–2,000 bp) was the initial H2A.Z test. The analysis omitted
# band 1 because it overlaps both neighboring distance ranges.
roles <- CJ(training=0:2,baseline=0:2,held=0:2)[training != baseline & training != held & baseline != held]
print(roles)
print(role_groups)
fwrite(roles,file.path(out,"assignments.tsv"),sep="\t")
for (k in marks) {
  info <- tracks[mark == k]
  assigned <- unlist(role_groups[[k]])
  stopifnot(!anyDuplicated(assigned), setequal(assigned, info$replicate))
  if (k == "z") {
    labels <- sources[mark == "z"]
    labels[, group := vapply(replicate,function(i) which(vapply(role_groups$z, function(v) i %in% v,
                                                          logical(1))),integer(1))]
    stopifnot(all(labels[, uniqueN(flowcell_lane), by=group]$V1 == 1L),uniqueN(labels$flowcell_lane) == 3L)
  }
}

# 21g.2  Separate orientation, baseline and held-out signal ----
# Group numbers in the saved tables are zero-based. DNA balancing and
# evaluation use opposite batches. Changing one group changes the selected
# region set. The resulting spread is a sensitivity range across reused data.
for (b in tested) {
  d <- read_effects(arm_dir,"lineage",b)
  for (k in marks) {
    cat(format(Sys.time()), "band", b, "mark", k, "\n")
    if (k %in% c("z","atac")) {
      measure <- raw_halves(k,b,d,sources,sites,count_dir)
    } else {
      measure <- track_halves(k,b,d,tracks,arm_dir)
    }
    signals <- three_responses(measure,k,tracks)
    if (b == 2L && k == "z") {
      score <- signals[[1]]$diff
      threshold <- quantile(abs(score),.8,type=7L)
      selected <- abs(score) >= threshold & abs(score) > 1e-7
      example <- data.table(id=d$id,chrom=d$chrom,center=d$center,selected=selected,score=score,
                            baseline=signals[[2]]$ctrl,held=signals[[3]]$diff)
      print(head(example[selected == TRUE]))
      fwrite(example,file.path(out,"three_role_example.tsv.gz"),sep="\t")
    }
    estimates <- memberships <- list()
    for (i in seq_len(nrow(roles))) {
      for (adjust in c("controls","changes")) {
        for (dna_control in c("A","B")) {
          fit <- fit_rotation(d,k,b,roles[i],signals,adjust,dna_control,draws)
          key <- paste(roles$training[i],roles$baseline[i],roles$held[i],adjust,
                       other_half[[dna_control]],sep="_")
          estimates[[key]] <- fit$summary
          memberships[[key]] <- fit$membership
        }
      }
    }
    prefix <- paste(k,b,sep="_")
    comparisons <- rbindlist(estimates,fill=TRUE)
    print(comparisons[, .(n=.N,supported=sum(supported),observed=mean(observed,na.rm=TRUE)),
                      by=.(adjust,outcome)])
    saveRDS(memberships,file.path(rotation_dir,paste0(prefix,".rds")))
    fwrite(comparisons,file.path(rotation_dir,paste0(prefix,".tsv")),sep="\t",na="NA")
  }
}

# 21g.3  Combine the distance bands after each independent comparison ----
for (k in marks) {
  files <- file.path(rotation_dir,paste0(k,"_",sort(tested),".tsv"))
  held <- rbindlist(lapply(files,fread),fill=TRUE)
  stopifnot(!anyDuplicated(held,by=c("band","training","baseline","held","adjust","dna_test","outcome")))
  fwrite(held,file.path(out,paste0(k,"_held.tsv.gz")),sep="\t",na="NA")
  if (k == "z") fwrite(held[band == 2L],file.path(out,"historical/z_held_pilot.tsv.gz"),sep="\t",na="NA")
}
cat("Saved all rotating assignments and outcomes in",out,"\n")
