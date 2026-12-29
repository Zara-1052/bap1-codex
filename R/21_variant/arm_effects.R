# 21_variant/arm_effects.R
# Library-by-arm measurements to right minus left genotype responses.
# Shared by the anchored and fixed-grid analyses in sections 21c and 21h.

primary_marks <- c("atac","ac","ub")
all_marks <- c(primary_marks, "me3","k36me2","k36me3","z","zac","zub","ring")
dna_ends <- c("mc","hmc","sum")
chromosomes_mm10 <- paste0("chr",1:19)

# Begin with a single methylation measurement and preserve all sixteen
# biological pools. The sum is the sum of the two assigned modifications.
dna_columns <- function(windows, pools, mark) {
  get_values <- function(suffix) {
    fields <- paste0(pools$sample_id,"_",suffix)
    as.matrix(windows[, ..fields])
  }
  if (mark == "sum") get_values("mc") + get_values("hmc") else get_values(mark)
}
dna_effects <- function(left, right, pools) {
  ans <- list()
  for (mark in dna_ends) {
    l <- dna_columns(left,pools,mark)
    r <- dna_columns(right,pools,mark)
    difference <- r - l
    local_mean <- (r + l) / 2
    for (stage in c("adult","P12")) {
      idx <- which(pools$stage == stage)
      # In adults align sex by library batch. P12 terminal digits sort
      # samples within sex only. They do not establish paired animals.
      block <- if (stage == "adult") pools$batch[idx] else as.integer(substr(pools$sample_id[idx], nchar(pools$sample_id[idx]), nchar(pools$sample_id[idx])))
      controls <- idx[pools$condition[idx] == "control"]
      mutants <- idx[pools$condition[idx] == "mutant"]
      stratum <- paste(pools$sex[idx],block)
      names(stratum) <- idx
      order_group <- function(x) x[order(stratum[as.character(x)])]
      controls <- order_group(controls)
      mutants <- order_group(mutants)
      stopifnot(all(stratum[as.character(controls)] == stratum[as.character(mutants)]))
      name <- paste0(if (stage == "P12") "e_" else "", mark)
      response <- difference[,mutants] - difference[,controls]
      ans[[name]] <- rowMeans(response)
      ans[[paste0(name,"_ctrl")]] <- rowMeans(difference[,controls])
      ans[[paste0(name,"_ctrlmean")]] <- rowMeans(local_mean[,controls])
      ans[[paste0(name,"_broad")]] <- rowMeans(local_mean[,mutants] - local_mean[,controls])
      for (i in seq_along(idx)) ans[[paste0(name,"_y", i - 1L)]] <- difference[,idx[i]]
      if (stage == "adult") {
        stopifnot(all(pools$batch[controls] == c(1L,2L,1L,2L)))
        for (batch in 1:2) {
          use <- pools$batch[controls] == batch
          key <- paste0(name,"_",LETTERS[batch])
          ans[[key]] <- rowMeans(response[,use])
          ans[[paste0(key,"ctrl")]] <- rowMeans(difference[,controls[use]])
          ans[[paste0(key,"ctrlmean")]] <- rowMeans(local_mean[,controls[use]])
        }
      }
    }
  }
  stopifnot(max(abs(ans$sum - ans$mc - ans$hmc)) < 1e-8)
  ans
}

# Log2 of the group mean plus an offset. Subtract controls within each
# arm before subtracting the arms. Keep two alternative measures when
# weak signal or the particular offset might dominate the result.
mark_effects <- function(left, right, info, stage) {
  ans <- list()
  for (mark in unique(info$mark)) {
    rows <- which(info$mark == mark)
    samples <- info[rows]
    l <- as.matrix(left[, samples$track, with = FALSE])
    r <- as.matrix(right[, samples$track, with = FALSE])
    stopifnot(min(l) > -1e-5, min(r) > -1e-5)
    l[l < 0] <- 0
    r[r < 0] <- 0
    sets <- if (stage == "adult") c("full","A","B") else "full"
    for (group in sets) {
      include <- if (group == "full") rep(TRUE,nrow(samples)) else samples$split == group
      ctrl <- include & samples$condition == "ctrl"
      mut <- include & samples$condition == "mut"
      stopifnot(sum(ctrl) == sum(mut), any(ctrl))
      l0 <- rowMeans(l[,ctrl,drop=FALSE])
      l1 <- rowMeans(l[,mut,drop=FALSE])
      r0 <- rowMeans(r[,ctrl,drop=FALSE])
      r1 <- rowMeans(r[,mut,drop=FALSE])
      key <- paste0(if (stage == "P12") "e_" else "", mark,
                    if (group == "full") "" else paste0("_",group))
      lc <- log2(l0 + .25)
      lm <- log2(l1 + .25)
      rc <- log2(r0 + .25)
      rm <- log2(r1 + .25)
      ans[[key]] <- (rm - rc) - (lm - lc)
      baseline <- paste0(key, if (group == "full") "_ctrl" else "ctrl")
      ans[[baseline]] <- rc - lc
      ans[[paste0(baseline,"mean")]] <- (rc + lc) / 2
      if (group == "full") {
        ans[[paste0(key,"_broad")]] <- ((rm - rc) + (lm - lc)) / 2
        ans[[paste0(key,"_min")]] <- pmin(l0+l1,r0+r1) / 2
      }
      if (stage == "adult" && mark %in% primary_marks) {
        ans[[paste0(key,"_linear")]] <- ((r1-r0) - (l1-l0)) / (.25 + (l0+l1+r0+r1)/4)
        ans[[paste0(key,"_pc1")]] <- log2((r1+1)*(l0+1) / ((r0+1)*(l1+1)))
      }
    }
  }
  ans
}

# Only the acetylated and ubiquitinated H2A.Z splits changed. Recompute
# every affected field with the historical labels. Shared columns stay
# available once. No key is inferred from a row position across archives.
arm_effects <- function(left, right, pools, current, early, old) {
  sequence <- list()
  for (key in c("gc","nref","ncg")) {
    sequence[[paste0(key,"_L")]] <- left[[key]]
    sequence[[paste0(key,"_R")]] <- right[[key]]
  }
  full <- c(sequence, dna_effects(left,right,pools),
            mark_effects(left,right,current,"adult"), mark_effects(left,right,early,"P12"))
  old_fields <- mark_effects(left,right,old[old$mark %in% c("zac","zub"),],"adult")
  old_fields <- old_fields[grepl("_(A|B)", names(old_fields))]
  names(old_fields) <- paste0("number_", names(old_fields))
  c(full,old_fields)
}

# Select either run-based or earlier number-based definitions after a
# complete remeasurement. Keep positions and all common outcomes intact.
select_split <- function(table, historical = FALSE) {
  fields <- grep("^number_", names(table), value = TRUE)
  if (historical) {
    if (!length(fields)) stop("Run 21c or 21h before using the historical split")
    for (field in fields) set(table, j = sub("^number_", "", field), value = table[[field]])
  }
  if (length(fields)) table[, (fields) := NULL]
  table
}
arm_file <- function(directory, chr, panel, band) {
  file.path(directory,"effects",paste0(chr,"_",panel,"_",band,".rds"))
}
read_effects <- function(directory, panel, band, historical = FALSE, columns = NULL) {
  keys <- c("chrom","reference","center","id","band")
  tables <- lapply(chromosomes_mm10, function(chr) {
    current <- readRDS(arm_file(directory,chr,panel,band))
    setDT(current)
    current <- select_split(current, historical)
    if (!is.null(columns)) current <- current[, unique(c(keys,columns)), with = FALSE]
    current
  })
  d <- rbindlist(tables)
  stopifnot(!anyDuplicated(d$id), uniqueN(d$chrom) == 19L)
  d
}
