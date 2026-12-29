# 55_regulatory/section_55i_weighted_dyads.R
# Do similar window means hide different CpG profiles or assay-specific responses?
# Unit: a CpG, with window mass shared over assayed positions.
# Inputs: 55h calls, 55a pools, 55b support, 55b2 verified weights, 57a paired strand release.
# Outputs: 55_regulatory/audit/{support,assignments,effects,reproduction}.tsv and omission arrays.
# Working directory: research/R
# Rscript 55_regulatory/section_55i_weighted_dyads.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/dyad_audit.R")
tables <- "55_regulatory/tables"
audit <- "55_regulatory/audit"
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
calibration <- read.delim(file.path(tables,"calibration_gain_quadratic.tsv"))
weights <- readRDS("55_regulatory/ordered/gain_quadratic_main_weights.rds")
support <- read.delim(file.path(tables,"gain_quadratic_main_support.tsv.gz"))
main <- read.delim(file.path(tables,"gain_quadratic_main_assignments.tsv.gz"))
em <- readRDS("57_em/tables/paired.rds")
sample_info <- read.delim("57_em/tables/export.tsv")
x <- audit_data(audit)
roles <- lapply(seq_len(nrow(calibration)),function(i) pool_roles(calibration[i, ],libraries))
spec <- unique(weights[c("mode","model")])
stopifnot(all(weights$contrast=="KR_vs_Ac"),all(weights$weight>0))
print(roles[[1]])
print(spec)

# 1. Join EM through the biological crosswalk. EM loads males first
# and evoC females first. Restrict to the targeted age-tail sample
# and require coverage in all eight pools on both strands.
labels <- filter(sample_info,strand=="plus")
index <- match(libraries$sample_id[9:16],labels$evoC)
sample_order <- match(labels$sample[index],em$samples)
stopifnot(!anyNA(sample_order),!anyDuplicated(sample_order))
print(data.frame(evoC=libraries$sample_id[9:16],EM=em$samples[sample_order]))
target <- match(em$panel$chrom,autosomes)*1e9+em$panel$pos0
row <- match(x$chrom*1e9+x$pos,target)
hit <- !is.na(row) & em$panel$tail[row]
stopifnot(all(em$panel$code[row[hit]]==x$code[hit]))
minimum <- ifelse(hit,em$min_depth[row],0)
strand <- em$percent[row,sample_order, ,drop=FALSE]
print(table(hit,paired=minimum>=3))
saveRDS(data.frame(site=x$site,chrom=x$chrom,pos=x$pos,row,hit,minimum),file.path(audit,"em_join.rds"))

# 2. At a dyad, compare the two arms by their expected chemistry and
# flanks. The empirical stratum gets the smaller total mass in both arms.
# An exact value of 100 belongs in the last regular bin.
same_context <- function(base,arm,word,profile,width) {
  levels <- 100 %/% width
  cell <- as.numeric(word)
  for (j in seq_len(ncol(profile))) {
    observed <- round(profile[,j]*1e8)/1e8
    cell <- levels*cell+pmin(floor(observed/width),levels-1L)
  }
  id <- match(cell,sort(unique(cell)))
  mass <- rowsum(cbind(base*!arm,base*arm),id)
  overlap <- pmin(mass[,1],mass[,2])
  denominator <- mass[cbind(id,as.integer(arm)+1L)]
  keep <- denominator>0
  w <- numeric(length(base))
  w[keep] <- base[keep]*(overlap[id[keep]]/denominator[keep])
  stopifnot(max(abs(rowsum(cbind(w*!arm,w*arm),id)-overlap))<1e-10)
  list(weight=w,cells=sum(overlap>0))
}
# 3. Inspect one independent reference and the fractions assigned to
# low and high within-window thirds. A boundary tie can enter both.
first <- reference_profile(x,roles[[1]])
rank_mass <- thirds(first[,2]-first[,1],x$window)
print(head(data.frame(site=x$site,pos=x$pos,first,rank_mass),10))
models <- function(i) {
  role <- roles[[i]]
  chosen <- x$windows[[paste0("gain",role$screen)]][x$window]
  observed <- audit_outcomes(x,role)
  profile <- reference_profile(x,role)
  check <- audit_checks(x,profile,observed,role)
  rank <- thirds(profile[,2]-profile[,1],x$window)
  j <- role$held[3]-8L
  control <- strand[,j, ]
  mutant <- strand[,j+4L, ]
  delta <- mutant-control
  combined <- cbind(observed,EM_ctrl=rowMeans(control),EM_mut=rowMeans(mutant),EM_adult=rowMeans(delta),
          EM_minus_evoC=rowMeans(delta)-observed[,"total_adult"],EM_plus=delta[,1],EM_minus=delta[,2])
  results <- checks <- list()
  for (k in seq_len(nrow(spec))) {
    mode <- spec$mode[k]
    model <- spec$model[k]
    name <- paste(mode,model,sep="_")
    w <- subset_fit(weights,role,mode,model)
    index <- match(w$site,x$windows$site)
    stopifnot(!anyNA(index),!anyDuplicated(index),all(x$windows$flag_both[index]==w$case),
              all(x$windows[[paste0("gain",role$screen)]][index]))
    mass <- rowsum(cbind(w$weight*w$case,w$weight*!w$case),w$cell)
    stopifnot(min(mass)>0,max(abs(mass[,1]-mass[,2]))<1e-8)
    window <- numeric(nrow(x$windows))
    window[index] <- w$weight
    base <- window[x$window]/x$n
    stopifnot(all(base[!chosen]==0))
    results[[name]] <- summarize_dyads(name,role,x,cbind(observed,profile,check),base)
    # Compare unrounded dyad outcomes to the 11-digit export of
    # window means stored in single precision, as in the original audit.
    actual <- subset_fit(main,role,mode,model)
    diag <- subset_fit(support,role,mode,model)
    for (arm in c("KR","Ac","contrast")) {
      source_arm <- c(KR="case",Ac="other",contrast="difference")[arm]
      if (arm!="contrast") {
        sizes <- window[x$windows$flag_both==(arm=="KR")]
        expected <- if (arm=="KR") diag$ess_case else diag$ess_control
        stopifnot(abs(sum(sizes)-1)<1e-10,abs(1/sum(sizes^2)-expected)<1e-6)
      }
      reported <- as.numeric(actual[actual$arm==source_arm,colnames(observed)])
      estimated <- results[[name]]$estimates[[arm]][1,colnames(observed)]
      distance <- abs(estimated-as.numeric(sprintf("%.11g",reported)))
      stopifnot(max(distance)<1e-5)
      checks[[paste(name,arm)]] <- data.frame(screen=role$screen,sex=role$sex,model=name,arm,
             checks=length(distance),max_abs_err=max(distance),worst=names(which.max(distance)))
    }

    # 4. Measure the same CpGs with the two assays. Raising the minimum
    # removes both strands of an inadequately observed site together.
    if (name %in% c("core_calibrated","common_full")) for (cut in c(1,3,5)) {
      tag <- paste0(name,"_EM",cut)
      results[[tag]] <- summarize_dyads(tag,role,x,combined,covered_mass(x,base,minimum>=cut))
    }
    if (name!="core_calibrated") next
    results$depth5 <- summarize_dyads("depth5",role,x,observed,covered_mass(x,base,check[,"pass5"]>0))
    for (label in names(rank)) {
      tag <- paste0("rank_",label)
      results[[tag]] <- summarize_dyads(tag,role,x,cbind(observed,profile),base*rank[[label]])
    }
    # 5. Repeat the motif match once starting with equal windows and
    # once preserving prior overlap weights. The 4-mer uses two inner
    # flanks of a six-digit base-4 code for the eight-base context.
    plain <- as.numeric(chosen)/x$n
    for (arm in c(TRUE,FALSE)) plain[x$arm==arm] <- plain[x$arm==arm]/sum(plain[x$arm==arm])
    for (start in c("weighted","plain")) for (rule in c("4_10","8_20","8_10")) {
      width <- as.integer(substr(rule,3,4))
      size <- substr(rule,1,1)
      word <- if (size=="4") (x$code%/%16L)%%16L else x$code
      init <- if (start=="weighted") base else plain
      match <- same_context(init,x$arm,word,profile,width)
      tag <- paste0(start,"_word",size,"_bin",width)
      results[[tag]] <- summarize_dyads(tag,role,x,cbind(observed,profile),match$weight,match$cells)
    }
  }
  direct <- Map("-",results$rank_high$estimates,results$rank_low$estimates)
  results$rank_high_minus_low <- list(estimates=direct)
  cat(role$screen,role$sex,length(results),"designs\n")
  list(results=results,checks=bind_rows(checks))
}
pieces <- parallel::mclapply(seq_along(roles),models,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(pieces[[bad[1]]])
checks <- bind_rows(lapply(pieces,"[[","checks"))
results <- lapply(pieces,"[[","results")
output <- dyad_tables(results,roles)
print(output$effects %>% filter(arm=="contrast",measure %in% c("total_adult","EM_adult")))
cat(sum(checks$checks),"measurements, largest difference",max(checks$max_abs_err),"points\n")
saveRDS(results,file.path(audit,"omissions.rds"))
for (name in names(output)) write_precise(output[[name]],file.path(audit,paste0(name,".tsv")))
write_precise(checks,file.path(audit,"reproduction.tsv"))
cat("Saved measured and reweighted CpG comparisons in",audit,"\n")
