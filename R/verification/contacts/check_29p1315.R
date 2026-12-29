# Validate all three genomic scopes and recover individual assignments,
# library contrasts and omissions with the original programs in memory.
source("verification/contacts/partner_results.R")
source("29_contacts/partner_rankings.R")
reticulate::source_python("verification/contacts/replay_29p_models.py")
reticulate::source_python("verification/contacts/replay_29p_subsets.py")
program <- load_private_program(normalizePath(".."),Sys.getenv("BAP1_WORK","/data2/codex/work"),
                                Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
checks <- arrays <- list()
compare_array <- function(x,y,label) {
  stopifnot(identical(dim(x),dim(y)),!anyNA(x),!anyNA(y))
  error <- abs(x-y)
  i <- which.max(error)
  data.table(label,n=length(x),max_abs=error[i],record=paste(arrayInd(i,dim(x)),collapse=","),
             actual=x[i],expected=y[i],failures=sum(error>5e-12))
}
for (group in scopes) {
  d <- partner_sites(group)
  keys <- c("panel","score","subset")
  checks[[paste(group,"tail")]] <- compare_effects(paste0("large_",group),c(keys,"method","readout"))
  checks[[paste(group,"direct")]] <- compare_effects(paste0("direct_",group),c(keys,"readout","indicator"))
  for (field in c("ac_choices","ac_splits")) {
    pair <- outcome_files(paste0(field,"_",group))
    ids <- c("n","n_chrom","n_sites","same_choice","different","opposite","n_valid","n_lower","n_higher")
    label <- paste(group,field)
    checks[[label]] <- check_columns(pair$a,pair$b,label,tolerance=5e-12,relative=1e-13,exact=ids)
  }

  # Check eligibility by original row number for every threshold,
  # including the two two-chromosome subsets with no interval.
  original <- original_subsets(group)
  splits <- fread(file.path(out,"pif_split_ac.tsv.gz"))
  selected <- splits[d,on=.(panel,key)]
  checks[[paste(group,"ac")]] <- check_columns(selected,original$splits,paste(group,"split labels"),
                                                tolerance=5e-12,exact="id")
  direct <- readRDS(file.path(out,paste0("pif_all_choices_",group,".rds")))
  large <- fread(file.path(out,paste0("pif_large_keys_",group,".tsv.gz")))[included==TRUE]
  for (kind in c("direct","large")) {
    membership <- if (kind=="direct") direct else large
    actual_ids <- original[[paste0(kind,"_ids")]]
    fields <- if (kind=="direct") c("lower_ac","higher_ac","higher_me3","lower_me3") else
                                   c("numerator","denominator")
    for (name in names(actual_ids)) {
      rows <- membership[paste(panel,score,subset)==name]
      index <- vapply(fields,function(key)match(paste(rows$panel,rows[[key]]),paste(d$panel,d$key)),integer(nrow(rows)))
      stopifnot(identical(dim(index),dim(actual_ids[[name]])),all(index==actual_ids[[name]]))
      arrays[[paste(group,name,kind)]] <- compare_array(index,actual_ids[[name]],paste(group,kind,"IDs",name))
    }
    selected <- readRDS(file.path(out,paste0("pif_",kind,"_fits_",group,".rds")))
    for (key in names(original[[kind]])) {
      fields <- strsplit(key," ",fixed=TRUE)[[1]]
      name <- paste(fields[seq_len(if (kind=="large") 4L else 3L)],collapse=" ")
      fit <- if (kind=="large") selected[[name]] else selected[[name]][[fields[4]]]
      result <- fit$scores[fields[5],,]
      label <- paste(group,kind,key)
      arrays[[label]] <- compare_array(result,original[[kind]][[key]],label)
      blocks <- original[[paste0(kind,"_blocks")]][[key]]
      stopifnot(is.null(blocks)==is.null(fit$omitted))
      if (!is.null(blocks)) {
        label <- paste(label,"omitted")
        arrays[[label]] <- compare_array(fit$omitted[,fields[5],],blocks,label)
      }
    }
  }
}
draws <- readRDS(file.path(out,"pif_allocation_effects.rds"))
new <- original_spread()
stopifnot(setequal(names(draws),names(new)))
for (label in names(draws)) {
  arrays[[label]] <- compare_array(draws[[label]],new[[label]],label)
  stopifnot(identical(sign(unname(draws[[label]])),sign(unname(new[[label]]))))
}
a <- fread(file.path(out,"pif_variation.tsv"))
b <- fread(file.path(archive,"pif_variation.tsv"))
checks$spread <- check_columns(a,b,"site heterogeneity",exact=setdiff(names(b),c("mean","p10","p25","median","p75","p90")),
                               tolerance=5e-12)
a <- fread(file.path(out,"pif_variation_sites.tsv.gz"))
b <- fread(file.path(archive,"pif_variation_sites.tsv.gz"))
for (field in c("ac_d","me3_d")) b[[field]] <- float32(b[[field]])
checks$sites <- check_columns(a,b,"individual promoter changes",tolerance=5e-12,exact=setdiff(names(b),c("adult","P13")))
differences <- rbindlist(arrays)
print(differences[,.(arrays=.N,n=sum(n),largest=max(max_abs),failures=sum(failures))])
write_precise(differences,"verification/contacts/29p1315_assignments.tsv")
write_comparisons(checks,"29p1315.tsv")
stopifnot(sum(differences$failures)==0L)
