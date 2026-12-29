# 61_state_mixture/section_61w_age_markers.R
# Do adult mutant ATAC libraries favor published or quantitatively selected earlier markers?
# Unit: one weighted pair of element sets and twelve within-library log2 ratios.
# Inputs: 61a loci, 61b counts, 61d profiles, 61p entropy balancing.
# Outputs: 61_state_mixture/tables/age_{markers,libraries,normal_profiles,differences}.tsv.gz, age_weights.rds.
# Working directory: research/R
# Rscript 61_state_mixture/section_61w_age_markers.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
source("61_state_mixture/age_markers.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
anchor <- eligible_sites(elements,"main")$anchor
universe <- list(all=which(anchor),distal=which(anchor & elements$primary))
raw <- setNames(lapply(assays,bulk_counts),assays)
controls <- control_means(relative_signal(raw$end,anchor))
technical <- sequence_covariates(elements)
profiles <- setNames(lapply(c("F","M"),function(s)
  relative_signal(readRDS(file.path(out,paste0("profiles_",s,".rds"))),anchor)),c("F","M"))
data.table::setDTthreads(1L)

# 1. A site annotated as mature P14 may not rank highly against P63
# in a normal series. Inspect both memberships before interpreting the ratios.
published <- published_sites(panels,"P14mat")
score <- (profiles$F[,"P14mat"]+.5)/(profiles$F[,"P63mat"]+.5)
ranked <- age_tails(universe$all,score,500L)
cat(length(intersect(published$i,ranked$i)),"shared sites among",length(published$i),"published and",
    length(ranked$i),"high-ratio sites\n")
print(head(elements[setdiff(published$i,ranked$i),c("peak","ref_type","order")]))

# 2. Repeat for the five age programs and two normal series. The opposite
# normal series measures residual separation after selecting and balancing.
estimates <- library_values <- normal <- weights <- differences <- list()
for (train in c("F","M")) {
  test <- unname(held_out[train])
  by_animal <- list()
  for (name in names(age_states)) {
    published <- published_sites(panels,name)
    for (region in names(universe)) {
      designs <- age_sets(profiles[[train]],technical,controls,universe[[region]],region,name,published)
      for (design in designs) {
        i <- design$i
        j <- design$j
        stopifnot(!length(intersect(i,j)),all(anchor[c(i,j)]))
        wa <- design$weights$wa
        wb <- design$weights$wb
        fit <- paste0("age_",length(weights)+1L)
        meta <- data.frame(step=name,subset=region,method=design$method,bulk_train=design$train,
          bulk_test=design$test,overlap_pub_a=length(intersect(i,published$i)),
          overlap_pub_b=length(intersect(j,published$j)),n_a=length(i),n_b=length(j),
          design$weights$support,fit=fit,train=train,ref=test)
        for (role in c("training","heldout")) {
          sex <- if (role=="training") train else test
          evaluated <- age_specificity(name,profiles[[sex]],i,j,wa,wb)
          for (field in names(evaluated$summary)) meta[[paste(role,field,sep="_")]] <- evaluated$summary[[field]]
          normal[[length(normal)+1L]] <- data.frame(evaluated$signal,fit=fit,ref=sex,role=role)
        }
        weights[[fit]] <- list(a=i-1L,b=j-1L,wa=wa,wb=wb)

        # 3. Use the same selected markers for each count rule. Compute
        # chromosome sensitivity for shifted endpoints with both collections.
        full <- region=="all" && design$test=="all"
        for (rule in if (full) assays else "end") {
          a <- weighted_signal(wa,raw[[rule]][i,])
          b <- weighted_signal(wb,raw[[rule]][j,])
          stopifnot(min(a,b)>0)
          ratio <- log2(a/b)
          if (design$test=="all") {
            result <- library_effect(ratio)
            if (rule=="end") {
              genomic <- weighted_atac(elements,raw[[rule]],i,j,wa,wb,"all")$summary
              result <- data.frame(result,genomic[c("chr_se","chr_lo","chr_hi","omit_min","omit_max")])
            }
          } else result <- single_collection(ratio,design$test)
          estimates[[length(estimates)+1L]] <- data.frame(meta,assay=rule,result)
          library_values[[length(library_values)+1L]] <- data.frame(fit=fit,assay=rule,
            t(setNames(ratio,bulk_names)))
          if (full) by_animal[[paste(name,design$method,rule)]] <- ratio
        }
      }
      cat(train,name,region,length(designs),"designs\n")
    }
  }
  differences[[train]] <- age_differences(by_animal,train,test)
}
estimates <- as.data.frame(data.table::rbindlist(estimates,fill=TRUE,use.names=TRUE))
print(subset(estimates,subset=="all" & assay=="end" & bulk_test=="all" & step=="P14mat",
  select=c(train,method,n_a,n_b,heldout_target_shift,effect,lo,hi)))
write_precise(estimates,file.path(out,"age_markers.tsv.gz"))
write_precise(do.call(rbind,normal),file.path(out,"age_normal_profiles.tsv.gz"))
write_precise(do.call(rbind,library_values),file.path(out,"age_libraries.tsv.gz"))
write_precise(do.call(rbind,differences),file.path(out,"age_differences.tsv.gz"))
saveRDS(weights,file.path(out,"age_weights.rds"))
cat("Saved",length(weights),"marker definitions and",nrow(estimates),"effects to",out,"\n")
