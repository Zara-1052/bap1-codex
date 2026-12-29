# 29_methyl/section_29mr01_assignment_by_age.R
# Do sites chosen at P63 give the same ordering of chromatin responses at P78?
# Unit    one active H2AK119ub gain, one age for me1 selection and one K36 rotation
# Inputs  29l0 library roster and 29l1 main panel and assignment plan
# Outputs 29_methyl/tables/ age-specific cut points, memberships and starting levels
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr01_assignment_by_age.R

library(data.table)
setDTthreads(1L)
source("29_methyl/four_arms.R")
out <- methyl_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
panel <- four_panel("main")
plan <- four_plan()[split==0L]
meta <- fread("29_polycomb/tables/connected/libraries.tsv")
ages <- c("P63","P78")
rules <- c("median","zero")
stopifnot(identical(meta[assay=="me1",age],rep(ages,each=2L,times=2L)),
          identical(plan$fold,0:35),nrow(panel$d)==4752L)

# 29mr01.1  Separate the two ages before using any genotype effects ----
# Select with P63 only. Reserve both P78 columns for checking.
# Use other K36 libraries to measure the control baseline and
# check the K36 change. Ties go to the lower group.
example <- by_collection(panel,plan[1L],"P63","median")
print(example$key)
print(example$data[1:4,.(landmark,group,selected_m,checked_m,selected_k,checked_k)])
print(example$data[,.(sites=.N,me1=mean(checked_m),k36=mean(checked_k)),by=group])
print(direct_test(example$data,example$data$group))

# 29mr01.2  Reverse the ages and test sign in place of median ----
# The first split supplies distinct groups for integer event
# counts. A site can switch arms when the selected animals change.
for (rule in rules) {
  prefix <- file.path(out,paste0("methyl_groups_",rule,"_"))
  assignments <- first <- binary <- list()
  classes <- matrix(NA_integer_,nrow(panel$d),length(ages)*nrow(plan),
                    dimnames=list(panel$d$landmark,NULL))
  for (age in ages) for (i in seq_len(nrow(plan))) {
    part <- by_collection(panel,plan[i],age,rule)
    x <- part$data
    j <- length(assignments)+1L
    classes[,j] <- x$group
    assignments[[j]] <- cbind(part$key,ties_m=sum(x$selected_m==part$key$cut_m),
                                  ties_k=sum(x$selected_k==part$key$cut_k))
    if (i==1L) {
      binary[[age]] <- cbind(part$key,as.data.table(direct_test(x,x$group)))
      first[[age]] <- cbind(x[,.(landmark,group,me1=selected_m,k36=selected_k)],part$key)
    }
  }
  keys <- rbindlist(assignments)
  print(keys[,.(sets=.N,tied_me1=sum(ties_m),tied_k36=sum(ties_k)),by=assignment])
  write_precise(keys,paste0(prefix,"plan.tsv"))
  write_precise(rbindlist(first),paste0(prefix,"first_assignment.tsv.gz"))
  write_precise(rbindlist(binary),paste0(prefix,"binary_check.tsv"))
  saveRDS(classes,paste0(prefix,"groups.rds"))
}
cat("Saved",length(rules)*length(ages)*nrow(plan),"assignments in",out,"\n")
