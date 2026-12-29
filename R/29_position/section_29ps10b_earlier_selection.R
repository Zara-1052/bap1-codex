# 29_position/section_29ps10b_earlier_selection.R
# Why did the two first scale comparisons stop before providing a common set of genes?
# Unit    one historical K36 assignment on the 1,450-gene positive pool
# Inputs  29ps03 original positions and 29ps09 positive blocks before dropping rank ties
# Outputs 29_position/tables/exposure/earlier/ historical pairs, pre-failure support and the two stopping conditions
# From research/R in mariner_env run
# Rscript 29_position/section_29ps10b_earlier_selection.R

library(data.table)
setDTthreads(1L)
source("29_position/scale_selection.R")
out <- scale_root
prefix <- scale_file("earlier")
input <- readRDS(file.path(out,"positive_blocks.rds"))
original <- readRDS(paste0(pair_prefix("initial"),"positions.rds"))
d <- input$d
n <- uniqueN(d$id)
stopifnot(n==1450L)

# 29ps10b.1  The first record used 'selected' for two quantities ----
# Check this collision explicitly. The numerical calculation
# succeeded but the attempted record could not be assembled.
first <- fit_scale(d,input$measurements$usual,1L)
fields <- c(names(first$choice$header),"selected")
duplicate <- fields[duplicated(fields)]
stopifnot(identical(duplicate,"selected"))
trial <- cbind(first$choice$header,first$info,selected_gap=sum(first$weight*first$gap))
cat("First run failed to store",duplicate,"as both sample IDs and an effect.\n")
print(trial)
write_precise(trial,paste0(prefix,"first.tsv"))

# 29ps10b.2  The renamed version still expected a complete roster ----
# Retain the two completed scales and all rank rotations up
# to the first tied gene. Do not use these in the common fit.
results <- list()
for (scale in scales) {
  values <- input$measurements[[scale]]
  for (j in 1:36) {
    selected <- nominate_blocks(list(blocks=d,logs=list(k36=values)),"internal","k36",j)
    if (length(selected$pair$h)!=n) {
      missing <- setdiff(d$id,d$id[selected$pair$h])
      stopped <- cbind(method=scale,selected$header,expected=n,found=length(selected$pair$h),gene=missing)
      break
    }
    choice <- fit_scale(d,values,j)
    results[[length(results)+1L]] <- select_extremes(choice,d,original,scale,j,first_version=TRUE)
  }
  if (length(selected$pair$h)!=n) break
}
print(stopped)
positions <- rbindlist(lapply(results,"[[","pairs"))
support <- rbindlist(lapply(results,"[[","support"))
print(support[,.(fits=.N),by=method])
write_precise(stopped,paste0(prefix,"stopped.tsv"))
write_precise(support,paste0(prefix,"support.tsv"))
write_precise(positions,paste0(prefix,"pairs.tsv.gz"))
saveRDS(positions,paste0(prefix,"pairs.rds"))
cat("Saved all",length(results),"completed rotations from the second attempt in",dirname(prefix),"\n")
