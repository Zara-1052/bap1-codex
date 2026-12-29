# 58_evoc/section_58j_amount_and_composition.R
# At the same weighted dyads, how much of the 5hmCG change comes from T or from H/T?
# Unit: a joint pair of samples observed on both strands of one shared CpG.
# Inputs: 58c counts, 57a adult EM measurements and the 58g donor and strand alignment.
# Outputs: tables/weighted{,_screens,_support}.tsv.gz and weighted_omissions.rds.
# Working directory: research/R
# Rscript 58_evoc/section_58j_amount_and_composition.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/chemical_products.R")
data <- paired_strands()
jobs <- chemical_assignments()
directions <- side_definitions(data$design)
pairs <- list(adult=3:4,P12=1:2,normal=c(1,3),mut_age=c(2,4))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Follow the adult pair from the first screen. Show the two
# additive contributions to H on each side. The correction needs
# two different reads on each strand of the same library.
first <- jobs[["11F"]]
selected <- screen_sites(data$panel,first$screen)$gain
s <- oriented_sites(selected,directions$strong,data$common,2L,data$chrom,data$panel$start)
adult <- first$test[pairs$adult]
y <- prefer_side(data$value[s$index,adult,,,drop=FALSE],s$reverse)/100
n <- prefer_side(data$depth[s$index,adult,,drop=FALSE],s$reverse)
example <- chemical_products(y,n,"independent_reads")
print(head(data.frame(row=s$index,T_control=y[,1,1,"T"],depth=n[,1,1],weight=example$weight,
               H=example$terms$H[,1],amount=example$terms$H_from_T[,1],share=example$terms$H_from_share[,1])))
print(summarize_products(s$chrom,example)[1,,])

# 2. Compare corrected, direct and second-assay products. The EM
# alternative decomposes an EM total with evoC shares. It requires
# two calls in both assays and cannot provide P12 observations.
measure_screen <- function(job) {
  regions <- screen_sites(data$panel,job$screen)
  fits <- selection <- estimates <- list()
  for (rule in c("all2","all3","joint2")) {
    groups <- if (rule=="all2") evoc_groups else c("gain","gain_KR","gain_Aclow")
    depth <- if (rule=="joint2") data$joint else data$common
    algorithms <- switch(rule,all2=c("independent_reads","raw"),all3="independent_reads",
                         joint2=c("independent_reads","EM"))
    for (group in groups) {
      methods <- if (rule!="all2") "strong" else if (group=="gain")
                  c("strong","aligned","opposed","all","strong_TET") else c("strong","all")
      for (method in methods) {
        sites <- oriented_sites(regions[[group]],directions[[method]],depth,
                   if (rule=="all3") 3L else 2L,data$chrom,data$panel$start)
        i <- sites$index
        if (length(i)<100L) next
        values <- prefer_side(data$value[i,job$test,,,drop=FALSE],sites$reverse)/100
        n <- prefer_side(data$depth[i,job$test,,drop=FALSE],sites$reverse)
        em <- if (rule=="joint2") prefer_side(data$em[i,job$test[3:4]-8L,,drop=FALSE],sites$reverse)/100
        for (mode in algorithms) {
          key <- data.frame(group,rule,method,mode)
          label <- data.frame(key,screen=as.integer(job$screen),sex=job$sex)
          comparisons <- if (mode!="EM" && rule=="all2" && group=="gain") pairs else pairs["adult"]
          tags <- means <- list()
          low <- FALSE
          for (effect in names(comparisons)) {
            ix <- comparisons[[effect]]
            result <- chemical_products(values[,ix,,,drop=FALSE],n[,ix,,drop=FALSE],mode,em)
            size <- weight_support(sites$chrom,result$weight)
            selection[[length(selection)+1L]] <- data.frame(label,effect,size)
            low <- low || size$smallest_effective<30
            tags[[effect]] <- data.frame(effect,quantity=names(result$terms))
            means[[effect]] <- summarize_products(sites$chrom,result)
          }
          if (low) next
          terms <- bind_rows(tags)
          combined <- array(0,c(20,nrow(terms),4),dimnames=list(NULL,NULL,sides))
          for (effect in names(means)) combined[,terms$effect==effect,] <- means[[effect]]
          # Preserve the source comparison family. The gain fits that
          # include both ages cannot pair with adult-only records.
          name <- paste(group,rule,method,mode,nrow(terms))
          fits[[name]] <- side_record(key,terms,combined)
          estimates[[name]] <- data.frame(label[rep(1,nrow(terms)),],terms,combined[1,,],row.names=NULL)
        }
      }
    }
  }
  cat(job$screen,job$sex,length(fits),"eligible fits\n")
  list(fits=fits,support=bind_rows(selection),screens=bind_rows(estimates))
}
result <- parallel::mclapply(jobs,measure_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(result[[bad[1]]])
fits <- lapply(result,"[[","fits")
names(fits) <- names(jobs)
summary <- side_intervals(fits,jobs)
print(filter(summary,group=="gain",method=="strong",effect=="adult",side=="gap",
             quantity %in% c("T","H","H_from_T","H_from_share")) %>%
           select(rule,mode,quantity,value,lo,hi))
saveRDS(fits,file.path(evoc_tables,"weighted_omissions.rds"))
write_precise(bind_rows(lapply(result,"[[","screens")),file.path(evoc_tables,"weighted_screens.tsv.gz"))
write_precise(bind_rows(lapply(result,"[[","support")),file.path(evoc_tables,"weighted_support.tsv.gz"))
write_precise(summary,file.path(evoc_tables,"weighted.tsv.gz"))
cat(nrow(summary),"matched product comparisons in",evoc_tables,"\n")
