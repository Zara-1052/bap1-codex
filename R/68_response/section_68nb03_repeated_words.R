# 68_response/section_68nb03_repeated_words.R
# Can a within-tile comparison also hold the complete written sequence fixed?
# Unit: one measured dyad and the two fixed-effect labels assigned to it.
# Inputs: 68ns02 gain sites in the first screen, plus 53d score references.
# Outputs: tables/fixed_design_check.tsv, validation_sites.tsv and historical/earlier_support.tsv.
# Working directory: research/R
# Rscript 68_response/section_68nb03_repeated_words.R

source("68_response/local_response.R")
d <- tail_sites()
profile <- read_preferences()
history <- "68_response/historical"
dir.create(history,showWarnings=FALSE)
gain <- which(d$masks[,"gain_11"])
variables <- c("A_align","TET_align","adult_H","total_adult_F","H_adult_M","total_normal_F")

# 1. The first 250 sites include many words seen just once.
# Retain that historical check. For a more informative test,
# restrict to recurring words and require repeated sites per tile.
earlier <- retained_pairs(head(gain,250L),d$region)
frequency <- tabulate(d$words[gain]+1L,4096)
np <- reticulate::import("numpy",convert=FALSE)
# Equal frequencies use the original sorting order at the cutoff.
order <- as.integer(reticulate::py_to_r(np$argsort(frequency)))
common <- tail(order,96L)
use <- gain[d$words[gain] %in% common]
later <- retained_pairs(head(retained_pairs(use,d$region),480L),d$region)
write_precise(data.frame(code=0:4095,frequency,recurring=0:4095 %in% common),
              file.path(history,"earlier_support.tsv"))

# 2. In the corrected test choose a linearly independent QR basis
# for an explicit one-hot design. The orthogonal projection should
# agree with elimination of the two sets of fixed effects.
rows <- sites <- list()
for (version in c("early","repeated")) {
  i <- if (version=="early") earlier else later
  data <- site_table(d,i,"11",external_scores(d,i,profile))
  v <- d$lab[i,,"total"]/(d$lab[i,,"total"]+d$lab[i,,"C"])
  stopifnot(max(abs(data[,"total_adult_F"]-100*(v[,14]-v[,10])))<1e-10,
      max(abs(data[,"total_P12_M"]-100*(v[,8]-v[,4])))<1e-10,
      max(abs(data[,"total_normal_M"]-100*(v[,12]-v[,4])))<1e-10)
  y <- data[,variables]
  g <- d$region[i]
  sites[[version]] <- data.frame(version,site=i,chrom=d$chrom[i],pos=d$pos[i],tile=d$start[i],code=d$words[i],y)
  for (word_type in c("all_eight","inner_four")) {
    code <- d$words[i]
    if (word_type=="inner_four") code <- (code%/%16L)%%16L
    adjusted <- word_products(y,g,code)
    full <- cbind(model.matrix(~0+factor(g)),model.matrix(~0+factor(code)))
    q <- qr(full,LAPACK=TRUE)
    rank <- sum(abs(diag(qr.R(q)))>1e-9)
    stopifnot(rank==length(unique(g))+adjusted$index$df_word)
    design <- full
    if (version=="repeated") {
      stopifnot(rank<length(g)-50L)
      design <- full[,q$pivot[seq_len(rank)]]
    }
    w <- 1/rep(rle(g)$lengths,rle(g)$lengths)
    fit <- lm.wfit(design,y,w)
    residual <- fit$residuals
    error <- max(abs(crossprod(residual*w,residual)-adjusted$matrix))
    stopifnot(error<1e-8,fit$rank==rank)
    rows[[length(rows)+1L]] <- data.frame(version,word_type,adjusted$index,
         columns=ncol(design),rank,df=length(g)-rank,aliased=ncol(design)-rank,error)
  }
}
checks <- dplyr::bind_rows(rows)
print(checks)
write_precise(checks,file.path(response_tables,"fixed_design_check.tsv"))
write_precise(dplyr::bind_rows(sites),file.path(response_tables,"validation_sites.tsv"))
cat("Saved the historical and recurring-word checks in",response_tables,"\n")
