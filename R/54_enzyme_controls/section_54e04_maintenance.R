# 54_enzyme_controls/section_54e04_maintenance.R
# How do continuous DNMT1 rates compare with the original ordinal score?
# Unit: one published hexamer or one of the 4,096 scored octamers.
# Inputs: Adam et al. Data Set 1, 53d score arrays and 62's reduction-order check.
# Outputs: tables/dnmt1.tsv, maintenance_*.tsv, biochemical_scores.tsv.gz and oriented_scales.tsv.
# Working directory: research/R
# Rscript 54_enzyme_controls/section_54e04_maintenance.R

source("54_enzyme_controls/enzyme_inputs.R")
source("62_mixture_critique/strand_arithmetic.R")
archive <- file.path(source_data,"dnmt1.zip")
s <- read_preferences()
stopifnot(sha(archive)=="7546912a1086918eb28546770c98c3f9f71b79a865e81c36e29ce298129d17b2")
file <- unzip(archive,files="Data_Set_1.xlsx",exdir=tempdir())
stopifnot(sha(file)=="cd53dae69e7f44772e3ce49c5589940b1a6971388fdb148df6e91b336d7946af",
          identical(readxl::excel_sheets(file),"Tabelle1"))

# 1. Preserve the three substrate conditions and their SEM columns.
# Standardize the logarithm with a population denominator, then
# subtract the reverse-complement score on the same scale.
fields <- c("HM","OH","UM")
header <- readxl::read_excel(file,range="A1:G2",col_names=FALSE)
stopifnot(header[[1]][1]=="NNCGNN sequence",header[[2]][1]=="Rel. methylation rate",
    header[[5]][1]=="SEM (%)",all(unlist(header[2,-1])==rep(fields,2)))
d <- as.data.frame(readxl::read_excel(file,skip=2,col_names=c("hexamer",fields,paste0(fields,"_sem_pct"))))
d$hexamer <- gsub(" ","",d$hexamer,fixed=TRUE)
stopifnot(nrow(d)==256,setequal(d$hexamer,hexamers),all(as.matrix(d[-1])>0))
d <- d[match(hexamers,d$hexamer),]
d$rc <- hexamers[rc]
ranks <- data.frame(hexamer=hexamers)
for (field in fields) {
  rate <- d[[field]]
  ranks[[field]] <- rank(-rate)
  x <- log(rate)
  z <- (x-mean(x))/sqrt(mean((x-mean(x))^2))
  d[[paste0("log_z_",field)]] <- z
  d[[paste0("d_log_z_",field)]] <- z-z[rc]
}
ranks$HM_UM <- d$HM/d$UM
ranks$HM_OH <- d$HM/d$OH
print(ranks[match(c("TACGGA","TCCGTA","CTCGCG","CGCGAG"),hexamers),])
print(sapply(ranks[c("HM_UM","HM_OH")],function(x) c(mean=mean(x),min=min(x),max=max(x))))
write_precise(ranks,file.path(enzyme_tables,"maintenance_ranks.tsv"))
write_precise(d,file.path(enzyme_tables,"dnmt1.tsv"),digits=14L)
saveRDS(d,file.path(enzyme_tables,"maintenance_full.rds"))

# 2. Reconstruct the archived score export. Subtracting two
# independently standardized columns can give tiny nonzero differences
# at palindromes. Keep the historical signs here and isolate them
# explicitly in the directional hairpin count.
words <- s$words
opposite <- s$complement+1L
scores <- data.frame(index=seq_along(words)-1L,plus_word=words,minus_word=words[opposite],
                   reverse_index=opposite-1L,floor_flag=s$risk,palindrome=words==words[opposite])
keys <- dimnames(s$profiles)[[3]]
delta <- s$profiles["forward",,]-s$profiles["reverse",,]
ordered <- ordered_preferences()
delta[,colnames(ordered)] <- ordered
for (label in keys) {
  scores[[paste0("dyad_",label)]] <- s$profiles["primary",,label]
  if (label %in% keys[1:7]) {
    scores[[paste0("plus_",label)]] <- s$profiles["forward",,label]
    scores[[paste0("minus_",label)]] <- s$profiles["reverse",,label]
    scores[[paste0("difference_",label)]] <- delta[,label]
  }
}
scores$same <- abs(delta[,"A"])>=1 & sign(delta[,"A"])*delta[,"TM"]>=.5
scores$opposed <- abs(delta[,"A"])>=1 & sign(delta[,"A"])*delta[,"TM"]<= -.5
stopifnot(max(abs(delta+delta[opposite,]))<1e-10,max(abs(delta[,8:9]))<1e-12)
scale <- data.frame(score=keys[1:7],rms_strand_difference=sqrt(colMeans(delta[,1:7]^2)),
                    above_one=colSums(abs(delta[,1:7])>=1))
print(scale)
print(table(scores$palindrome,sign(scores$difference_A)))
write_precise(scores,file.path(enzyme_tables,"biochemical_scores.tsv.gz"),digits=12L)
write_precise(scale,file.path(enzyme_tables,"oriented_scales.tsv"))

# 3. Align the continuous rates to the same octamers. The second
# matrix compares signed differences, not mean preferences.
combined <- cbind(d[match(substr(words,2,7),hexamers),],scores)
for (tag in c("rates","differences")) {
  columns <- if (tag=="rates") c(fields,"plus_D1","minus_D1") else
                    c(paste0("d_log_z_",fields),paste0("difference_",c("D1","A","B","TM","TH","E1","E2")))
  correlations <- cor(combined[columns])
  print(round(correlations,4))
  write_precise(data.frame(score=columns,correlations),file.path(enzyme_tables,paste0("maintenance_",tag,".tsv")))
}
cat("Saved",nrow(d),"continuous scores in",enzyme_tables,"\n")
