# 54_enzyme_controls/section_54e01_reference_slopes.R
# Which column of the deposited cellular rates corresponds to the published plot?
# Unit: a six-base word centered on CG and its reverse complement.
# Inputs: retained Ravichandran slopes.txt and the 26 signed endpoint labels transcribed in tet_panel.py.
# Outputs: tables/tet_panel.tsv, source_rates.rds, displayed_endpoints.tsv and orientation_summary.tsv.
# Working directory: research/R
# Rscript 54_enzyme_controls/section_54e01_reference_slopes.R

source("54_enzyme_controls/enzyme_inputs.R")
dir.create(enzyme_tables,recursive=TRUE,showWarnings=FALSE)
file <- file.path(source_data,"tet/slopes.txt")
stopifnot(sha(file)=="ee8a0c6f5956944e73e8c67f699e27db9f402006b6f96c9cb855e36117e2bca3")
raw <- read.delim(file,row.names=1,check.names=FALSE)
stopifnot(all(rownames(raw)==raw$Motif),setequal(raw$Motif,hexamers),all(is.finite(as.matrix(raw[-1]))))
rates <- raw[hexamers,-1]
saveRDS(rates,file.path(enzyme_tables,"source_rates.rds"))

# 1. These are the visible labels in Figure 6A. Require position,
# motif and signed rate to agree, leaving the middle ranks unscored.
visible <- data.frame(rank=c(1:16,247:256),hexamer=c(
   "CACGTC","GACGTC","CACGTG","GACGTG","CACGAG","TACGTC","GACGAG","GACGAT",
   "TACGTG","CACGGT","GACGGT","CACGTA","GACGTA","CCCGTC","GCCGTG","CACGAC",
   "TGCGCA","ATCGCC","TTCGCA","TTCGCC","TTCGCT","AGCGCA","GGCGCC","GGCGCG","CGCGCG","ATCGCG"),
   slope=-c(1.83,1.80,1.76,1.75,1.75,1.74,1.73,1.71,1.67,1.66,1.65,1.63,1.61,1.60,1.59,1.59,
             .23,.22,.21,.21,.21,.20,.18,.17,.02,.01))
endpoints <- do.call(rbind,lapply(names(rates),function(name) {
  ix <- order(rates[[name]],hexamers,method="radix")[visible$rank]
  data.frame(column=name,visible,observed=hexamers[ix],rate=rates[[name]][ix],
       matched=visible$hexamer==hexamers[ix] & round(rates[[name]][ix],2)==visible$slope)
}))
match_counts <- tapply(endpoints$matched,endpoints$column,sum)
print(match_counts)
stopifnot(identical(names(match_counts)[match_counts==26],"non_CGI_84"))

# 2. Report a positive number for a faster loss of bisulfite
# protection. The core rule is MCGW, M = A/C and W = A/T.
# Select each asymmetric pair once, in the qualifying orientation.
loss <- -rates$non_CGI_84
difference <- mcgw-mcgw[rc]
rank <- rank(raw$non_CGI_84,ties.method="first")[match(hexamers,raw$Motif)]
stopifnot(all(loss>0),sum(difference==1L)==48L,sum(mcgw==1 & mcgw[rc]==1)==16L)
panel <- data.frame(hexamer=hexamers,rc=hexamers[rc],mcgw,mcgw_minus_rc=difference,
       loss_pp_per_h=loss,loss_minus_rc_pp_per_h=loss-loss[rc],loss_rank=rank,
       source_non_CGI_84=rates$non_CGI_84,source_non_CGI_72=rates$non_CGI_72,
       source_non_CGI_Dec=rates$non_CGI_Dec)
summary <- list()
for (name in c("non_CGI_84","non_CGI_72","non_CGI_Dec")) for (core in c("all","ACGA","CCGA","CCGT")) {
  ok <- difference==1 & (core=="all" | substr(hexamers,2,5)==core)
  gap <- (rates[[name]][rc]-rates[[name]])[ok]
  summary[[length(summary)+1L]] <- data.frame(column=name,core,n=length(gap),positive=sum(gap>0),
                       mean=mean(gap),min=min(gap),max=max(gap))
}
print(do.call(rbind,summary))
write_precise(endpoints,file.path(enzyme_tables,"displayed_endpoints.tsv"))
write_precise(do.call(rbind,summary),file.path(enzyme_tables,"orientation_summary.tsv"))
write_precise(panel,file.path(enzyme_tables,"tet_panel.tsv"))
cat(nrow(panel),"oriented motifs in",enzyme_tables,"\n")
