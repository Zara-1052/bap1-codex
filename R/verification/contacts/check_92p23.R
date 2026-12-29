# Rscript verification/contacts/check_92p23.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/markers"
u <- "../reviews/opus_audit/provenance/logs"
x <- fread(file.path(d,"bam_counts.tsv"))
log <- unlist(lapply(c("bam_markers_h2az.log","bam_markers_h2az_mut.log"),function(f)
          grep("^sorted_",readLines(file.path(u,f)),value=TRUE)))
a <- fread(text=paste(log,collapse="\n"),header=FALSE,col.names=c("bam","fp","bg","fp_ratio","bap1_del","bap1_flank","bap1_ratio"))
x[,`:=`(fp_ratio=as.numeric(sprintf("%.2f",fp_ratio)),bap1_ratio=as.numeric(sprintf("%.3f",bap1_ratio)))]
checks <- list(check_columns(x,a,"H2A.Z family reads",keys="bam"))
extra <- readLines(file.path(u,"h2az_ctrl5_bap1_check.log"))
m <- t(vapply(strsplit(extra," "),function(row) as.integer(sub(".*=","",row[2:4])),integer(3)))
b <- data.table(replicate=1:5,all_reads_del=m[,1],bap1_del=m[,2],all_flank=m[,3])
checks$extra <- check_columns(x[assay=="H2AZ" & genotype=="ctrl"],b,
                      "all reads at target and flanks",keys="replicate")
z <- fread(file.path(d,"dose_tests.tsv"))[reference=="as_recorded"]
z[,`:=`(p=round(p,3),ratio=round(ratio,3),observed_ratio=round(observed_ratio,3))]
checks$doses <- check_columns(z,data.table(assay=rep(c("H2AK119ub","H2AZ"),each=3),
             model=rep(c("ctrl","mut","middle"),2),ratio=c(.992,.193,.592,.211,.028,.119),
             p=c(.364,.100,.255,.108,.016,.064),observed_ratio=rep(c(.433,.233),each=3),
             hits=rep(c(11,14),each=3),total=rep(c(55,118),each=3)),"reference fractions",keys=c("assay","model"))
checks$tails <- check_columns(z[,.(low=signif(lower[model=="ctrl"],3),high=signif(upper[model=="mut"],3),
          lo_middle=round(lower[model=="middle"],3),hi_middle=round(upper[model=="middle"],3)),by=assay],
          data.table(assay=c("H2AK119ub","H2AZ"),low=c(6.66e-3,.704),high=c(1.89e-2,8.31e-9),
              lo_middle=c(.222,.991),hi_middle=c(.863,.020)),"binomial tail displays",keys="assay")
write_comparisons(checks,"92p23.tsv")
