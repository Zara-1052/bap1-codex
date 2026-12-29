# Rscript verification/rna/check_65ge09_12.R in mariner_env from research/R.
source("verification/rna/exposure_checks.R")
checks <- list()
for (file in c("updated_gst.tsv","gst_confirmed.tsv","gst_genes.tsv.gz","gst_pools.tsv")) {
  checks[[file]] <- compare_local(file,y=read4(file,coordinates),tol=1e-10)
}
omissions <- read_local("restored_omissions.tsv")
omissions$outcome <- ifelse(omissions$outcome=="new_joint","edge_opposed",omissions$outcome)
source <- updated_check("deletions.tsv")
reference <- source[source$branch=="restored",setdiff(names(source),"branch")]
checks$omissions <- compare_local("all restored genome omissions",omissions,reference,tol=1e-10)
n_before <- sum(source$branch=="release")
ref <- updated_check("strata.tsv.gz")
ref <- ref[ref$measurement>n_before,]
strata <- subset(read_local("restored_strata.tsv.gz"),active)
strata$measurement <- n_before+match(paste(strata$version,strata$omitted),
       paste(rep(c("all","original","restored"),each=20),omissions$omitted))
checks$weights <- compare_local("all restored weights and counts",strata,ref)
# Independent genomic membership with the one-based inclusive peak
# compared to the GTF-corrected endpoint of its assigned symbol.
old <- read_local("eligibility_analyzed.tsv.gz")
current <- read_local("restored_assignments.rds")
extra <- updated_check("peak_members.tsv.gz")
i <- match(extra$SYMBOL,current$gene)
hit <- which(!is.na(i) & extra$clean & extra$seqnames==current$chrom[i] &
                 extra$start<=current$end[i] & extra$end>current$start[i])
records <- read_local("peak_members.tsv.gz")
source_ids <- records$input_row[hit]
links <- read_local("restored_links.tsv.gz")
ours <- links$peak_row[links$same & links$valid]
checks$assigned <- compare_sheet(data.frame(id=sort(ours)),data.frame(id=sort(source_ids)),
                                "restored local peak identities")
n <- tabulate(i[hit],nrow(current))
gain <- tabulate(i[hit][extra$gain[hit]],nrow(current))>0
checks$all <- compare_sheet(data.frame(gene=current$gene,n=current$n_local_clean,gain=current$gain_local_new),
       data.frame(gene=old$gene,n,gain),"all 15348 genes including no local assignment")
changed <- read_local("endpoint_changes.tsv")
stopifnot(identical(changed$gene[changed$local_changed],"Slx1b"),
          identical(changed$gene[changed$call_changed],"Jpt1"),
          !any(changed$old_gain!=changed$new_gain))
# Reconstruct the plotted contrasts independently from the released
# gene-level interval file, then compare the four matched differences.
figure <- "65_gst_exposure/figures"
genes <- read4("gst_genes.tsv.gz",coordinates)
x <- genes$gain_local_new
checks$bars <- compare_local("figure A",read4("genes.tsv",figure),
   data.frame(n=c(sum(x),sum(!x)),selected=c(sum(genes$new_joint[x]),sum(genes$new_joint[!x])),
      rate=100*c(mean(genes$new_joint[x]),mean(genes$new_joint[!x]))))
checks$odds <- compare_local("figure B",read4("odds.tsv",figure),
      read4("gst_confirmed.tsv",coordinates)[c(1,3),],tol=1e-10)
labels <- c("mc","hmc","modc")
chrom <- read4("chromosome_intervals.tsv",figure)
checks$means <- compare_local("figure C",chrom,
     do.call(rbind,lapply(labels,function(label) {
       value <- genes[[paste0(label,"_delta")]]
       diff <- function(index) mean(value[index & x])-mean(value[index & !x])
       estimates <- vapply(autosomes,function(chr) diff(genes$chrom!=chr),numeric(1))
       half <- qt(.975,18)*sd(estimates)*18/sqrt(19)
       mean <- diff(rep(TRUE,length(x)))
       data.frame(gap=mean,lo=mean-half,hi=mean+half)
     })),tol=1e-10)
pairs <- read4("gst_pools.tsv",coordinates)
checks$paired <- compare_local("figure D intervals",read4("pool_intervals.tsv",figure),pairs,tol=1e-10)
points <- read4("contrasts.tsv",figure)
checks$dots <- compare_local("figure D points",points,
    data.frame(mark=rep(labels,each=4L),pair=rep(c("F1","F2","M1","M2"),3),
               contrast_new=as.numeric(t(as.matrix(pairs[c("F1","F2","M1","M2")])))),keys=c("mark","pair"),tol=1e-10)
finish_gst(checks,"e09_12")
