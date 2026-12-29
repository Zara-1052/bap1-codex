# verification/chromatin/check_29_report.R
# Which exact memberships give the H3K27me3 and RNA counts in the report?
# Unit    one summit, or one uniquely assigned gene
# Inputs  29r adult site table, 29_visibility and 29_residue results
# Outputs verification/chromatin/report/ summary, provenance and counted memberships
# From research/R in mariner_env run
# Rscript verification/chromatin/check_29_report.R
# For the earlier supplied-endpoint check set BAP1_PC_REPORT_MODE=retained.

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
mode <- match.arg(Sys.getenv("BAP1_PC_REPORT_MODE","connected"),c("connected","retained"))
out <- file.path("verification/chromatin/report",mode)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
reference <- "../investigations/polycomb/results"
paths <- c(sites="29_raw/tables/precision/raw_adult_site_map30.tsv.gz",
           endpoints="29_visibility/tables/endpoint_mask_sites.tsv.gz",
           genes="29_residue/tables/residue_genes_initial_locations.tsv")
if (mode=="retained") paths[2:3] <- file.path(reference,basename(paths[2:3]))
receipts <- data.table(table=names(paths),path=paths,regenerated=!startsWith(paths,reference),
            sha256=vapply(paths,function(p)digest::digest(file=p,algo="sha256"),""))
print(receipts[,.(table,path,regenerated)])
write_precise(receipts,file.path(out,"inputs.tsv"))
observed <- function(group,hit) {
  stopifnot(is.logical(group),is.logical(hit),!anyNA(group),!anyNA(hit),length(group)==length(hit))
  c(sum(group & hit),sum(group),sum(!group & hit),sum(!group))
}

# 1. Check nominal calls and majority intersections before any summary ----
all <- fread(paths[["sites"]])
stopifnot(nrow(all)==9132L,!anyDuplicated(all$landmark))
x <- all[primary==TRUE]
stopifnot(nrow(x)==4752L,!any(x$epi_me3),identical(x$epi_me3_mut,x$new_site))
gain <- x$FDR<.05 & x$logFC>0 & !is.na(x$FDR)
loss <- x$FDR<.05 & x$logFC<0 & !is.na(x$FDR)
stopifnot(identical(gain,x$gain),identical(loss,x$loss))
totals <- x[,.(gains=sum(gain),losses=sum(loss),untested=sum(untested),gain_below=sum(gain_below),
                new_sites=sum(new_site),gain_and_new=sum(gain & new_site))]
stopifnot(all(as.numeric(totals)==c(1897,13,82,1685,54,53)))
all_sites <- observed(x$top,x$new_site)
held <- observed(x$top[x$held],x$new_site[x$held])
stopifnot(all(all_sites==c(41L,694L,13L,4058L)),all(held==c(6L,115L,5L,730L)))

# 2. Keep the original significance labels at the paired alignment benchmark ----
mapped <- fread(paths[["endpoints"]])
i <- match(x$landmark,mapped$landmark)
stopifnot(!anyNA(i),!anyDuplicated(mapped$landmark),length(i)==nrow(mapped),
          all(x$chrom==mapped$chrom[i]),all(x$start==mapped$start[i]),all(x$end==mapped$end[i]),
          all(x$gain_below==mapped$gain_below[i]))
x[,full_reference_mutant:=mapped$full_mut[i]]
x[,remains_below:=gain_below & full_reference_mutant<1]
stopifnot(sum(x$remains_below)==1678L)
totals[,gain_still_below:=sum(x$remains_below)]
write_precise(x[,.(landmark,chrom,start,end,held,top,new_site,gain,loss,untested,gain_below,
                  full_reference_mutant,remains_below)],file.path(out,"peak_membership.tsv.gz"))

# 3. Test the 760-gene crosswalk, response definition and RNA overlap ----
genes <- fread(paths[["genes"]])
index <- match(genes$landmark,x$landmark)
stopifnot(!anyDuplicated(genes$ensembl),!anyDuplicated(genes$landmark),!anyNA(index),
          all(x$center[index]==genes$center),all(x$gain[index]==genes$gain),all(x$below[index]==genes$below))
active <- !is.na(genes$confirmed) & genes$confirmed=="higher"
changed <- !is.na(genes$adult_genotype_q) & genes$adult_genotype_q<.05 & genes$adult_genotype_change<0
stopifnot(identical(changed,genes$adult_genotype_down))
rna <- observed(active,changed)
below <- observed(active,genes$below)
stopifnot(all(rna==c(35,44,213,716)),all(below==c(44,44,676,716)),sum(genes$gain & active)==21L)
totals[,active_gain:=sum(genes$gain & active)]
table <- as.data.table(rbind(all_sites,held,rna,below),keep.rownames="population")
setnames(table,c("population","events_selected","selected","events_other","other"))
print(table)
print(totals)
write_precise(genes[,.(landmark,ensembl,chrom,center,confirmed,adult_genotype_q,adult_genotype_change,
             adult_genotype_down,below,gain)],file.path(out,"gene_membership.tsv"))
write_precise(table,file.path(out,"cells.tsv"))
write_precise(totals,file.path(out,"totals.tsv"))
cat("All polycomb() report counts verified in",mode,"mode\n")
