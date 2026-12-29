# Rscript verification/contacts/check_92a.R
source("verification/contacts/compare.R")
audit <- "../reviews/opus_audit/code_main"
up <- "../reviews/opus_audit/upstream"
out <- "92_provenance/tables"
get <- function(f) fread(file.path(out,f))
prior <- function(f) fread(file.path(audit,"results",f))
checks <- list()
# Integer counts, coordinates and multiplicities exact. Ratios have one
# division and are compared to 1e-15 absolute for decimal serialization.
fixed <- get("validation_fixed.tsv")
half <- get("half_pairs.tsv")
chr19 <- get("validation_chr19.tsv")
checks$fixed <- check_columns(fixed,prior("validation_fixed_vs_reference.tsv"),"restored fragments",keys="library")
checks$half <- check_columns(half,prior("half_pairs_check.tsv"),"initial orientation test",keys="library",
             tolerance=1e-15,exact=c("astra_all_pairs","astra_fwd_r1","opus_rows","opus_q30","astra_fwd_r1_q30_pairmin"))
checks$membership <- check_columns(half,prior("validation_opus_vs_astra.tsv"),"membership and orientation",
             keys="library",tolerance=1e-15,exact=c("opus_rows","astra_rows"))
checks$ranks <- check_columns(get("half_ranks.tsv"),prior("half_selection_bias.tsv"),"inferred copies",keys=c("library","set"),
             tolerance=1e-15,exact=c("n","median_span"))
a <- fread(file.path(audit,"verify/results/parquet_chr19_counts.tsv"))
checks$chr19 <- check_columns(chr19[library %in% a$library],a,"named early histone matches",keys="library",
             tolerance=1e-15,exact=c("opus_chr19","ref_chr19","opus_rows","ref_rows"))
v <- fread(file.path(up,"verify/results/retention_chr19.tsv"))
v[,library:=sub("[.]parquet$","",parquet)]
checks$retention <- check_columns(chr19,v[,.(library,opus_chr19=P_parquet_chr19,opus_rows=P_parquet_all,
                          frac_chr19=P_over_C)],"all 32 positive-sign sets",keys="library",tolerance=1e-15,
                          exact=c("opus_chr19","opus_rows"))
x <- get("tlen_chr19.tsv")
x[,meanspan:=as.numeric(sprintf("%.6g",meanspan))]
for (id in unique(x$library)) {
    log <- readLines(file.path(audit,"verify/logs",paste0("bam_tlen_halves_",id,"_chr19.log")))
    y <- rbindlist(lapply(c("neg","pos"),function(s) {
        lines <- strsplit(grep(paste0("^(eq|len|mapq|n) ",s," "),log,value=TRUE)," ")
        lookup <- setNames(as.numeric(vapply(lines,"[","",4L)),vapply(lines,"[","",3L))
        summary <- strsplit(grep(paste0("^n ",s," "),log,value=TRUE)," ")[[1]]
        data.table(direction=s,n=as.integer(summary[3]),meanspan=as.numeric(summary[5]),
          eqpos=lookup["eqpos"],diffpos=lookup["diffpos"],lt120=lookup["lt120"],
          length120to250=lookup["120to250"],gt250=lookup["gt250"],q30=lookup["q30"],qlt30=lookup["qlt30"])
    }))
    checks[[id]] <- check_columns(x[library==id],y,paste(id,"TLEN and length"),keys="direction")
}
checks$mut4 <- check_columns(get("tlen_three.tsv"),data.table(positive=727987,negative=729750,zero=0),
              "first three chromosomes")
p <- get("overlay_unreadable.tsv")
p[,fraction:=round(fraction,4)]
checks$mask <- check_columns(p,data.table(ovl=rep(c("down","up"),each=2),genotype=c("ctrl","mut"),
                  fraction=c(.0019,.0019,.0017,.0018)),"overlay masks",keys=c("ovl","genotype"))
checks$spot <- check_columns(fixed[library %in% c("H2AK119ubEarlyMut4","RING1B_260810_2_mut")],
    data.table(library=c("H2AK119ubEarlyMut4","RING1B_260810_2_mut"),fixed_rows=c(6722356,22663832),
               fixed_q30=c(6352017,21588787),multiset_equal=TRUE),"two verifier probes",keys="library")
write_comparisons(checks,"92a.tsv")
