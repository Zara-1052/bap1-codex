# Rscript verification/external/check_54gi.R
# Discrete fields are exact. Retention is an integer quotient.
source("verification/core/compare.R")
tables <- "54_tissue/tables"
old <- "../investigations/sequence/results"
checks <- list()
hits <- read_tsv(file.path(tables,"gu_first_hits.tsv"))
known <- data.table::fread(text=paste(readLines("../logs/seq_gu_control_probe.log")[4:7],collapse="\n"),
                            header=FALSE,sep="\t",data.table=FALSE,col.names=names(hits))
checks$initial <- compare_tables(hits,known,"initial")
qc <- subset(read_tsv(file.path(tables,"gu_first_cg.tsv")),name=="plasmid_puc19c")
stopifnot(nrow(qc)==85L,sum(qc$retained)==56L,length(unique(qc$spot))==4L)
a <- read_tsv(file.path(tables,"gu_first_exports.tsv"))
b <- read_tsv(file.path(old,"control_check_2.tsv"))
b$scored_directly <- b$python_direct
checks$direct <- compare_tables(a,b[names(a)],"direct","run")
for (name in c("calls","reports","alternative","same")) {
  file <- paste0("bismark_2_",name,".tsv",if (name=="calls") ".gz" else "")
  key <- c("run",switch(name,calls=c("spot","mate","cycle"),reports=NULL,
                       same=c("name","status"),alternative=c("method_name","name")))
  checks[[name]] <- compare_tables(file.path(tables,file),file.path(old,file),name,key,
            if (name=="alternative") "fraction" else character(),atol=1e-15)
}
linear <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence/controls_linear/controls.fa")
stopifnot(digest::digest(file=linear,algo="sha256")==
          digest::digest(file="54_tissue/bismark/candidate/linear/controls.fa",algo="sha256"))
print(read_tsv(file.path(tables,"bismark_2_candidate_agreement.tsv")))
save_comparison(do.call(rbind,checks),"verification/external/54gi.tsv")
