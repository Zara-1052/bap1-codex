# Rscript verification/rna/check_65gd09.R in mariner_env from research/R.
source("verification/rna/release_checks.R")
source_gene <- function(version) read_source(file.path(assignments_folder,version),
                       "74_measured_gene_universe_corrected.tsv")
feb <- source_gene("H1")
aug <- source_gene("H5")
a <- read_source(local_folder,"local_genes_feb_lab.tsv.gz")
b <- read_source(local_folder,"local_genes_aug.tsv.gz")
votes <- function(x,y,type) {
  data.frame(label=type,february=nrow(x),august=nrow(y),both=length(intersect(x$gene,y$gene)),
             february_only=length(setdiff(x$gene,y$gene)),august_only=length(setdiff(y$gene,x$gene)))
}
populations <- rbind(votes(feb,aug,"assigned"),votes(a,b,"local"))
checks <- list()
checks$selection <- release_check("both universe counts",release_table("common_gene_counts.tsv"),populations)
display <- read4("release_odds.tsv","65_gst_runs/figures")
same <- intersect(feb$gene,aug$gene)
stopifnot(setequal(source_gene("H4")$gene,same))
for (flag in c("GST_nearest_gain","GST_any_gain")) {
  records <- lapply(list(feb,subset(feb,gene %in% same),subset(aug,gene %in% same),aug),function(d) {
     x <- d[[flag]]
     y <- d$cg_coordination
     table <- table(factor(x,levels=c(TRUE,FALSE)),factor(y,levels=c(TRUE,FALSE)))
     test <- fisher.test(table)
     data.frame(odds=unname(test$estimate),lo=test$conf.int[1],hi=test$conf.int[2],
        n=nrow(d),gain_joint=table[1,1],gain_n=sum(table[1,]),rest_joint=table[2,1],rest_n=sum(table[2,]),
        excludes_one=test$conf.int[1]>1 | test$conf.int[2]<1)
  })
  code <- if (flag=="GST_nearest_gain") "A " else "B "
  checks[[code]] <- release_check(paste("assigned",flag),display[startsWith(display$panel,code),],
                                do.call(rbind,records))
}
labels <- c("feb_lab","feb_lab_restricted_to_aug_local","aug_restricted_to_feb_local","aug")
for (method in c("all","n_local_clean+width_bp+corrected_sites")) {
  reference <- do.call(rbind,lapply(labels,function(label) {
    folder <- if (label=="aug_restricted_to_feb_local") file.path(reference_root,"common_gst") else old_d
    file <- paste0("local_gst_",label,".tsv")
    x <- read_source(folder,file)
    y <- x[x$method==method,]
    data.frame(n=y$gain_n+y$rest_n,gain_n=y$gain_n,rest_n=y$rest_n,gain_joint=y$gain_joint,
           rest_joint=y$rest_joint,odds=y$odds,lo=y$odds_low,hi=y$odds_high)
  }))
  code <- if (method=="all") "C " else "D "
  checks[[code]] <- release_check(method,display[startsWith(display$panel,code),],reference,tol=1e-10)
}
rates <- release_table("release_changes.tsv")
stopifnot(all(round(rates$log_OR_drop_pct)==c(44,34,30,16)))
changed <- release_table("log_odds_changes.tsv")
stopifnot(all(round(changed$restriction_share,2)==.57))
early <- subset(a,!gene %in% b$gene)
stopifnot(nrow(early)==7157,sum(early$gain_local)==20,sum(early$new_joint)==2027,
          sum(early$gain_local & early$new_joint)==10)
finish_gst(checks,"d09")
