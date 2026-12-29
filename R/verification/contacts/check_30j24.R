# Rscript verification/contacts/check_30j24.R
# Run replay_30j24.py in astra first. Require exact occurrence, assignment,
# decile, support, order and printed labels. Allow 1e-11 absolute for
# summarized floating areas, polyfit vs QR and decimal transfer. The new
# log tail is checked by scaled integration at 1e-9 on the log10 scale.
source("verification/contacts/compare.R")
v <- "verification/contacts"
tables <- "30_loops/tables"
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool/paper/Figure2_active_cis_loops")
arms <- fread(file.path(tables,"ac_grade_input.tsv.gz"),na.strings="NA")
signals <- fread(file.path(tables,"ac_signal_arms.tsv.gz"))
old <- fread(file.path(v,"30j2_old.tsv.gz"),na.strings="NA")
current <- fread(file.path(lab,"results/F2K_k27ac_contact_bins.csv"),na.strings=c("","NA"))
current_arms <- copy(arms[edition=="later_lab"])
current_arms[,significant := direction!="non_significant"]
keys <- c("chrom","start","end")
key <- c("loop_id",keys)
checks <- list()
merged <- fread(file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/merged_all_results.tsv"))
vc <- fread(file.path(tables,"adult_candidates.tsv.gz"))[historical==TRUE][order(cluster)]
vc[,loop_id:=old_id]
vc[,logFC:=old_fc]
checks$ids <- check_columns(vc,merged,"old merged component IDs",fields=c("loop_id","chr1","start1","end1",
                 "chr2","start2","end2","resolution","logFC"),tolerance=1e-11,
                 exact=c("start1","end1","start2","end2","resolution"))
stopifnot(nrow(vc)==uniqueN(vc$cluster),uniqueN(vc$old_id)<nrow(vc))
diagnosis <- arms[edition=="mariner",.(cluster,anchor,chrom,start,end,loop_id,
                initial_label=paste0("loop_",cluster+1L))]
diagnosis[,disagreed:=loop_id!=initial_label]
print(diagnosis[,.(records=.N,changed=sum(disagreed))])
print(diagnosis[disagreed==TRUE][1])
checks$read <- check_columns(signals,fread(file.path(v,"30j2_decoder.tsv.gz")),
                             "default and exact BigWig queries",keys,tolerance=1e-11)
checks$current <- check_columns(current_arms,current,"current occurrence order",tolerance=1e-11,
                                  exact=c("start","end"))
checks$mariner <- check_columns(arms[edition=="mariner"],old,"earlier VC recreation",key,
                                  tolerance=1e-11,exact=c("anchor","peak_row"))
previous <- fread("../reviews/audit_contacts/anchor_checks/assignments.tsv.gz",na.strings=c("","NA"))
for (version in c("earlier","earlier_wide")) {
    column <- if (version=="earlier") "as_staged" else "full_bed"
    checks[[version]] <- check_columns(arms[edition==version],
        previous[,.(loop_id,chrom,start,end,logFC,k27ac_fold=get(column))],
        paste(version,"from audit"),key,tolerance=1e-11)
}

# Every point, quantile interval, clipping flag and fitted line under
# the independent old/new inputs plus the alternative R input populations.
points <- fread(file.path(tables,"ac_grade_points.tsv.gz"))
ref <- fread(file.path(v,"30j3_points.tsv.gz"))
by_panel <- c("edition","x_axis")
checks$points <- check_columns(points,ref,"all plotting coordinates",c(by_panel,key),
                               tolerance=1e-11,exact=c("decile","visible"))
groups <- fread(file.path(tables,"ac_deciles.tsv"))
checks$groups <- check_columns(groups,fread(file.path(v,"30j3_grades.tsv")),"all panel deciles",
                   c(by_panel,"decile"),tolerance=1e-11,exact=c("n","shown"))
for (axis in c("bigwig","diffbind","delta_fold")) {
    stored <- fread(file.path(lab,"results",paste0("F2K_grade_",axis,".csv")))
    checks[[axis]] <- check_columns(groups[edition=="later_lab" & x_axis==axis],stored,
         paste("original CSV",axis),fields=c("x_axis","xm","ym","lo","hi"),tolerance=1e-11)
}
fit <- fread(file.path(tables,"ac_gradient_fits.tsv"))
labels <- fread(file.path(tables,"ac_labels.tsv"),colClasses=c(reported="character",t_tail="character"))
fit[,reported := labels[fit,on=by_panel,reported]]
reference <- fread(file.path(v,"30j3_labels.tsv"),colClasses=c(reported="character"))
checks$fits <- check_columns(fit,reference,"original plotting functions",by_panel,
                             tolerance=1e-11,exact=c("n","shown"))
scaled_tail <- function(t,df) {
    # Compute 2*integral of t density beyond t, shifting and scaling
    # the interval so the integrand decreases on a roughly unit scale.
    base <- dt(t,df,log=TRUE)
    after <- function(s) exp(dt(t+s/t,df,log=TRUE)-base)
    area <- integrate(after,0,Inf,abs.tol=1e-12,rel.tol=1e-12)
    (log(2)+base+log(area$value)-log(t))/log(10)
}
test <- labels[,.(edition,x_axis,log10_t=mapply(scaled_tail,t_stat,degrees))]
checks$tail <- check_columns(labels,test,"scaled Student t integral",by_panel,tolerance=1e-9)

# Recover what each release actually printed. The earliest paper layout's
# n and rounded rho are in the README. Its source and CSV are not present.
record <- paste(readLines("../paper/sources/2E_README.txt"),collapse=" ")
figures <- file.path(lab,"figures")
qc <- file.path(lab,"results/qc_renders")
pdf_text <- function(path) {
    result <- system2("pdftotext",c("-layout",path,"-"),stdout=TRUE)
    gsub("[[:space:]]+"," ",paste(result,collapse=" "))
}
for (version in c("mariner","earlier")) {
    row <- labels[edition==version & x_axis=="delta_fold"]
    stopifnot(grepl(sprintf("ρ = %.3f",row$rho),record,fixed=TRUE),
              grepl(paste("n =",format(row$n,big.mark=",")),record,fixed=TRUE))
}
for (axis in c("bigwig","diffbind","delta_fold")) {
    row <- labels[edition=="later_lab" & x_axis==axis]
    stem <- if (axis=="delta_fold") "F2K_delta_k27ac_scatter.pdf" else "F2K_k27ac_contact_scatter.pdf"
    pdf <- pdf_text(file.path(qc,stem))
    displayed <- sprintf("ρ=%.3f (p=%s), n=%s",row$rho,row$reported,format(row$n,big.mark=","))
    stopifnot(grepl(displayed,pdf,fixed=TRUE))
    cat(stem,displayed,"\n")
}
page <- pdf_text(file.path(figures,"F2D_k27ac_loop_scatter.pdf"))
stopifnot(grepl(sprintf("ρ = %.3f",row$rho),page,fixed=TRUE),
          grepl(paste("n =",format(row$n,big.mark=",")),page,fixed=TRUE),
          grepl("p < 10",page,fixed=TRUE),row$log10_t< -300,row$log10_old< -300)
write_comparisons(checks,"30j24.tsv")
