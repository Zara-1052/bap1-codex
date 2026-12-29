# Rscript verification/contacts/check_31l23.R
# Exact displayed selection, histogram and labels. Floating differences
# up to 1e-12 allow for decimal input and log transforms. Different PDF
# fonts and raster point positions are outside this comparison.
source("verification/contacts/compare.R")
source("shared/formats.R")
panels <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool/paper")
chapter <- "31_panels/tables/homer"
a <- file.path(panels,"Figure1_domain_remodeling")
b <- file.path(panels,"Figure2_active_cis_loops")
s <- file.path(panels,"Supplementary/S1_data_quality_compartments")
checks <- list()
bins <- fread(file.path(chapter,"display_bins.tsv.gz"))
counts <- fread(file.path(chapter,"plotted_counts.tsv"))
loops <- fread(file.path(chapter,"display_loops.tsv.gz"))
domains <- fread(file.path(chapter,"display_domains.tsv"))
versions <- file.path(c(a,b,s,s),c("Figure1_plot.ipynb","Figure2_plot.ipynb","S1_plot.ipynb","pc1_volcano_switch.py"))
print(data.table(file=versions,hash=vapply(versions,function(p) digest::digest(file=p,algo="sha256"),"")))
text <- function(path) paste(system2("pdftotext",c(path,"-"),stdout=TRUE),collapse=" ")
volcano <- text(file.path(s,"panels/S1_pc1_volcano.pdf"))
scores <- text(file.path(s,"panels/S1_replicate_PCA.pdf"))
earlier <- text(file.path(s,"panels/S1_pc1_wt_vs_ko_P13.pdf"))
main <- text(file.path(a,"figures/F1B_pc1_ctrl_vs_cko.pdf"))
np <- reticulate::import("numpy",convert=FALSE)
for (tp in c("P13","adult")) {
    source <- fread(file.path(s,"results",paste0("S1_pc1_diff_",tp,".csv")))
    z <- bins[age==tp]
    true <- source[,.(chrom,start,pc1_ctrl,pc1_mut,dPC1,padj,call=sig,flip,
            toward=ifelse(!sig,"NS",ifelse(dPC1>0,"A","B")),neglog10q=-log10(pmax(padj,1e-300)))]
    checks[[tp]] <- check_columns(z,true,tp,tolerance=1e-12,exact=c("start","padj"))
    r <- cor(source$pc1_ctrl,source$pc1_mut)
    line <- if (tp=="adult") main else earlier
    stopifnot(grepl(sprintf("R² = %.2f",r^2),line,fixed=TRUE),
              grepl(sprintf("switches (%.1f%%)",100*mean(source$flip)),line,fixed=TRUE))
    displayed <- counts[age==tp]
    for (n in c(displayed$n,displayed$toward_A,displayed$toward_B)) {
        stopifnot(grepl(format(n,big.mark=","),volcano,fixed=TRUE))
    }
    if (tp=="P13") {
        computed <- fread(file.path(chapter,"earlier_histogram.tsv"))
        hist <- reticulate::py_to_r(np$histogram(np$array(source$dPC1),bins=80L))
        checks$hist <- check_columns(computed,list(n=as.vector(hist[[1]]),left=head(as.vector(hist[[2]]),-1L),
                   right=tail(as.vector(hist[[2]]),-1L)),"earlier P13 histogram",tolerance=1e-12,exact="n")
    }
}
variance <- fread(file.path(chapter,"display_variance.tsv"))
for (axis in 1:2) for (value in variance[[paste0("PC",axis,"_var_printed")]]) {
    stopifnot(grepl(sprintf("Principal Component %d (%d%%)",axis,value),scores,fixed=TRUE))
}
tab <- fread(file.path(a,"results/f1_tad_pc1.csv"))
prior <- tab[,.(id=TAD_name,chrom=seqnames,start,end,difference=dIR,q=p_adj,category,
                   neglog10q=-log10(pmax(p_adj,1e-300)))]
checks$domains <- check_columns(domains,prior,"1D domain panel",keys=c("chrom","start","end"),tolerance=1e-12)
for (version in c("dec19","later_lab")) {
    file <- if (version=="later_lab") file.path(b,"results/F2A_loop_volcano.csv") else
         "31_panels/historical/staging/dec19/F2A_loop_volcano.tsv.gz"
    table <- fread(file)
    table[,neglog10q:=-log10(pmax(FDR,1e-300))]
    table[,visible:=abs(logFC)<=1.06*max(abs(logFC[significant])) & neglog10q<=1.05*max(neglog10q[significant])]
    checks[[version]] <- check_columns(loops[edition==version],table,paste("2A loops",version),
                  tolerance=1e-12,exact=c("start1","end1","start2","end2"))
}
loop_text <- text(file.path(b,"figures/F2A_loop_volcano.pdf"))
domain_text <- text(file.path(a,"figures/F1D_tad_inclusion_volcano.pdf"))
for (n in c(38055,2925,4133,30997)) stopifnot(grepl(as.character(n),loop_text,fixed=TRUE))
for (n in c(4709,955,182,3572)) stopifnot(grepl(as.character(n),domain_text,fixed=TRUE))

# Check only the membership calculation recorded in the archived
# pending APA note. The later lab BEDPEs are from a different selection.
cases <- fread("30_loops/tables/pileup_candidates.tsv.gz")
support <- fread("30_loops/tables/pileup_population.tsv")
record <- paste(readLines("../paper/revision/2E_README.txt"),collapse=" ")
old <- support[rule=="historical" & age=="adult"]
stopifnot(grepl(sprintf("n = %s / %s",format(old[set=="gained",included],big.mark=","),
                 format(old[set=="lost",included],big.mark=",")),record,fixed=TRUE))
for (tp in c("P13","adult")) {
    path <- if (tp=="adult") "apa_coolpuppy" else "apa_coolpuppy_P13"
    meta <- fread(file.path(b,"results",path,"apa_n.csv"))
    for (type in c("gained","lost")) {
        newer <- file.path(dirname(panels),"edger_differential/loops_edger/results/apa",
                            paste0("loops_",type,"_",tp,"_3x3.bedpe"))
        cols <- c("chr1","start1","end1","chr2","start2","end2")
        ref <- fread(newer,header=FALSE,col.names=cols)
        d <- cases[set==type & age==tp & rule=="lab"]
        checks[[paste(tp,type)]] <- check_columns(d,ref,paste(tp,type,"APA candidates"),keys=cols)
        stopifnot(sum(d$eligible)==meta[set==type,n],meta[set==type,span_min_kb]==200L)
    }
}
write_comparisons(checks,"31l23.tsv")
