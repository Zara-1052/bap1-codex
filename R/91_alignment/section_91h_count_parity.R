# 91_alignment/section_91h_count_parity.R
# Does an excess of even counts indicate that both mates were counted?
# Unit  positive normalized count in one library and laboratory run
# Inputs  all normalized-count files under the two DiffBind roots
# Outputs  91_alignment/tables/parity_{files,columns,first,second}.tsv
# Working directory  research/R. Rscript 91_alignment/section_91h_count_parity.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
roots <- c("/data2/rs_256/workdir/DPA","/data/rs_256/workdir/DPA")
out <- "91_alignment/tables"
metadata <- c("","V1","Unnamed: 0","seqnames","start","end","width","strand")

# 91h.1  Remove repeated relative paths in root order ------------------------
# Use laboratory site coordinates for the width diagnostic. An absent raw
# matrix prevents direct identification of the count unit by file name.
files <- rbindlist(lapply(roots,function(root) {
    run <- list.files(root,"_normalized_counts[.]csv$",recursive=TRUE)
    data.table(root,run,path=file.path(root,run))
}))
files[,include:=!duplicated(run)]
print(files[, .N,by=.(root,include)])
write_precise(files,file.path(out,"parity_files.tsv"))

# 91h.2  Reconstruct the normalization unit in two independent ways ----------
# The smallest observed positive value might correspond to more than one
# raw count. Try v_min/k and retain the first acceptable fit. The first
# rule tolerates errors relative to large values. Report the failure if
# no candidate reaches its threshold.
recover <- function(v) {
    v <- v[is.finite(v) & v>0]
    if (!length(v)) return(NULL)
    unit_k <- NA_integer_
    for (k in 1:12) {
        raw <- v/(min(v)/k)
        near <- mean(abs(raw-round(raw))<.001*pmax(1,raw/100))
        if (near>.999) {unit_k <- k;break}
    }
    r <- round(raw)
    initial <- list(n_sites=length(v),frac_near_integer=near,unit_k=unit_k,
                    frac_even_raw_ge2=mean(r[r>=2]%%2==0),median_raw=median(r))
    unit <- NA_real_
    for (k in 1:8) {
        candidate <- min(v)/k
        r <- v/candidate
        fraction <- mean(abs(r-round(r))<1e-4*pmax(1,r))
        if (fraction>=.995) {unit <- candidate;break}
    }
    recovered <- if (is.finite(unit)) round(v/unit) else numeric()
    low <- recovered[recovered<=10 & recovered>0]
    n2 <- sum(recovered==2)
    c(initial,list(alternate_unit=unit,alternate_fraction=if (is.na(unit)) 0 else fraction,
                   even=mean(recovered[recovered>0]%%2==0),even_le10=mean(low%%2==0),
                   one_over_two=if (n2) sum(recovered==1)/n2 else NA_real_))
}
read_columns <- function(row) {
    z <- fread(row$path)
    width <- if ("width" %in% names(z)) z$width else z$end-z$start+1L
    fields <- setdiff(names(z),metadata)
    output <- rbindlist(lapply(fields,function(f) {
        y <- suppressWarnings(as.numeric(z[[f]]))
        a <- recover(y)
        if (!length(a)) return(NULL)
        cbind(data.table(column=f,numeric=is.numeric(z[[f]])),as.data.table(a))
    }))
    output[,`:=`(run=row$run,primary=row$root==roots[1],rows=nrow(z),
                width_median=median(width),width_frac_401=mean(width==401L))]
}
use <- files[include==TRUE]
observed <- rbindlist(lapply(seq_len(nrow(use)),function(i) read_columns(use[i])))
print(observed[grepl("250823_Bap1_early",run),.(column,unit_k,frac_even_raw_ge2,even,even_le10)])
write_precise(observed,file.path(out,"parity_columns.tsv"))

# 91h.3  Preserve the first proposed classification separately -------------
# This is a heuristic. The empirical boundary at 0.6 later fails for two
# runs. The probe in 91h2 tests those calls with the actual counting code.
first <- observed[n_sites>=100,.(n_libs=.N,min_near_int=min(frac_near_integer),
               mean_even=mean(frac_even_raw_ge2),min_even=min(frac_even_raw_ge2),
               max_even=max(frac_even_raw_ge2)),by=run]
first[,predicted_mode:=fcase(min_near_int<.95,"unit not recovered",
            mean_even>.75,"reads (summits=TRUE)",mean_even<.6,"pairs",default="unclear")]
second <- observed[primary & numeric,.(n_sites=rows[1],n_libs=.N,
              libs_with_unit=sum(alternate_fraction>=.995),width_median=width_median[1],
              width_frac_401=width_frac_401[1],even_mean=mean(even,na.rm=TRUE),
              even_min=min(even,na.rm=TRUE),even_max=max(even,na.rm=TRUE),
              even_le10_mean=mean(even_le10,na.rm=TRUE),
              ratio_raw1_raw2_median=median(one_over_two,na.rm=TRUE)),by=.(table=run)]
print(first[, .N,by=predicted_mode])
print(second[order(even_mean),.(n_sites,even_mean,width_frac_401)])
write_precise(first,file.path(out,"parity_first.tsv"))
write_precise(second,file.path(out,"parity_second.tsv"))
cat("Saved",nrow(first),"parity profiles in",out,"\n")
