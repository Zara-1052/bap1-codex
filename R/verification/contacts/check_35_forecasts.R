# Rscript verification/contacts/check_35_forecasts.R
# Compare every held-out location in all five 35c panels and the separate
# half-library histone comparison in 35g. Use the same 1e-9 absolute limit
# as the regional ridge scores. Model order, labels, inclusion, missingness
# and all chromosome assignments are exact. No fit is taken from a result
# summary or from the source programs' predictions on the R side.
source("verification/contacts/rebuilt_references.R")
restored <- reference_directory(35)
source("verification/contacts/partner_source.R")
panels_to_test <- strsplit(Sys.getenv("MIRROR_PANELS",
              paste(c(panels$tag,"histone"),collapse=",")),",",fixed=TRUE)[[1]]
stopifnot(all(panels_to_test %in% c(panels$tag,"histone")))
# Load only the reference data readers and forecast function, omitting
# the original aggregation and all output calls. Group labels come from
# the original design code rather than the names of its saved tables.
assemble <- c(source_base,
    paste0("PAIRS=Path(",encodeString(restored,quote='"'),")"),
    sub("return CACHE/","return PAIRS/",definitions("mirror.py","^BANDS=","^def extract[(]"),fixed=TRUE),
    definitions("mirror_models.py","^MAIN=","^    result=\\[\\]"),
    "    return dict(columns=models,targets=outcomes,observed=y,predictions=estimates)",
    definitions("mirror_models.py","^def run[(]","^    for label,cols,fields,target"),
    "    entries={}",
    "    for label,cols,fields,target in specs:",
    "        name=label if not label.startswith('cross_') else target[0]+' '+label.split('_')[1]",
    "        entries[name]=compare_one(d,z,cols,fields,target,label)",
    "    return entries,d[['chrom','start','end']]")
read_only(assemble)
checked <- list()
# Check two independently constructed design lists using the complete
# 34 chromosome model. Every held-out row has a unique 25 kb position.
check_design <- function(frame,models,targets,reference,name) {
    terms_equal(models,reference$columns)
    stopifnot(identical(unname(targets),unname(unlist(reference$targets))),
              identical(names(models),names(reference$predictions)))
    y <- as.matrix(frame[, ..targets])
    residual <- chromosome_predictions(frame,models,y,numerical_order="release")
    rows <- list(check_columns(unname(y),unname(reference$observed),paste(name,"responses"),tolerance=1e-10))
    for (key in names(models)) {
        observed <- residual[[key]]
        prior <- reference$predictions[[key]]
        stopifnot(identical(dim(observed),dim(prior)))
        colnames(prior) <- colnames(observed) <- targets
        rows[[key]] <- check_columns(observed,prior,paste(name,key),tolerance=1e-9)
    }
    rows
}
read_forecasts <- function(tag) {
    read_only(sprintf("cases,keys=run(tuple('%s'.split('_')))",tag))
    case <- from_python("cases")
    source_keys <- from_python("keys")
    path <- file.path(input,"mirror",tag)
    design <- readRDS(paste0(path,"_design.rds"))
    z <- readRDS(paste0(path,".rds"))
    d <- regional_bins()
    keep <- design$support$eligible
    stopifnot(identical(names(case),names(design$designs)))
    for (field in position_fields) stopifnot(identical(d[[field]],z[[field]]),
        identical(d[[field]],design$support[[field]]))
    x <- cbind(d[keep],z[keep,setdiff(names(z),position_fields),with=FALSE])
    stopifnot(!anyDuplicated(names(x)))
    output <- list(check_columns(x,source_keys,paste(tag,"keys")))
    for (which in names(design$designs)) {
        outcomes <- if (startsWith(which,"early_")) c(pc_change,"adult_fraction_response","adult_total_response") else
            strsplit(which," ",fixed=TRUE)[[1]][1L]
        fits <- check_design(x,design$designs[[which]]$models,outcomes,case[[which]],paste(tag,which))
        output <- c(output,fits)
    }
    if (tag=="P13_ice_ctrl") {
        early <- readRDS(file.path(input,"mirror/early_forecasts.rds"))
        for (method in names(early$predictions)) {
            a <- early$predictions[[method]]
            b <- case$early_predict$predictions[[method]]
            output[[paste("saved",method)]] <- check_columns(unname(a),unname(b),
                 paste("previously saved 35c",method),tolerance=1e-9)
        }
    }
    output
}
for (tag in setdiff(panels_to_test,"histone")) {
    current <- read_forecasts(tag)
    write_comparisons(current,paste0("rebuilt/35_forecasts_",tag,".tsv"))
    checked[[tag]] <- rbindlist(current)
    gc()
}

if ("histone" %in% panels_to_test) {
    # 35g uses only the common first stage of the DNA forecast. It fits
    # its own library split and distance, local and combined models.
    code <- definitions("mirror_histones.py","^MEASURES=","^            a,b=benchmark")
    read_only(c("SAMPLES=[f'{g}_M{j}' for g in ('ctrl','mut') for j in range(1,4)]",
        "def file25(age,scheme,c): return PAIRS/'band25'/f'{age}_{scheme}_{c}.npz'",
        "record={}",code,
        "            y=x[[target]].to_numpy(float)",
        "            pred=forecast_cv(x,models,y)",
        "            record[target]=dict(columns=models,targets=[target],observed=y,predictions=pred)",
        "    return x[['chrom','start','end']]",
        "hist_keys=fit(summarize(pd.read_parquet(CACHE/'context25.parquet',use_threads=False)))"))
    left <- raw_context()
    neighbors <- readRDS(file.path(input,"mirror_histone_features.rds"))
    stopifnot(identical(left$start,neighbors$start),identical(left$chrom,neighbors$chrom))
    x <- cbind(left,neighbors[,setdiff(names(neighbors),position_fields),with=FALSE])[usable==TRUE]
    record <- from_python("record")
    current <- list(check_columns(x,from_python("hist_keys"),"histone target keys"))
    # The original and R lists are both transient. Collect only their
    # definitions without repeating either extraction or output step.
    article <- r_source("section_35g_histone_forecasts.R")
    model_block <- article[grep("^geometry <- paste",article):(grep("^        fit <- regional_accuracy",article)-1L)]
    stopifnot(!any(grepl("fwrite|saveRDS|write_precise",model_block)))
    rna <- readRDS("34_regional/tables/rna_adjust_design.rds")$models$RNA_all
    marks <- c("me3","ub","k36me2")
    designs <- list()
    eval(parse(text=c(model_block,"        designs[[target]] <- models","    }","}")))
    stopifnot(identical(names(designs),names(record)))
    for (key in names(designs)) {
        tests <- check_design(x,designs[[key]],key,record[[key]],paste("histone",key))
        current <- c(current,tests)
    }
    write_comparisons(current,"rebuilt/35_forecasts_histone.tsv")
    checked$histone <- rbindlist(current)
}
cat("Completed",length(checked),"panels,",sum(rbindlist(checked)$n),"entries including keys and measured responses\n")
