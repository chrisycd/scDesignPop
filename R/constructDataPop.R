#' Construct a list of input data
#'
#' Function extracts an expression matrix, cell covariates, and filters the SNPs
#'     in the eQTL genotype dataframe.
#'
#' @param sce a SingleCellExperiment object.
#' @param eqtlgeno_df a dataframe with eQTL annotations and SNP genotypes for each gene.
#' @param new_eqtlgeno_df a dataframe with eQTL annotations and SNP genotypes for each
#'     gene in new individuals. The default is NULL.
#' @param new_covariate a cell covariate dataframe for which to simulate.
#'     The default is NULL.
#' @param overlap_features an optional string vector to filter for features (ie. genes).
#'     The default is NULL.
#' @param sampid_vec an optional string vector to filter for sample ids.
#'     The default is NULL.
#' @param copula_variable a string scalar specifying the column name in cell
#'     covariate of \code{sce} object for which to fit the copula by. If NULL, then
#'     copula will be fitted for all cells. if it's the same as celltype_colname,
#'     then copula will be fitted per cell type, while if it's the same as
#'     time_colname, copula will be fitted per time quantile.
#' @param n_quantiles an integer value used for how many time quantiles of continuous
#'     cell states will be assigned for copula fitting. The default is 10.
#' @param assay_use a string scalar specifying the slot to use in input \code{sce}.
#'     The default is "counts".
#' @param snp_mode a string scalar specifying the type of SNP mode used in the marginal
#'     models. Options are either "single" for single-SNP mode, or "multi" for
#'     multi-SNP mode. If multi-SNP mode is used, each gene will have one or more
#'     SNPs in the model upon SNP pruning. The default is "single".
#' @param time_colname a string scalar specifying the time/pseudotime variable in
#'     the cell covariate of \code{sce} object.
#' @param celltype_colname a string scalar specifying the cell type variable in
#'     \code{eqtlgeno_df} and cell covariate of \code{sce} object.
#'     The default is "cell_type".
#' @param feature_colname a string scalar specifying the feature variable (ie. genes)
#'     in \code{eqtlgeno_df}. The default is "gene_id".
#' @param snp_colname a string scalar for the SNP variable in \code{eqtlgeno_df}.
#'     The default is "snp_id".
#' @param loc_colname a string scalar for the last column of eQTL annotation in
#'     \code{eqtlgeno_df}. The default is "POS".
#' @param chrom_colname a string scalar of the chromosome variable in \code{eqtlgeno_df}.
#'     The default is "CHR".
#' @param indiv_colname a string scalar of the sample ID variable in cell covariate
#'     of \code{sce}. The default is "indiv".
#' @param prune_thres a numerical value between 0 and 1 used to threshold the pairwise
#'     correlations of eQTLs' genotypes for each feature. The default value is 0.9.
#' @param ... additional arguments passed to internal functions.
#'
#' @return outputs a list with following elements:
#' \describe{
#'      \item{\code{count_mat}}{a cell-by-gene matrix of response values.}
#'      \item{\code{covariate}}{a cell-by-covariate data frame used for fit marginal.}
#'      \item{\code{new_covariate}}{an optional cell-by-covariate data frame used
#'          in simulation.}
#'      \item{\code{important_features}}{a string vector of gene ids.}
#'      \item{\code{noeqtl_features}}{a string vector of gene ids that do not have eQTLs.}
#'      \item{\code{eqtl_geno_list}}{a list of eQTL genotype dataframes for each gene
#'          (for fit marginal).}
#'      \item{\code{new_eqtl_geno_list}}{a optional list of eQTL genotype dataframes
#'          for each gene (for new individual simulation).}
#'      \item{\code{filtered_gene}}{string vector of features QC filtered.}
#' }
#'
#' @export
#'
#' 
#' @examples
#' NULL
constructDataPop <- function(sce,
                             eqtlgeno_df,
                             new_eqtlgeno_df = NULL,
                             new_covariate = NULL,
                             overlap_features = NULL,
                             sampid_vec = NULL,
                             copula_variable = celltype_colname,
                             n_quantiles = 10,
                             assay_use = "counts",
                             snp_mode = c("single", "multi"),
                             time_colname = NULL,
                             celltype_colname = "cell_type",
                             feature_colname = "gene_id",
                             snp_colname = "snp_id",
                             loc_colname = "POS",
                             chrom_colname = "CHR",
                             indiv_colname = "indiv",
                             prune_thres = 0.9,
                             ...) {

    more_args <- list(...)

    # backward compat.
    if(!is.null(more_args[["snp_model"]])) {
        snp_mode <- more_args[["snp_model"]]
        message("snp_model argument is deprecated and will be removed in a future update.",
                "Please use snp_mode instead.")
    }
    if(!is.null(more_args[["slot_name"]])) {
        assay_use <- more_args[["slot_name"]]
        message("slot_name argument is deprecated and will be removed in a future update.",
                "Please use assay_use instead.")
    }

    snp_mode <- match.arg(snp_mode)

    ## check for new indivs and eqtls
    if(is.null(eqtlgeno_df)) {  # TRUE or TRUE; TRUE or FALSE

        if(!is.null(new_eqtlgeno_df)) {  # FALSE or TRUE
            stop(sprintf("Input new_eqtlgeno_df but eqtlgeno_df is missing. Please check input!"))
        }

        has_newindiv <- FALSE
    } else if(is.null(new_eqtlgeno_df)) {  # FALSE or TRUE
        has_newindiv <- FALSE
    } else {  # FALSE or FALSE
        has_newindiv <- TRUE
    }
    # TODO: add case for new indiv in DEG analysis

    if(is.null(eqtlgeno_df)) {
        message(sprintf("No input eqtlgeno_df specified. eQTLs will not be in modeling and simulation!"))

        has_eqtl <- FALSE
    } else {
        has_eqtl <- TRUE
    }

    # checks
    if(has_eqtl) {
        assertthat::assert_that(assertthat::has_name(eqtlgeno_df,
                                                     c(celltype_colname, feature_colname,
                                                       snp_colname, chrom_colname, loc_colname)))
    }

    if(has_newindiv && !is.null(new_eqtlgeno_df)) {
        assertthat::assert_that(assertthat::has_name(new_eqtlgeno_df,
                                                     c(celltype_colname, feature_colname,
                                                       snp_colname, chrom_colname, loc_colname)))
    }

    sce_features <- rownames(sce)

    # eqtlgeno_df checks
    if(has_eqtl) {
        firstcol_indx <- which(colnames(eqtlgeno_df) == loc_colname) + 1L  # used as last column b4 genotype
        lastcol_indx <- dim(eqtlgeno_df)[2]
        eqtl_indivs <- colnames(eqtlgeno_df)[firstcol_indx:lastcol_indx]

        stopifnot("Please make sure there are no duplicate individual IDs in eqtlgeno_df input." =
                      (length(eqtl_indivs) == length(unique(eqtl_indivs))))

        checkNonduplicateEqtlGeno(
            df = eqtlgeno_df,
            df_name = "eqtlgeno_df",
            feature_colname = feature_colname,
            snp_colname = snp_colname,
            firstgeno_idx = firstcol_indx,
            lastgeno_idx = lastcol_indx
            )
    }

    ## check unique cell names and feature names
    stopifnot("Please make sure there are no duplicate cell names in SingleCellExperiment object input." =
                  (length(colnames(sce)) == length(unique(colnames(sce)))))

    stopifnot("Please make sure there are no duplicate feature names in SingleCellExperiment object input." =
                  (length(sce_features) == length(unique(sce_features))))


    # new_eqtlgeno_new checks
    if(has_newindiv && !is.null(new_eqtlgeno_df)) {
        new_firstcol_indx <- which(colnames(new_eqtlgeno_df) == loc_colname) + 1L  # used as last column b4 genotype
        new_lastcol_indx <- dim(new_eqtlgeno_df)[2]
        new_eqtl_indivs <- colnames(new_eqtlgeno_df)[new_firstcol_indx:new_lastcol_indx]

        stopifnot("Please make sure there are no duplicate individual IDs in new_eqtlgeno_df input." =
                      (length(new_eqtl_indivs) == length(unique(new_eqtl_indivs))))

        checkNonduplicateEqtlGeno(
            df = new_eqtlgeno_df,
            df_name = "new_eqtlgeno_df",
            feature_colname = feature_colname,
            snp_colname = snp_colname,
            firstgeno_idx = new_firstcol_indx,
            lastgeno_idx = new_lastcol_indx
            )
    }

    ## filter features
    if(!is.null(overlap_features)) {

        stopifnot("Please make sure there are no duplicate feature names in overlap_features." =
                      (length(overlap_features) == length(unique(overlap_features))))

        stopifnot("Please make sure all feature names in overlap_features exist in SingleCellExperiment object input." =
                      checkVectorContain(overlap_features, sce_features))

        # filter sce and eQTL geno
        sce <- sce[overlap_features, ]

        if(has_eqtl) {
            eqtlgeno_df <- dplyr::filter(eqtlgeno_df,
                                         !!rlang::sym(feature_colname) %in% overlap_features)
        }

        if(has_newindiv && has_eqtl) {
            new_eqtlgeno_df <- dplyr::filter(new_eqtlgeno_df,
                                             !!rlang::sym(feature_colname) %in% overlap_features)
        }
    }

    if(!has_eqtl) {
        eqtl_features <- NULL
    } else {
        eqtl_features <- unique(eqtlgeno_df[[feature_colname]])
    }

    sce_features <- rownames(sce)  # update

    ## check features
    if(has_newindiv && has_eqtl) {
        new_eqtl_features <- unique(new_eqtlgeno_df[[feature_colname]])

        stopifnot("The features in eqtlgeno_df, new_eqtlgeno_df, sce do not match. Please check input!" =
                      checkVectorEqual(eqtl_features, new_eqtl_features, sce_features,
                                       ignore_order = TRUE))

    } else if(!has_newindiv && has_eqtl) {
        new_eqtl_features <- NULL

        stopifnot("The features in eqtlgeno_df and sce do not match. Please check input!" =
                      checkVectorEqual(eqtl_features, sce_features, ignore_order = TRUE))
    }
    # no action for TRUE && FALSE, or FALSE && FALSE


    ## check and filter indiv ids
    if(!is.null(sampid_vec)) {  # filter for sample ids

        stopifnot("Please make sure there are no duplicate sample IDs in sampid_vec." =
                      (length(sampid_vec) == length(unique(sampid_vec))))

        if(has_eqtl) {
            stopifnot("Please make sure all sample IDs in sampid_vec exist in eqtlgeno_df input." =
                          checkVectorContain(sampid_vec, eqtl_indivs))

            # filter eQTL genotype
            eqtlgeno_df <- eqtlgeno_df[, c(colnames(eqtlgeno_df)[1:(firstcol_indx - 1)], sampid_vec)]

        }

        # filter sce inputs
        sce <- which((SingleCellExperiment::colData(sce)[[indiv_colname]] %>%   # TODO: try as.character(sce[[indiv_colname]]) %in% sampid_vec
                          as.character(.)) %in% sampid_vec) %>%
            sce[, .]

    }

    # update
    if(has_eqtl) {
        firstcol_indx <- which(colnames(eqtlgeno_df) == loc_colname) + 1L  # used as last column b4 genotype
        lastcol_indx <- dim(eqtlgeno_df)[2]
        eqtl_indivs <- colnames(eqtlgeno_df)[firstcol_indx:lastcol_indx]
    }

    sce_indivs <- extractFromSCE(sce,
                                 slot_name = assay_use,
                                 indiv_colname = indiv_colname,
                                 sc_indiv = TRUE)[["sc_indiv"]]

    if(!is.null(new_covariate)) {
        new_cov_indivs <- as.character(unique(new_covariate[[indiv_colname]]))

        if(!checkVectorEqual(sce_indivs, new_cov_indivs, ignore_order = TRUE)) {
            has_newindiv <- TRUE
        }
    }

    if(has_eqtl) {
        stopifnot("The distinct sample IDs in SingleCellExperiment input does not match columns of eqtlgeno_df input!" =
                      checkVectorEqual(sce_indivs, eqtl_indivs, ignore_order = TRUE))

        if(has_newindiv) {
            stopifnot("The distinct sample IDs in new_covariate input does not match columns of new_eqtlgeno_df input!" =
                          checkVectorEqual(new_cov_indivs, new_eqtl_indivs, ignore_order = TRUE))
        }
    }


    ## filter SNP genotypes for each gene in eqtlgeno_df
    if(has_eqtl) {
        important_features <- base::intersect(sce_features, eqtl_features)  # both in sce and eqtlgeno
    } else {
        important_features <- sce_features
    }
    noeqtl_features <- base::setdiff(sce_features, eqtl_features)  # only in sce

    if(!is.null(important_features) && !is.null(eqtlgeno_df)) {

        message("Constructing eqtlgeno list...")
        eqtl_geno_list <- pbapply::pblapply(important_features, function(g) {  # pbapply shows progress bar

            eqtl_tmp <- eqtlgeno_df[which(eqtlgeno_df[[feature_colname]] == g), ]

            geno_tmp <- eqtl_tmp[, firstcol_indx:lastcol_indx]

            if(snp_mode == "single") {  # single SNP mode

                # choose highest variance across indiv
                var_tmp <- base::apply(geno_tmp, MARGIN = 1, FUN = stats::var)

                eqtl_tmp <- dplyr::mutate(eqtl_tmp, "var" = var_tmp) %>%
                    dplyr::relocate("var", .before = !!rlang::sym(loc_colname))

                max_var_indx <- base::which.max(var_tmp)

                return(eqtl_tmp[max_var_indx, ])
                # assign(g, eqtl_tmp[max_var_indx, ])
                # TODO: add feature name to output list

            } else if(snp_mode == "multi") {  # multi-SNP mode

                # prune SNPs then extract dataframe per gene
                snp_indx <- pruneSnp(as.matrix(geno_tmp),
                                     ld_threshold = prune_thres)

                eqtl_tmp <- dplyr::slice(eqtl_tmp, snp_indx)

                return(eqtl_tmp)

            } else {
                stop("Option for snp_mode must be either 'single' or 'multi'!")
            }

        })
        names(eqtl_geno_list) <- important_features

    } else {
        eqtl_geno_list <- NULL
    }

    ## filter SNP genotypes for each gene in new_eqtlgeno_df
    if(has_newindiv && !is.null(new_eqtlgeno_df)) {
        message("Constructing new_eqtlgeno_list for new indivs found in new_eqtlgeno_df input...")

        new_eqtl_geno_list <- pbapply::pblapply(important_features, function(g) {

            ref_eqtl_tmp <- eqtl_geno_list[[g]]

            eqtl_tmp <- new_eqtlgeno_df[which(new_eqtlgeno_df[[feature_colname]] == g), ] %>%
                dplyr::filter(!!rlang::sym(celltype_colname) %in% ref_eqtl_tmp[[celltype_colname]],
                              !!rlang::sym(snp_colname) %in% ref_eqtl_tmp[[snp_colname]])

            return(eqtl_tmp)
        })
        names(new_eqtl_geno_list) <- important_features

    } else {
        new_eqtl_geno_list <- NULL
    }


    # create data_list
    count_mat <- extractFromSCE(sce,
                                slot_name = assay_use,
                                indiv_colname = indiv_colname,
                                expr_mat = TRUE)[["expr_mat"]]
    count_mat <- t(as.matrix(count_mat)) # %>%
    # Matrix::Matrix(., sparse = TRUE)  # TODO: fix later


    covariate_df <- extractFromSCE(sce,
                                   slot_name = assay_use,
                                   indiv_colname = indiv_colname,
                                   sc_cov  = TRUE)[["sc_cov"]]


    ## QC features based on expression
    qc_features <- apply(count_mat, MARGIN = 2, function(x){
        return(length(which(x < 1e-5 & x > -1e-5)) > length(x) - 2)
    })

    if(length(which(qc_features)) == 0){
        filtered_gene <- NULL
    } else {
        filtered_gene <- names(which(qc_features))
    }


    # add corr group for cell type copula
    covariate_df <- covariate_df %>%
        { if(copula_variable==celltype_colname) dplyr::mutate(., corr_group = as.integer(!!rlang::sym(celltype_colname)))
            else dplyr::mutate(., corr_group = 1L) }

    if(!is.null(new_covariate)) {
        new_covariate <- new_covariate %>%
            { if(copula_variable==celltype_colname) dplyr::mutate(., corr_group = as.integer(!!rlang::sym(celltype_colname)))
                else dplyr::mutate(., corr_group = 1L) }
    }

    data_list <- list("count_mat" = count_mat,
                      "covariate" = covariate_df,
                      "new_covariate" = new_covariate,
                      "important_features" = important_features,
                      "noeqtl_features" = noeqtl_features,
                      "eqtl_geno_list" = eqtl_geno_list,
                      "new_eqtl_geno_list" = new_eqtl_geno_list,
                      "filtered_gene" = filtered_gene)

    # adjust corr_group if it's for continuous cell states
    if(!is.null(time_colname)){
        if(copula_variable==time_colname) {
            data_list[["covariate"]] <- createQuantileIndex(df = data_list[["covariate"]],
                                                            col_x = time_colname,
                                                            col_y = "corr_group",
                                                            n_quantiles = n_quantiles)
            data_list[["new_covariate"]] <- createQuantileIndex(df = data_list[["new_covariate"]],
                                                                col_x = time_colname,
                                                                col_y = "corr_group",
                                                                n_quantiles = n_quantiles)
        } # TODO: add implementations for the multiple lineages cases
    }

    return(data_list)
}



calculateSnpLD <- function(geno_mat) {
    # FUN: helper function in pruneSnp() used to compute correlation matrix with
    # Pearson correlation as measure and outputs first vector column
    # geno_mat : SNP by sample matrix with additive genotype

    # TODO: fix warning for zero std output

    out <- stats::cor(t(geno_mat), method = "pearson")

    # output column vector of absolute value of correlation
    as.vector(abs(out[1, ]))
}


pruneSnp <- function(geno_mat, ld_threshold = 0.9) {
    # FUN : greedily prunes SNPs and outputs row indices for SNPs to keep
    # geno_mat : snp by sample matrix with additive genotype
    # ld_threshold : numeric scalar (between 0 and 1) used to filter out SNPs
    #                whose absolute Pearson correlation value exceeds this

    selected_snps <- 1:nrow(geno_mat)

    # intialize vector to keep snps
    to_keep <- c()
    i <- 1

    while(i <= length(selected_snps)) {

        current_snp <- selected_snps[1]
        remaining_snps <- setdiff(selected_snps, current_snp)

        if(is.null(remaining_snps) || length(remaining_snps) == 0) {
            to_keep <- c(to_keep, current_snp)
            break
        }

        # compute LD between current SNP and remaining SNPs
        ld_values <- calculateSnpLD(geno_mat[c(current_snp, remaining_snps), , drop = FALSE])

        # filter SNPs based on LD threshold
        to_remove <- remaining_snps[ld_values[-1] > ld_threshold]  # exclude current SNP from check

        # Remove the SNPs that exceed the LD threshold
        selected_snps <- setdiff(selected_snps, to_remove)

        to_keep <- c(to_keep, current_snp)

        # Remove current SNP from set
        selected_snps <- setdiff(selected_snps, current_snp)
    }

    return(to_keep)
}


createQuantileIndex <- function(df, col_x, col_y, n_quantiles = 10) {
    # FUN: create quantiles in output column based on input cell state column
    # df : covariate matrix
    # col_x : the name of the cell state column
    # col_y : the name of the output column
    # n_quantiles : the number of quantiles

    # Ensure the columns exist
    if (!all(c(col_x, col_y) %in% names(df))) {
        stop("Column names provided do not exist in the data frame.")
    }

    # Extract the quantile boundaries of col_x
    qcuts <- stats::quantile(df[[col_x]],
                             probs = seq(0, 1, length.out = n_quantiles + 1),
                             na.rm = TRUE)

    # Assign quantile index based on col_x
    df[, col_y] <- cut(
        df[[col_x]],
        breaks = qcuts,
        include.lowest = TRUE,
        labels = FALSE
    )

    return(df)
}
