get_geneSet_index <- function(geneSets, minGSSize, maxGSSize) {
    if (is.null(minGSSize) || is.na(minGSSize)) minGSSize <- 1
    if (is.null(maxGSSize) || is.na(maxGSSize)) maxGSSize <- Inf
    sizes <- lengths(geneSets)
    sizes >= minGSSize & sizes <= maxGSSize
}

#' Title
#'
#' @param object enrichment result.
#' @noRd
get_enriched2 <- function(object) {

    Over <- object@result
    if (class(object) == "multiEnrichResult") {
        pvalueCutoff <- object@pvalueCutoff
        qvalueCutoff <- object@qvalueCutoff
    } else {
        pvalueCutoff <- object@params$pvalueCutoff
        qvalueCutoff <- object@params$qvalueCutoff
    }

    if (length(pvalueCutoff) != 0) {
        ## if groupGO result, numeric(0)
        Over <- Over[ Over$pvalue <= pvalueCutoff, ]
        Over <- Over[ Over$p.adjust <= pvalueCutoff, ]
    }


    if (length(qvalueCutoff) != 0) {
        if (! any(is.na(Over$qvalue))) {
            if (length(qvalueCutoff) > 0)
                Over <- Over[ Over$qvalue <= qvalueCutoff, ]
        }
    }

    object@result <- Over
    return(object)
}
