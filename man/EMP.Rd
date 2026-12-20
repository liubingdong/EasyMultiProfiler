\name{EasyMultiProfiler}
\alias{EasyMultiProfiler}
\alias{EasyMultiProfiler-package}
\docType{package}
\title{EasyMultiProfiler: Multi-Omics Downstream Analysis and Visualization}

\description{
\if{html}{\figure{logo.png}{options: align='right' alt='logo' width='120'}}

The EasyMultiProfiler package aims to offer a user-friendly and efficient multi-omics data analysis tool on the R platform. It facilitates various essential tasks related to microbiome, genome, and metabolite downstream analysis, providing a seamless workflow from start to finish.
}

\section{Data Extraction}{
Extract assay values and associated sample or feature metadata.
\itemize{
  \item \code{\link{EMP_assay_extract}}: Extract assay data.
  \item \code{\link{EMP_coldata_extract}}: Extract sample metadata.
  \item \code{\link{EMP_rowdata_extract}}: Extract feature metadata.
}
}

\section{Data Preparation}{
Prepare abundance or expression data for downstream analysis.
\itemize{
  \item \code{\link{EMP_adjust_abundance}}: Adjust unwanted variation or batch effects.
  \item \code{\link{EMP_collapse}}: Aggregate data by sample or feature attributes.
  \item \code{\link{EMP_decostand}}: Standardize abundance or expression data.
  \item \code{\link{EMP_feature_convert}}: Convert or annotate feature identifiers.
  \item \code{\link{EMP_impute}}: Impute missing values.
  \item \code{\link{EMP_identify_assay}}: Identify features that satisfy abundance criteria.
  \item \code{\link{EMP_modify_assay}}: Modify assay values.
  \item \code{\link{EMP_rrarefy}}: Perform rarefaction.
}
}

\section{Data Analysis}{
Explore variation, compare groups and identify relationships among
samples, features and biological pathways.
\itemize{
  \item \code{\link{EMP_alpha_analysis}}: Calculate diversity indices.
  \item \code{\link{EMP_cluster_analysis}}: Identify sample or feature clusters.
  \item \code{\link{EMP_cor_analysis}}: Perform correlation analysis.
  \item \code{\link{EMP_diff_analysis}}: Test differential expression or abundance.
  \item \code{\link{EMP_dimension_analysis}}: Perform dimensionality reduction.
  \item \code{\link{EMP_enrich_analysis}}: Perform enrichment analysis.
  \item \code{\link{EMP_marker_analysis}}: Identify candidate markers.
  \item \code{\link{EMP_multi_analysis}}: Combine differential analysis or enrichment results.
  \item \code{\link{EMP_network_analysis}}: Perform network analysis.
  \item \code{\link{EMP_GSEA_analysis}}: Perform gene set enrichment analysis.
  \item \code{\link{EMP_WGCNA_cluster_analysis}}: Identify weighted co-expression network modules.
  \item \code{\link{EMP_WGCNA_cor_analysis}}: Analyze correlations involving WGCNA results.
}
}

\section{Data Visualization}{
Display assay data or analysis results using the appropriate plot type.
\itemize{
  \item \code{\link{EMP_boxplot}}: Create boxplots.
  \item \code{\link{EMP_enrich_dotplot}}: Visualize enrichment results with dot plots.
  \item \code{\link{EMP_enrich_netplot}}: Visualize enrichment relationships as networks.
  \item \code{\link{EMP_fitline_plot}}: Plot fitted relationships between two variables.
  \item \code{\link{EMP_network_plot}}: Visualize network results.
  \item \code{\link{EMP_GSEA_plot}}: Visualize gene set enrichment results.
  \item \code{\link{EMP_heatmap_plot}}: Create heatmaps.
  \item \code{\link{EMP_sankey_plot}}: Create Sankey diagrams.
  \item \code{\link{EMP_scatterplot}}: Create scatterplots.
  \item \code{\link{EMP_structure_plot}}: Visualize data composition or structure.
  \item \code{\link{EMP_volcanol_plot}}: Visualize differential analysis results using volcano plots.
}
}

\section{Data Management and Support}{
Import datasets, manage experiments and retrieve analysis results.
\itemize{
  \item \code{\link{EMP_filter}}: Filter samples or features.
  \item \code{\link{EMP_history}}: Retrieve the recorded operation history.
  \item \code{\link{EMP_result}}: Retrieve or manage stored analysis results.
  \item \code{\link{EMP_summary}}: Summarize experiment data.
  \item \code{\link{EMP_save_var}}: Save results to an R environment.
  \item \code{\link{EMP_taxonomy_import}}: Import microbial taxonomy data.
  \item \code{\link{EMP_function_import}}: Import KEGG functional data.
  \item \code{\link{EMP_normal_import}}: Import tabular data.
  \item \code{\link{EMP_easy_import}}: Import data into experiment objects.
}
}

\section{Utility Functions}{
\itemize{
  \item \code{\link{str_detect_multi}}: Detect multiple string patterns.
  \item \code{\link{EMP_to_EMP1}}: Transfer microbial data for use with EasyMicroPlot.
  \item \code{\link{EMP_message}}: Display formatted messages.
  \item \code{\link{top_detect}}: Identify the highest or lowest values.
}
}

\seealso{
\url{https://github.com/liubingdong/EasyMultiProfiler}
}

\keyword{package}
