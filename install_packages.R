# Run once before launching / deploying the app
install.packages(c("shiny", "ggplot2", "colourpicker", "shinyWidgets", "matrixStats", "RColorBrewer",
                   "readxl", "dplyr", "tidyr", "scales", "ggrepel", "ggridges", "zip", "callr", "base64enc", "DT", "data.table", "pdftools", "cowplot", "reshape2",
                   "stringr", "httr", "openxlsx", "gprofiler2", "ggVennDiagram", "ggvenn", "BiocManager",
                   "rrcov", "rrcovNA", "MASS",
                   "jsonlite", "readr", "msigdbr", "testthat"))
BiocManager::install(c("ComplexHeatmap", "limma", "pcaMethods",
                       "clusterProfiler", "rrvgo", "sva", "variancePartition", "fgsea", "GO.db", "GOSemSim", "org.Mm.eg.db", "org.Hs.eg.db", "org.Rn.eg.db", "org.Ce.eg.db",
                       "tximport", "DESeq2", "edgeR", "RUVSeq", "SummarizedExperiment", "S4Vectors", "ashr", "AnnotationDbi"))
