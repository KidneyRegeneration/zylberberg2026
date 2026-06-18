#!/usr/bin/env Rscript

# ============================================================
# run_dkcc.R
#
# Read single-cell files into Seurat, run DevKidCC::DKCC(),
# and save back out as h5ad or RDS.
#
# Supported input:
#   - .h5ad
#   - .h5
#   - .h5seurat
#   - .rds
#   - .Rds
#   - .RData / .rdata
#
# Usage:
#   Rscript run_dkcc.R \
#       --input sample.h5ad \
#       --output sample_DKCC.h5ad \
#       --format h5ad
#
# ============================================================

suppressPackageStartupMessages({
    library(optparse)
    library(Seurat)
    library(SeuratDisk)
    library(DevKidCC)
    library(scCustomize)
    library(reticulate)
})

# ------------------------------------------------------------
# CLI
# ------------------------------------------------------------

option_list <- list(
    make_option(
        c("-i", "--input"),
        type = "character",
        help = "Input single-cell file"
    ),
    make_option(
        c("-o", "--output"),
        type = "character",
        help = "Output file path"
    ),
    make_option(
        c("-f", "--format"),
        type = "character",
        default = "h5ad",
        help = "Output format: h5ad or rds [default = %default]"
    ),
    make_option(
        c("-c", "--cellbender"),
        action="store_true",
        help = "Specify if cellbender output as input."
    )
)

opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$input)) {
    stop("ERROR: --input is required")
}

if (is.null(opt$output)) {
    stop("ERROR: --output is required")
}

# ------------------------------------------------------------
# Helper Functions
# ------------------------------------------------------------

load_rdata_object <- function(path) {
    env <- new.env()
    objs <- load(path, envir = env)

    if (length(objs) == 0) {
        stop("No objects found in RData file")
    }

    # Try to find a Seurat object
    for (obj_name in objs) {
        obj <- env[[obj_name]]

        if (inherits(obj, "Seurat")) {
            message("Loaded Seurat object: ", obj_name)
            return(obj)
        }
    }

    stop("No Seurat object found in RData file")
}

read_input <- function(path, cellbender) {

    ext <- tolower(tools::file_ext(path))

    message("Reading input: ", path)

    if (ext == "h5ad") {

        tmp_h5s <- sub("\\.h5ad$", ".h5seurat", tempfile())

        Convert(
            path,
            dest = "h5seurat",
            overwrite = TRUE,
            filename = tmp_h5s
        )

        obj <- LoadH5Seurat(tmp_h5s)

    } else if (ext == "h5seurat") {

        obj <- LoadH5Seurat(path)

    } else if (ext == "h5") {
        if (cellbender == TRUE) {
            obj <- Read_CellBender_h5_Mat(path, use.names=TRUE)
        }
        else {
            obj <- Read10X_h5(path, use.names = TRUE)

        }
        obj <- CreateSeuratObject(counts = obj, min.cells = 3, min.features = 200)
        print(obj)
    } else if (ext %in% c("rds")) {

        obj <- readRDS(path)

    } else if (ext %in% c("rdata")) {

        obj <- load_rdata_object(path)

    } 
    else {

        stop(paste("Unsupported file extension:", ext))
    }

    if (!inherits(obj, "Seurat")) {
        stop("Loaded object is not a Seurat object")
    }

    return(obj)
}
write_output <- function(obj, out_path, out_format) {

    out_format <- tolower(out_format)

    if (out_format == "rds") {

        saveRDS(obj, out_path)

    } 
    else if (out_format == "h5ad") {

    obj@misc <- list()
    obj@tools <- list()
    if (file.exists(file = "/opt/micromamba/envs/devkid/bin/python")) {
        reticulate::use_python("/opt/micromamba/envs/devkid/bin/python")
    }
    

    as.anndata(x = obj, file_path = dirname(out_path), file_name = basename(out_path),
                main_layer="counts", transer_dimreduc=TRUE,
                other_layers = "data")
    
    } 
    else {

        stop("Output format must be one of: 'h5ad', 'rds'")
    }
}


# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

message("Loading object...")
data_in <- read_input(opt$input, opt$cellbender)
GetAssayData.Seurat <- function(object, layer = c("data", "scale.data", "counts"), slot, ...) {
  if (!missing(slot)) layer <- slot
  return(SeuratObject:::GetAssayData.Seurat(object, layer = layer, ...))
}


registerS3method("GetAssayData", "Seurat", GetAssayData.Seurat,
                 envir = asNamespace("SeuratObject"))

preprocessing <- NormalizeData(data_in)
preprocessing <- FindVariableFeatures(preprocessing)
preprocessing <- ScaleData(preprocessing)
preprocessing <- RunPCA(preprocessing)

# Then run UMAP
preprocessing <- RunUMAP(preprocessing, dims = 1:30)
message("Running DevKidCC...")
my_data <- DKCC(preprocessing)
Sys.setenv(R_C_STACK_SIZE = 5000000000)  # 5GB stack

message("Saving output...")
write_output(my_data, opt$output, opt$format)

message("Done.")
