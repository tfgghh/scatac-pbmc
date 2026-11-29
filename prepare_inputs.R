# Export RNA reference matrices, hg19 annotations and JASPAR2020 motifs.
if (!file.exists("data/PBMC5k_scRNAseq-for-integration.rds")) stop("Download the required inputs into data first.")
if (dir.exists(".r-library")) .libPaths(c(normalizePath(".r-library"), .libPaths()))
suppressPackageStartupMessages({
  library(Seurat); library(EnsDb.Hsapiens.v75); library(GenomicRanges)
  library(GenomeInfoDb); library(BSgenome.Hsapiens.UCSC.hg19)
  library(JASPAR2020); library(TFBSTools)
})
out <- "data/reference"
dir.create(file.path(out, "motifs"), recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(out, "ready.csv"))) unlink(file.path(out, "ready.csv"))

ref <- UpdateSeuratObject(readRDS("data/PBMC5k_scRNAseq-for-integration.rds"))
stopifnot("celltype" %in% colnames(ref[[]]))
raw <- GetAssayData(ref, assay = "RNA", layer = "counts")
normalized <- GetAssayData(ref, assay = "RNA", layer = "data")
stopifnot(identical(dimnames(raw), dimnames(normalized)), nrow(raw) > 0, ncol(raw) > 0)
Matrix::writeMM(raw, file.path(out, "reference_counts.mtx"))
Matrix::writeMM(normalized, file.path(out, "reference_log_normalized.mtx"))
write.csv(data.frame(barcode = colnames(ref), celltype = ref$celltype),
          file.path(out, "reference_cells.csv"), row.names = FALSE)
write.csv(data.frame(gene = rownames(raw), variable = rownames(raw) %in% VariableFeatures(ref[["RNA"]])),
          file.path(out, "reference_genes.csv"), row.names = FALSE)

genes <- ensembldb::genes(EnsDb.Hsapiens.v75,
  filter = AnnotationFilter::GeneBiotypeFilter("protein_coding"))
seqlevelsStyle(genes) <- "UCSC"
genes <- keepStandardChromosomes(genes, pruning.mode = "coarse")
genes <- genes[!is.na(genes$gene_name) & nzchar(genes$gene_name)]
left <- start(genes) - 1L
right <- end(genes)
plus <- as.character(strand(genes)) == "+"
minus <- as.character(strand(genes)) == "-"
left[plus] <- pmax(0L, left[plus] - 2000L)
right[minus] <- right[minus] + 2000L
write.csv(data.frame(chrom = as.character(seqnames(genes)), start = left, end = right,
                     symbol = genes$gene_name, gene_id = genes$gene_id),
          file.path(out, "gene_regions.csv"), row.names = FALSE)

genome <- BSgenome.Hsapiens.UCSC.hg19
fasta <- file.path(out, "hg19.fa")
if (file.exists(paste0(fasta, ".fai"))) unlink(paste0(fasta, ".fai"))
for (i in seq_along(seqnames(genome))) {
  chr <- seqnames(genome)[i]
  sequence <- Biostrings::DNAStringSet(genome[[chr]])
  names(sequence) <- chr
  Biostrings::writeXStringSet(sequence, fasta, append = i > 1, width = 80)
}
write.csv(data.frame(chrom = seqnames(genome), length = as.numeric(seqlengths(genome))),
          file.path(out, "chrom_sizes.csv"), row.names = FALSE)

pfm <- getMatrixSet(JASPAR2020, opts = list(collection = "CORE", species = 9606, all_versions = FALSE))
ids <- names(pfm)
for (i in seq_along(pfm)) {
  write.table(pfm[[i]]@profileMatrix[c("A", "C", "G", "T"), ],
    file.path(out, "motifs", paste0(ids[i], ".pfm")),
    row.names = FALSE, col.names = FALSE, quote = FALSE)
}
write.csv(data.frame(motif_id = ids, name = vapply(pfm, function(x) x@name, character(1))),
          file.path(out, "motifs.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "export_sessionInfo.txt"))
write.csv(data.frame(reference_md5 = unname(tools::md5sum("data/PBMC5k_scRNAseq-for-integration.rds")),
                     genome = "hg19", motif_database = "JASPAR2020"),
          file.path(out, "ready.csv"), row.names = FALSE)
message("Reference export complete.")
