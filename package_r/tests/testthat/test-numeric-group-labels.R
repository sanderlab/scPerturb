cells <- paste0("cell", seq_len(4))
counts <- matrix(1L, nrow = 2, ncol = 4,
                 dimnames = list(c("gene1", "gene2"), cells))
metadata <- data.frame(group = rep(c(3L, 1L), each = 2), row.names = cells)
seurat_object <- Seurat::CreateSeuratObject(
    counts = Seurat::as.sparse(counts), meta.data = metadata
)
scores <- cbind(PC_1 = c(0, 2, 3, 5), PC_2 = 0)
rownames(scores) <- cells
seurat_object[["pca"]] <- Seurat::CreateDimReducObject(
    embeddings = scores, key = "PC_", assay = Seurat::DefaultAssay(seurat_object)
)

test_that("edist uses numeric group labels as result names", {
    result <- edist(seurat_object, groupby = "group", verbose = FALSE)
    expected <- matrix(c(0, 4, 4, 0), nrow = 2,
                       dimnames = list(c("3", "1"), c("3", "1")))
    expect_equal(as.matrix(result), expected)
})

test_that("etest uses numeric group labels as result names", {
    character_groups <- seurat_object
    character_groups$group <- as.character(character_groups$group)
    set.seed(42)
    expected <- etest(character_groups, groupby = "group", control = "3",
                      permutations = 19, verbose = FALSE)
    set.seed(42)
    result <- etest(seurat_object, groupby = "group", control = "3",
                    permutations = 19, verbose = FALSE)
    expect_equal(result, expected)
})
