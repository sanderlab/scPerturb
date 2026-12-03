cells <- paste0("cell", seq_len(4))
counts <- matrix(1L, nrow = 2, ncol = 4,
                 dimnames = list(c("gene1", "gene2"), cells))
metadata <- data.frame(perturbation = rep(c("control", "treated"), each = 2),
                       row.names = cells)
seurat_object <- Seurat::CreateSeuratObject(
    counts = Seurat::as.sparse(counts), meta.data = metadata
)
one_component <- seurat_object
scores <- matrix(c(0, 2, 3, 5), ncol = 1, dimnames = list(cells, "PC_1"))
one_component[["pca"]] <- Seurat::CreateDimReducObject(
    embeddings = scores, key = "PC_", assay = Seurat::DefaultAssay(one_component)
)

test_that("edist accepts a one-component embedding", {
    result <- edist(one_component, verbose = FALSE)
    expect_equal(result["control", "treated"], 4)
})

test_that("etest accepts a one-component embedding", {
    two_components <- seurat_object
    two_components[["pca"]] <- Seurat::CreateDimReducObject(
        embeddings = cbind(scores, PC_2 = 0), key = "PC_",
        assay = Seurat::DefaultAssay(two_components)
    )
    set.seed(42)
    expected <- etest(two_components, permutations = 19, verbose = FALSE)
    set.seed(42)
    result <- etest(one_component, permutations = 19, verbose = FALSE)
    expect_equal(result, expected)
})
